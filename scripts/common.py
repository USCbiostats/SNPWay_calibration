"""Shared paths, arm definitions and the adapter around the verbatim SNPWay port."""
import contextlib
import datetime
import os
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "outputs"
RUN_LOG = ROOT / "outputs" / "run_log.md"  # local run record (not tracked)
INPUT_CSV = ROOT / "inputs" / "crc_204_variants.csv"  # the 204 CRC variants (S3 Table of ref 26)

# Values from backend/.env.example; GA_* are required by config.py but unused here.
os.environ.setdefault("ANNOTATION_API_V2", "https://api-v2.annoq.org/graphql")
os.environ.setdefault("ANNOTATION_DOWNLOAD_V2", "https://api-v2.annoq.org/download")
os.environ.setdefault("GA_MEASUREMENT_ID", "unused")
os.environ.setdefault("GA_API_SECRET", "unused")

sys.path.insert(0, str(ROOT / "vendor" / "snpway_port"))
sys.path.insert(0, str(ROOT / "vendor"))
from src import annoq  # noqa: E402  verbatim backend module
from src.gene_cols import GENE_COLS  # noqa: E402
from snpway_fixed.fixed_extractors import GENE_COLS_FIXED  # noqa: E402

# "deployed" = the SNPWay backend extractors unchanged; "fixed" = lexicon longest-match RefSeq extractor,
# used for all calibration arms.
EXTRACTORS = {"deployed": GENE_COLS, "fixed": GENE_COLS_FIXED}
DEFAULT_EXTRACTOR = "fixed"

SOURCE_COLS = [col for col, _ in GENE_COLS]
ENHANCER_COL = "enhancer_linked_genes"
PROXIMAL_COLS = [c for c in SOURCE_COLS if c != ENHANCER_COL]

# 9 analysis arms: 7 single sources, full union (SNPWay default), union minus enhancer.
ARMS: dict[str, list[str]] = {col: [col] for col in SOURCE_COLS}
ARMS["union"] = list(SOURCE_COLS)
ARMS["union_no_enhancer"] = list(PROXIMAL_COLS)


@contextlib.contextmanager
def gene_cols_subset(cols: list[str], extractor: str = DEFAULT_EXTRACTOR):
    """Temporarily set the GENE_COLS seen by the verbatim get_rsid_gene_mapping."""
    original = annoq.GENE_COLS
    annoq.GENE_COLS = [pair for pair in EXTRACTORS[extractor] if pair[0] in cols]
    try:
        yield
    finally:
        annoq.GENE_COLS = original


def arm_mapping(df, cols: list[str], force_chr_pos_keys: bool = False,
                extractor: str = DEFAULT_EXTRACTOR) -> dict[str, list[str]]:
    """Backend gene mapping restricted to `cols`; keys with no genes are dropped (as deployed)."""
    if df.empty:
        return {}
    with gene_cols_subset(cols, extractor):
        mapping = annoq.get_rsid_gene_mapping(df, force_chr_pos_keys=force_chr_pos_keys)
    return {k: sorted(v) for k, v in sorted(mapping.items())}


# ANNOVAR closest-gene columns (the genes flanking an intergenic variant), used only where the
# same gene model's genic column gives no gene (SNPWay commit 1bfdada, backend gene_cols.FALLBACK_FOR). Closest
# cells parse with the genic column's extractor, so filling those genic cells reproduces the backend's lists.
CLOSEST_COLS = {"ANNOVAR_ensembl_Gene_ID": "ANNOVAR_ensembl_Closest_gene",
                "ANNOVAR_refseq_Gene_ID": "ANNOVAR_refseq_Closest_gene"}


def apply_closest_fallback(df):
    """Download-header names -> field names; genic ANNOVAR cells without a gene take the closest-gene cell.

    A TSV without the closest-gene columns is returned unchanged."""
    df = df.rename(columns={f"{c}(intergenic_only)": c for c in CLOSEST_COLS.values()})
    extract = dict(EXTRACTORS[DEFAULT_EXTRACTOR])
    for genic, closest in CLOSEST_COLS.items():
        if closest in df.columns and len(df):
            no_gene = df[genic].map(lambda cell: not any(g.strip() for g in extract[genic](cell)))
            df.loc[no_gene, genic] = df.loc[no_gene, closest]
    return df


def read_annoq_tsv(path):
    """Read a saved AnnoQ TSV back as the backend sees it after its "." -> "" replacement."""
    import pandas as pd
    return apply_closest_fallback(pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False))


def log(section: str, lines: list[str]) -> None:
    """Append a timestamped section to outputs/run_log.md."""
    stamp = datetime.datetime.now().astimezone().isoformat(timespec="seconds")
    RUN_LOG.parent.mkdir(parents=True, exist_ok=True)
    with RUN_LOG.open("a", encoding="utf-8") as fh:
        fh.write(f"\n## {section} ({stamp})\n")
        for line in lines:
            fh.write(f"- {line}\n")
