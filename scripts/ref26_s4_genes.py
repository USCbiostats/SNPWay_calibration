"""Gene list of the original analysis (ref 26) from its published S4 Table, compared with
inputs/comparison/snpway_2024_gene_list.txt (no PANTHER call).

S4 Table of ref 26 (PLOS Genetics, doi 10.1371/journal.pgen.1011543; file journal.pgen.1011543.s004.xlsx, sha256
82761cbe59a5f4d6da893881c8fd6a51f6fd2a9d5934e42a220d8e4b93e119b1) has one row per variant and PANTHER gene, with the
raw identifiers AnnoQ returned for the variant ("combined mapped IDs from AnnoQ") and the PANTHER gene ID. Variants
without a PANTHER-mapped gene are not listed, so their raw identifiers are absent from S4.

  python ref26_s4_genes.py [path]   default external/journal.pgen.1011543.s004.xlsx, downloaded from PLOS if absent

Writes outputs/comparison/ref26_s4_panther_genes.txt (one PANTHER gene ID per line) and ref26_s4_summary.json. When the
PANTHER response for snpway_2024_gene_list.txt is in the cache (s12a_panther_inputs.py), the PANTHER genes are also
compared with it.
"""
import hashlib
import json
import re
import sys
from pathlib import Path

import httpx
import pandas as pd

from common import OUT, ROOT
from panther_client import CACHE_DIR, cache_key
from run_lists import original_list

URL = "https://journals.plos.org/plosgenetics/article/file?type=supplementary&id=10.1371/journal.pgen.1011543.s004"
SHA256 = "82761cbe59a5f4d6da893881c8fd6a51f6fd2a9d5934e42a220d8e4b93e119b1"
DEFAULT = ROOT / "external" / "journal.pgen.1011543.s004.xlsx"
CMP = OUT / "comparison"
HEADER = ["rsID", "gene name", "combined mapped IDs from AnnoQ", "PANTHER gene ID"]


def load(path):
    if not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        r = httpx.get(URL, follow_redirects=True, timeout=120)
        r.raise_for_status()
        path.write_bytes(r.content)
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    if digest != SHA256:
        sys.exit(f"{path}: sha256 {digest}, expected {SHA256}")
    x = pd.read_excel(path, header=None)
    assert list(x.iloc[3, [5, 6, 9, 10]]) == HEADER, list(x.iloc[3])
    x = x.iloc[4:].dropna(subset=[5])  # data rows; the footnote row has no rsID
    x = x[[5, 9, 10]]
    x.columns = ["rsID", "combined", "panther_id"]
    return x


def panther_key(long_id):
    m = re.search(r"HGNC=(\d+)", long_id)
    return f"HGNC:{m.group(1)}" if m else f"panther:{long_id}"


def main():
    x = load(Path(sys.argv[1]) if len(sys.argv) > 1 else DEFAULT)
    genes = sorted({str(g).strip() for g in x.panther_id})
    s4_ids = {t.strip() for c in x.combined for t in str(c).split(";") if t.strip()}
    flat = original_list()
    out = {"s4_rows": len(x), "s4_variants": int(x.rsID.nunique()), "s4_panther_genes": len(genes),
           "s4_raw_ids": len(s4_ids), "flat_list_raw_ids": len(set(flat)), "raw_ids_in_both": len(s4_ids & set(flat)),
           "s4_raw_ids_not_in_flat_list": sorted(s4_ids - set(flat)),
           "flat_list_raw_ids_not_in_s4": sorted(set(flat) - s4_ids)}
    if (CACHE_DIR / f"{cache_key(flat)}.json").exists():
        from s8_gene_list_reconciliation import panther_set
        keys, mapped = panther_set(flat)
        out["flat_list_panther_genes"] = len(keys)
        out["panther_genes_equal"] = {panther_key(g) for g in genes} == keys
        out["flat_list_only_ids_mapped_by_panther"] = sorted(i for i in set(flat) - s4_ids if i in mapped)
    CMP.mkdir(parents=True, exist_ok=True)
    (CMP / "ref26_s4_panther_genes.txt").write_text("\n".join(genes) + "\n", encoding="utf-8")
    (CMP / "ref26_s4_summary.json").write_text(json.dumps(out, indent=1), encoding="utf-8")
    print(json.dumps({k: (v if not isinstance(v, list) else len(v)) for k, v in out.items()}, indent=1))


if __name__ == "__main__":
    main()
