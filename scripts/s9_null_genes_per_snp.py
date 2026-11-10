"""Genes per variant: observed CRC set vs all unique matched control variants (no API calls).

Same per-arm logic for both sides: fixed extractor, chr:pos keys (backend force_chr_pos_keys), counts of
distinct protein-coding genes after harmonization to coding_reference.csv (rules as s1b_reference_match.py:
ENSG -> ensembl_gene_id; PANTHER long ID -> HGNC number; symbol exact, SnpEff-only .N stripping, then
prev/alias with single-gene hits and no alias for current non-coding symbols). n_proximal = 6 annotator
columns, n_enhancer = enhancer_linked_genes, n_union = all 7.

Inputs: outputs/step3/nulls_annoq.tsv, outputs/step3/null_sets.json, outputs/step1/observed_annoq.tsv.
Outputs: outputs/step5/null_genes_per_snp.csv, null_genes_per_snp_summary.txt,
genes_per_snp_observed_vs_null.png/.pdf.
"""
import csv
import json
import re
import statistics
from collections import defaultdict
from math import sqrt

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from common import ENHANCER_COL, INPUT_CSV, OUT, PROXIMAL_COLS, ROOT, SOURCE_COLS, arm_mapping, read_annoq_tsv  # noqa: E402

S1, S3, S5 = OUT / "step1", OUT / "step3", OUT / "step5"
ARMSETS = {"n_proximal": PROXIMAL_COLS, "n_enhancer": [ENHANCER_COL], "n_union": SOURCE_COLS}


class Harmonizer:
    def __init__(self, non_snpeff_ids):
        coding = list(csv.DictReader((ROOT / "reference" / "coding_reference.csv").open(encoding="utf-8")))
        self.code = {r["hgnc_id"] for r in coding}
        self.by_ens = {r["ensembl_gene_id"].upper(): r["hgnc_id"] for r in coding if r["ensembl_gene_id"]}
        self.by_sym = {r["symbol"].upper(): r["hgnc_id"] for r in coding}
        self.prev, self.alias = defaultdict(set), defaultdict(set)
        for r in coding:
            for v in filter(None, r["prev_symbol"].split("|")):
                self.prev[v.upper()].add(r["hgnc_id"])
            for v in filter(None, r["alias_symbol"].split("|")):
                self.alias[v.upper()].add(r["hgnc_id"])
        self.locus = {r["symbol"].upper(): r["locus_group"] for r in csv.DictReader((ROOT / "reference" / "hgnc_current_symbols.csv").open(encoding="utf-8"))}
        self.non_snpeff = non_snpeff_ids
        self.cache = {}

    def coding_hgnc(self, raw):
        if raw in self.cache:
            return self.cache[raw]
        hid = None
        m = re.search(r"HGNC=(\d+)", raw)
        if m:
            hid = f"HGNC:{m.group(1)}" if f"HGNC:{m.group(1)}" in self.code else None
        elif re.fullmatch(r"ENSG\d+(\.\d+)?", raw, re.I):
            hid = self.by_ens.get(raw.upper().split(".")[0])
        else:
            hid = self.by_sym.get(raw.upper())
            stripped = re.sub(r"\.\d+$", "", raw)
            if not hid and stripped != raw and raw not in self.non_snpeff:
                hid = self.by_sym.get(stripped.upper())
            noncoding = lambda s: self.locus.get(s.upper(), "protein-coding gene") != "protein-coding gene"  # noqa: E731
            if not hid and not noncoding(raw) and not noncoding(stripped):
                for table in (self.prev, self.alias):
                    hits = table.get(raw.upper(), set())
                    if len(hits) == 1:
                        hid = next(iter(hits))
                        break
                    if len(hits) > 1:
                        break
        self.cache[raw] = hid
        return hid


def counts_by_key(df):
    """chr:pos key -> {n_proximal, n_enhancer, n_union} distinct coding genes."""
    non_snpeff = {g for col in ("ANNOVAR_refseq_Gene_ID", "VEP_refseq_Gene_Name")
                  for genes in arm_mapping(df, [col], force_chr_pos_keys=True).values() for g in genes}
    H = Harmonizer(non_snpeff)
    out = defaultdict(dict)
    for name, cols in ARMSETS.items():
        for key, raws in arm_mapping(df, cols, force_chr_pos_keys=True).items():
            out[key][name] = len({h for h in (H.coding_hgnc(r) for r in raws) if h})
    return out


def describe(v):
    v = list(v)
    bins = {"0": sum(x == 0 for x in v), "1": sum(x == 1 for x in v), "2-5": sum(2 <= x <= 5 for x in v),
            "6-10": sum(6 <= x <= 10 for x in v), ">10": sum(x > 10 for x in v)}
    return statistics.mean(v), statistics.median(v), max(v), bins


def mann_whitney(a, b):
    """Two-sided Mann-Whitney U, normal approximation with tie correction. Returns (U, z, p, AUC)."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    allv = np.concatenate([a, b])
    order = allv.argsort(kind="mergesort")
    ranks = np.empty(len(allv))
    sv = allv[order]
    i = 0
    while i < len(sv):
        j = i
        while j + 1 < len(sv) and sv[j + 1] == sv[i]:
            j += 1
        ranks[order[i:j + 1]] = (i + j) / 2 + 1
        i = j + 1
    n1, n2 = len(a), len(b)
    u = ranks[:n1].sum() - n1 * (n1 + 1) / 2
    _, tc = np.unique(allv, return_counts=True)
    n = n1 + n2
    sigma = sqrt(n1 * n2 / 12 * ((n + 1) - (tc ** 3 - tc).sum() / (n * (n - 1))))
    z = (u - n1 * n2 / 2) / sigma if sigma else 0.0
    p = float(np.math.erfc(abs(z) / sqrt(2))) if hasattr(np, "math") else None
    return u, z, p, u / (n1 * n2)


def main():
    import math
    np.math = math  # erfc for mann_whitney
    # observed, chr:pos keyed, verified against genes_per_snp.csv
    obs_df = read_annoq_tsv(S1 / "observed_annoq.tsv")
    obs_counts = counts_by_key(obs_df)
    snps = list(csv.DictReader(INPUT_CSV.read_text(encoding="utf-8-sig").splitlines()))
    obs = pd.DataFrame([{"rsID": s["rsID"], "key": f"chr{s['chr']}:{s['pos']}",
                         **{k: obs_counts.get(f"chr{s['chr']}:{s['pos']}", {}).get(k, 0) for k in ARMSETS}} for s in snps])
    ref = pd.read_csv(S1 / "genes_per_snp.csv").set_index("rsID")
    mism = [(r.rsID, k, r[k], int(ref.loc[r.rsID, k])) for _, r in obs.iterrows() for k in ARMSETS if r[k] != ref.loc[r.rsID, k]]
    obs_has_row = {f"chr{c}:{p}" for c, p in zip(obs_df["chr"], obs_df["pos"])}
    obs["has_annoq_row"] = obs.key.isin(obs_has_row)

    # all unique matched controls
    sets = json.loads((S3 / "null_sets.json").read_text(encoding="utf-8"))["sets"]
    ctrl_keys = sorted({f"chr{v.split(':')[0].removeprefix('chr')}:{v.split(':')[1]}" for s in sets for v in s.values()})
    null_df = read_annoq_tsv(S3 / "nulls_annoq.tsv")
    null_counts = counts_by_key(null_df)
    null_has_row = {f"chr{c}:{p}" for c, p in zip(null_df["chr"], null_df["pos"])}
    nul = pd.DataFrame([{"key": k, "has_annoq_row": k in null_has_row, **{a: null_counts.get(k, {}).get(a, 0) for a in ARMSETS}}
                        for k in ctrl_keys])
    nul.to_csv(S5 / "null_genes_per_snp.csv", index=False)

    lines = ["Genes per variant: matched control variants (all unique controls across the 300 null sets) vs observed CRC SNPs.",
             "Distinct protein-coding genes (coding_reference.csv) per variant; fixed extractor; chr:pos keys; same per-arm logic for both sides.",
             f"n_proximal = {', '.join(PROXIMAL_COLS)}; n_enhancer = {ENHANCER_COL}; n_union = all 7.",
             f"Observed recomputed with this code matches outputs/step1/genes_per_snp.csv for {len(obs) * 3 - len(mism)}/{len(obs) * 3} SNP x measure values"
             + (f"; mismatches: {mism}" if mism else "."),
             f"Controls: {len(nul)} unique variants; {int(nul.has_annoq_row.sum())} with an AnnoQ row, {int((~nul.has_annoq_row).sum())} without "
             f"(not in AnnoQ/HRC; counted as 0 in the 'all' rows). Observed: {int(obs.has_annoq_row.sum())}/204 with a row.",
             "Note: gene density (genes within LD r2>0.5 loci, +/-5) is a vSampler matching criterion, so similar distributions are expected by design.", ""]
    stats = {}
    for col in ARMSETS:
        for label, a, b in (("all variants", obs[col], nul[col]),
                            ("variants with an AnnoQ row", obs.loc[obs.has_annoq_row, col], nul.loc[nul.has_annoq_row, col])):
            u, z, p, auc = mann_whitney(a, b)
            stats[(col, label)] = (p, auc)
            lines.append(f"{col}, {label}: observed n={len(a)} vs controls n={len(b)}; Mann-Whitney z={z:.2f}, p={p:.3g}, "
                         f"P(observed > control) + 0.5 ties = {auc:.3f}")
            for name, v in (("observed", a), ("controls", b)):
                mean, med, mx, bins = describe(v)
                lines.append(f"  {name:9} mean {mean:.2f}, median {med:g}, max {mx}; "
                             + ", ".join(f"{k}: {c / len(v):.1%}" for k, c in bins.items()))
        lines.append("")
    (S5 / "null_genes_per_snp_summary.txt").write_text("\n".join(lines), encoding="utf-8")
    print("\n".join(lines))

    # figure: percent of variants by gene count, observed vs controls (variants with an AnnoQ row)
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9})
    fig, axes = plt.subplots(1, 2, figsize=(9.0, 3.6), dpi=300, sharey=True)
    INK, INK2, GRID = "#0b0b0b", "#52514e", "#e4e3df"
    cap = 8
    x = np.arange(cap + 1)
    for ax, col, title in zip(axes, ("n_proximal", "n_union"), (
            "Annotator sources (ANNOVAR, SnpEff, VEP;\nEnsembl and RefSeq gene models)",
            "Union (annotator sources +\nPEREGRINE enhancer-linked)")):
        for i, (lab, v, color) in enumerate((("Matched controls", nul.loc[nul.has_annoq_row, col], "#9aa0a6"),
                                              ("CRC SNPs", obs.loc[obs.has_annoq_row, col], "#2a78d6"))):
            vv = np.minimum(np.asarray(v), cap)
            pct = np.array([(vv == k).mean() * 100 for k in x])
            ax.bar(x + (i - 0.5) * 0.4, pct, width=0.38, color=color, edgecolor="white", linewidth=0.8, zorder=3,
                   label=f"{lab} (n={len(v):,})")
        p, auc = stats[(col, "variants with an AnnoQ row")]
        p_txt = f"{p:.3g}"  # 3 significant figures; .2g printed 0.998 as "1"
        ax.set_title(f"{title}\nMann-Whitney " + ("p > 0.999" if p_txt == "1" else f"p = {p_txt}"),
                     loc="left", fontsize=9.5, color=INK)
        ax.set_xticks(x)
        ax.set_xticklabels([str(k) for k in x[:-1]] + [f"{cap}+"])
        ax.set_xlabel("Protein-coding genes mapped per variant", color=INK)
        ax.grid(axis="y", color=GRID, linewidth=0.6, zorder=0)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
        for side in ("left", "bottom"):
            ax.spines[side].set_color(GRID)
        ax.tick_params(colors=INK2, length=0)
        ax.legend(frameon=False, loc="upper right", fontsize=8, labelcolor=INK)
    axes[0].set_ylabel("Percent of variants", color=INK)
    fig.tight_layout()
    fig.savefig(S5 / "genes_per_snp_observed_vs_null.png")
    fig.savefig(S5 / "genes_per_snp_observed_vs_null.pdf")


if __name__ == "__main__":
    main()
