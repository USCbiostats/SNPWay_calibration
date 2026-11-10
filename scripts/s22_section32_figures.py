"""Section 3.2 figure and table (no API calls; reads the cached per-arm observed PANTHER responses only).

Writes:
  outputs/step1/observed_source_membership_panther.csv   PANTHER-mapped genes x 7 sources (0/1), the UpSet input
  outputs/step1/upset_panther_genes_by_source.png/.pdf   UpSet figure (Figure 2 candidate)
  outputs/step6/table2_per_arm_table1_pathways.csv       Table 2: 9 configurations x 4 Table 1 pathways
Unit: distinct PANTHER genes (HGNC ID from the PANTHER long ID; mapped_panther_ids over all 160 terms incl.
UNCLASSIFIED), as in scripts/s21_section32_numbers.py item 1.
"""
import csv
import hashlib
import json
import re

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.gridspec import GridSpec  # noqa: E402

from common import OUT  # noqa: E402
from s1c_plot_genes_per_snp import GRID, INK, INK2, SOURCE_COLORS, style  # noqa: E402

S1, S4, S6 = OUT / "step1", OUT / "step4", OUT / "step6"
SOURCES = [("ANNOVAR_ensembl_Gene_ID", "ANNOVAR, Ensembl"), ("ANNOVAR_refseq_Gene_ID", "ANNOVAR, RefSeq"),
           ("SnpEff_ensembl_Gene_ID", "SnpEff, Ensembl"), ("SnpEff_refseq_Gene_ID", "SnpEff, RefSeq"),
           ("VEP_ensembl_Gene_ID", "VEP, Ensembl"), ("VEP_refseq_Gene_Name", "VEP, RefSeq"),
           ("enhancer_linked_genes", "PEREGRINE enhancer-linked")]
CONFIGS = [("union", "Union (all seven sources)"), ("union_no_enhancer", "Union minus enhancer"),
           ("ANNOVAR_ensembl_Gene_ID", "ANNOVAR, Ensembl"), ("ANNOVAR_refseq_Gene_ID", "ANNOVAR, RefSeq"),
           ("SnpEff_ensembl_Gene_ID", "SnpEff, Ensembl"), ("SnpEff_refseq_Gene_ID", "SnpEff, RefSeq"),
           ("VEP_ensembl_Gene_ID", "VEP, Ensembl"), ("VEP_refseq_Gene_Name", "VEP, RefSeq"),
           ("enhancer_linked_genes", "Enhancer only (PEREGRINE)")]
TABLE1 = [("TGF-beta signaling pathway", "tgf_beta"), ("Gonadotropin-releasing hormone receptor pathway", "gnrh_receptor"),
          ("Alzheimer disease-presenilin pathway", "alzheimer_presenilin"), ("Cadherin signaling pathway", "cadherin")]


def cached_response(genes):
    blob = json.dumps({"genes": sorted(set(genes)), "dataset": "ANNOT_TYPE_ID_PANTHER_PATHWAY", "test": "FISHER",
                       "correction": "FDR"}, separators=(",", ":"))
    p = S4 / "cache" / f"{hashlib.sha256(blob.encode()).hexdigest()}.json"
    res = json.loads(p.read_text(encoding="utf-8"))["response"]["results"]  # missing cache -> error, never a call
    return res["result"] if isinstance(res["result"], list) else [res["result"]]


def panther_genes(terms):
    """PANTHER gene key (HGNC:n, else the long ID) -> long IDs seen."""
    genes = {}
    for t in terms:
        for x in str((t.get("input_list") or {}).get("mapped_panther_ids", "")).split(","):
            if x.strip():
                m = re.search(r"HGNC=(\d+)", x)
                genes.setdefault(f"HGNC:{m.group(1)}" if m else x.strip(), set()).add(x.strip())
    return genes


def upset(members):
    n = len(SOURCES)
    combos = {}
    for m in members.values():
        key = tuple(s in m for s, _ in SOURCES)
        combos[key] = combos.get(key, 0) + 1
    order = sorted(combos, key=lambda k: (-combos[k], -sum(k), k))
    set_sizes = [sum(s in m for m in members.values()) for s, _ in SOURCES]

    plt.rcParams.update({"font.family": "DejaVu Sans"})
    fig = plt.figure(figsize=(7.0, 4.6), dpi=300)
    fig.patch.set_facecolor("white")
    gs = GridSpec(2, 3, width_ratios=[0.8, 1.15, 3.4], height_ratios=[1.5, 1.0], wspace=0.0, hspace=0.04,
                  figure=fig)
    ax_bar = fig.add_subplot(gs[0, 2])
    ax_mat = fig.add_subplot(gs[1, 2], sharex=ax_bar)
    ax_lab = fig.add_subplot(gs[1, 1], sharey=ax_mat)
    ax_set = fig.add_subplot(gs[1, 0], sharey=ax_mat)
    x = list(range(len(order)))
    rows = list(range(n))[::-1]  # first source on top

    sizes = [combos[k] for k in order]
    ax_bar.bar(x, sizes, width=0.7, color=INK2, zorder=3)
    for xi, v in zip(x, sizes):
        ax_bar.text(xi, v + max(sizes) * 0.015, str(v), ha="center", va="bottom", fontsize=6.5, color=INK)
    ax_bar.set_ylabel("Genes in intersection", color=INK, fontsize=8)
    ax_bar.set_ylim(0, max(sizes) * 1.12)
    style(ax_bar)
    ax_bar.tick_params(axis="x", labelbottom=False)
    ax_bar.tick_params(axis="y", labelsize=7)
    ax_bar.spines["bottom"].set_visible(False)

    for xi, k in zip(x, order):
        on = [r for r, inside in zip(rows, k) if inside]
        ax_mat.scatter([xi] * n, rows, s=22, color=GRID, zorder=2, linewidths=0)
        ax_mat.scatter([xi] * len(on), on, s=22, color=INK, zorder=3, linewidths=0)
        if len(on) > 1:
            ax_mat.plot([xi, xi], [min(on), max(on)], color=INK, linewidth=1.2, zorder=2.5)
    for r in rows[::2]:
        for ax in (ax_mat, ax_lab):
            ax.axhspan(r - 0.5, r + 0.5, color="#f4f3f0", zorder=0, linewidth=0)
    for r, (_, label) in zip(rows, SOURCES):
        ax_lab.text(0.04, r, label, ha="left", va="center", fontsize=7.5, color=INK)
    ax_lab.set_xlim(0, 1)
    ax_lab.axis("off")
    ax_mat.set_xlim(-0.6, len(order) - 0.4)
    ax_mat.set_ylim(-0.6, n - 0.4)
    ax_mat.set_xticks([])
    ax_mat.tick_params(axis="y", left=False, labelleft=False)
    for side in ax_mat.spines.values():
        side.set_visible(False)

    ax_set.barh(rows, set_sizes, height=0.6, color=SOURCE_COLORS, zorder=3)
    for r, v in zip(rows, set_sizes):  # inverted x axis: ha="right" puts the number left of the bar end
        ax_set.text(v + max(set_sizes) * 0.04, r, str(v), ha="right", va="center", fontsize=6.5, color=INK)
    ax_set.set_xlim(max(set_sizes) * 1.45, 0)
    ax_set.set_xticks([0, 100, 200])
    ax_set.tick_params(axis="y", left=False, labelleft=False)
    ax_set.tick_params(axis="x", labelsize=7, colors=INK2, length=0)
    ax_set.set_xlabel("Genes per source", color=INK, fontsize=8)
    ax_set.grid(axis="x", color=GRID, linewidth=0.6, zorder=0)
    for side in ("top", "left", "right"):
        ax_set.spines[side].set_visible(False)
    ax_set.spines["bottom"].set_color(GRID)

    fig.suptitle(f"PANTHER-mapped genes by annotation source, CRC SNPs (n = {len(members)} distinct genes)",
                 x=0.01, ha="left", fontsize=10, color=INK)
    fig.subplots_adjust(left=0.03, right=0.99, top=0.91, bottom=0.1)
    fig.savefig(S1 / "upset_panther_genes_by_source.png")
    fig.savefig(S1 / "upset_panther_genes_by_source.pdf")
    return combos, order, set_sizes


def main():
    lists = json.loads((S1 / "observed_arm_gene_lists.json").read_text(encoding="utf-8"))["gene_lists"]
    obs_terms = {arm: cached_response(lists[arm]) for arm, _ in CONFIGS}

    # membership (seven single-source arms)
    members, long_ids = {}, {}
    for s, _ in SOURCES:
        for g, ids in panther_genes(obs_terms[s]).items():
            members.setdefault(g, set()).add(s)
            long_ids.setdefault(g, set()).update(ids)
    assert set(members) == set(panther_genes(obs_terms["union"])), "union arm != union of single-source arms"
    with (S1 / "observed_source_membership_panther.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["panther_gene", "panther_long_ids"] + [s for s, _ in SOURCES])
        for g in sorted(members):
            w.writerow([g, ";".join(sorted(long_ids[g]))] + [int(s in members[g]) for s, _ in SOURCES])
    combos, order, set_sizes = upset(members)

    # Table 2 from the cached raw responses; cross-checked against step4/panther/<arm>/observed.json
    import ast
    rows = []
    for arm, label in CONFIGS:
        by = {t["term"]["label"] if isinstance(t.get("term"), dict) else t.get("label"): t for t in obs_terms[arm]}
        obs = json.loads((S4 / "panther" / arm / "observed.json").read_text(encoding="utf-8"))
        terms = obs["all_terms"]
        alt = {t["label"]: t for t in (ast.literal_eval(terms) if isinstance(terms, str) else terms)}
        row = {"configuration": label, "arm": arm, "ids_sent": len(set(lists[arm]))}
        for name, short in TABLE1:
            t = by[name]
            fdr, n_genes = t["fdr"], t["number_in_list"]
            assert (fdr, n_genes) == (alt[name]["fdr"], alt[name]["number_in_list"]), (arm, name)
            row[f"{short}_fdr"] = repr(fdr)
            row[f"{short}_n_genes"] = n_genes
            row[f"{short}_significant"] = fdr < 0.05 and t["plus_minus"] == "+"
        rows.append(row)
    S6.mkdir(exist_ok=True)
    with (S6 / "table2_per_arm_table1_pathways.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

    print("genes", len(members), "| intersections", len(order), "| set sizes",
          dict(zip([s for s, _ in SOURCES], set_sizes)))
    for k in order:
        print(combos[k], [label for (_, label), inside in zip(SOURCES, k) if inside])
    for r in rows:
        print(r)


if __name__ == "__main__":
    main()
