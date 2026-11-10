"""Step 1 figures: protein-coding genes per CRC SNP.

Reads outputs/step1/genes_per_snp.csv (distinct protein-coding genes per SNP: raw SNPWay IDs from the
fixed extractor, HGNC-harmonized to coding_reference.csv). Writes:
  genes_per_snp_hist.png/.pdf          main figure, two series (proximal vs full union)
  genes_per_snp_by_source.png/.pdf     supplementary, one panel per source (6 annotator x gene-model + enhancer)
"""
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from common import OUT  # noqa: E402

S1 = OUT / "step1"
LABEL_PROXIMAL = ("Annotator sources (ANNOVAR, SnpEff, VEP; Ensembl and RefSeq gene models), distinct protein-coding "
                  "genes (HGNC-harmonized)")
LABEL_UNION = "Union (annotator sources + PEREGRINE enhancer-linked)"
SERIES = [("n_proximal", LABEL_PROXIMAL, "#2a78d6"), ("n_union", LABEL_UNION, "#eb6834")]
SOURCES = [("n_ANNOVAR_ensembl_Gene_ID", "ANNOVAR, Ensembl"), ("n_ANNOVAR_refseq_Gene_ID", "ANNOVAR, RefSeq"),
           ("n_SnpEff_ensembl_Gene_ID", "SnpEff, Ensembl"), ("n_SnpEff_refseq_Gene_ID", "SnpEff, RefSeq"),
           ("n_VEP_ensembl_Gene_ID", "VEP, Ensembl"), ("n_VEP_refseq_Gene_Name", "VEP, RefSeq"),
           ("n_enhancer_linked_genes", "PEREGRINE enhancer-linked only")]
SOURCE_COLORS = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6"]
INK, INK2, GRID = "#0b0b0b", "#52514e", "#e4e3df"


def style(ax):
    ax.grid(axis="y", color=GRID, linewidth=0.6, zorder=0)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(GRID)
    ax.tick_params(colors=INK2, length=0)


def main_figure(df):
    xmax = int(df[[s[0] for s in SERIES]].max().max())
    x = np.arange(0, xmax + 1)
    width = 0.4
    fig, ax = plt.subplots(figsize=(7.0, 4.1), dpi=300)
    fig.patch.set_facecolor("white")
    for i, (col, label, color) in enumerate(SERIES):
        counts = df[col].value_counts().reindex(x, fill_value=0).to_numpy()
        shown = label.replace(" gene models), ", " gene models),\n")  # same wording, wrapped to fit
        ax.bar(x + (i - 0.5) * width, counts, width=width - 0.04, color=color, label=shown,
               edgecolor="white", linewidth=0.8, zorder=3)
    ax.set_xticks(x)
    ax.set_xlim(-0.6, xmax + 0.6)
    ax.set_xlabel("Protein-coding genes mapped per SNP", color=INK)
    ax.set_ylabel("Number of SNPs", color=INK)
    ax.set_title(f"Protein-coding genes per CRC-associated SNP (n = {len(df)})", color=INK, loc="left", fontsize=10)
    style(ax)
    ax.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=1, fontsize=8, labelcolor=INK)
    fig.tight_layout()
    fig.savefig(S1 / "genes_per_snp_hist.png")
    fig.savefig(S1 / "genes_per_snp_hist.pdf")


def by_source_figure(df):
    cap = 6
    x = np.arange(cap + 1)
    fig, axes = plt.subplots(2, 4, figsize=(10.0, 4.8), dpi=300, sharex=True, sharey=True)
    fig.patch.set_facecolor("white")
    for ax, (col, label), color in zip(axes.flat, SOURCES, SOURCE_COLORS):
        v = np.minimum(df[col].to_numpy(), cap)
        counts = np.array([(v == k).sum() for k in x])
        ax.bar(x, counts, width=0.7, color=color, edgecolor="white", linewidth=0.8, zorder=3)
        ax.set_title(f"{label}\nmedian {df[col].median():g}; {(df[col] == 0).mean():.0%} with no gene",
                     loc="left", fontsize=8.5, color=INK)
        ax.set_xticks(x)
        ax.set_xticklabels([str(k) for k in x[:-1]] + [f"{cap}+"])
        style(ax)
    last = axes.flat[-1]
    last.axis("off")
    last.text(0, 0.5, f"n = {len(df)} CRC SNPs\nDistinct protein-coding genes\nper SNP, per source\n(HGNC-harmonized)",
              fontsize=8.5, color=INK2, va="center")
    for ax in axes[1, :3]:
        ax.set_xlabel("Genes per SNP", color=INK)
    axes[1, 3].set_xlabel("")
    for ax in axes[:, 0]:
        ax.set_ylabel("Number of SNPs", color=INK)
    fig.suptitle("Protein-coding genes per CRC SNP, by annotation source", x=0.01, ha="left", fontsize=10, color=INK)
    fig.tight_layout()
    fig.savefig(S1 / "genes_per_snp_by_source.png")
    fig.savefig(S1 / "genes_per_snp_by_source.pdf")


def main():
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9})
    df = pd.read_csv(S1 / "genes_per_snp.csv")
    main_figure(df)
    by_source_figure(df)


if __name__ == "__main__":
    main()
