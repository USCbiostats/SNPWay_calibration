"""E2: locus-level view of the observed union (S3 input, fixed extractor).

Locus rule (stated in every output): input SNPs are sorted by chromosome and GRCh37 position and merged
into one locus whenever the gap to the previous SNP on the same chromosome is <= 500,000 bp (single
linkage, 500 kb merging); S3/S4 of ref 26 carry no locus definitions.

  python e2_locus_analysis.py A   supporting genes vs distinct contributing loci per significant pathway (no API calls)
  python e2_locus_analysis.py B   5 locus-collapsed union-arm reruns, one seeded random SNP per locus (5 PANTHER calls)
"""
import csv
import json
import random
import sys
from collections import defaultdict

import pandas as pd

from common import INPUT_CSV, OUT, log
from panther_client import overrep, true_call_count
from s4_panther_runs import summarize

S1, S4, E2 = OUT / "step1", OUT / "step4", OUT / "e2"
GAP = 500_000
RULE = "loci = input SNPs merged when within 500 kb of the previous SNP on the same chromosome (single linkage, GRCh37)"
PATHWAYS = ["TGF-beta signaling pathway", "Gonadotropin-releasing hormone receptor pathway",
            "Alzheimer disease-presenilin pathway", "Cadherin signaling pathway"]
SEEDS = [20261027 + i for i in range(1, 6)]


def loci():
    snps = sorted(csv.DictReader(INPUT_CSV.read_text(encoding="utf-8-sig").splitlines()),
                  key=lambda r: (int(r["chr"]), int(r["pos"])))
    out, n, prev = {}, 0, None
    for r in snps:
        c, p = int(r["chr"]), int(r["pos"])
        if prev is None or c != prev[0] or p - prev[1] > GAP:
            n += 1
        out[r["rsID"]] = {"locus": f"L{n:03d}", "chr": c, "pos": p}
        prev = (c, p)
    return out


def part_a():
    E2.mkdir(parents=True, exist_ok=True)
    loc = loci()
    per_rsid = json.loads((S1 / "observed_arm_gene_lists.json").read_text(encoding="utf-8"))["per_rsid"]["union"]
    raw_to_snps = defaultdict(set)
    for rs, raws in per_rsid.items():
        for r in raws:
            raw_to_snps[r].add(rs)
    obs = json.loads((S4 / "panther" / "union" / "observed.json").read_text(encoding="utf-8"))
    # per-term mapped input IDs are in the cached response; summarize() kept mapped_ids for significant terms
    rows = []
    for t in obs["sig_terms"]:
        snps = {s for r in t.get("mapped_ids", []) for s in raw_to_snps.get(r, set())}
        loci_hit = sorted({loc[s]["locus"] for s in snps})
        rows.append({"pathway": t["label"], "fdr": t["fdr"], "supporting_genes": t["number_in_list"],
                     "contributing_snps": len(snps), "distinct_loci": len(loci_hit),
                     "snps": ";".join(sorted(snps)), "loci": ";".join(loci_hit)})
    pd.DataFrame(rows).to_csv(E2 / "pathway_genes_vs_loci.csv", index=False)
    pd.DataFrame([{"rsID": k, **v} for k, v in loc.items()]).to_csv(E2 / "snp_loci_500kb.csv", index=False)
    n_loci = len({v["locus"] for v in loc.values()})
    multi = sum(1 for l in {v["locus"] for v in loc.values()} if sum(v["locus"] == l for v in loc.values()) > 1)
    text = [f"E2 part A (S3 input, fixed extractor, union arm). Rule: {RULE}.",
            f"204 input SNPs -> {n_loci} distinct loci ({multi} loci contain more than one SNP).", ""]
    for r in rows:
        text.append(f"{r['pathway']}: {r['supporting_genes']} supporting genes from {r['contributing_snps']} SNPs in "
                    f"{r['distinct_loci']} distinct loci (FDR {r['fdr']:.2g})")
    (E2 / "e2_part_a_summary.txt").write_text("\n".join(text) + "\n", encoding="utf-8")
    print("\n".join(text))


def part_b():
    E2.mkdir(parents=True, exist_ok=True)
    loc = loci()
    per_rsid = json.loads((S1 / "observed_arm_gene_lists.json").read_text(encoding="utf-8"))["per_rsid"]["union"]
    members = defaultdict(list)
    for rs, v in loc.items():
        members[v["locus"]].append(rs)
    c0 = true_call_count()
    reps = []
    for i, seed in enumerate(SEEDS, start=1):
        rng = random.Random(seed)
        chosen = [rng.choice(sorted(members[l])) for l in sorted(members)]
        genes = sorted({g for rs in chosen for g in per_rsid.get(rs, [])})
        data, cached = overrep(genes, f"e2/locus_collapse_rep{i}_seed{seed}")
        s = summarize(data)
        by = {t["label"]: t for t in s["all_terms"]}
        reps.append({"replicate": i, "seed": seed, "snps_kept": len(chosen), "genes_sent": len(genes), "from_cache": cached,
                     "n_sig": s["n_sig_over"], **{f"{p}|fdr": by.get(p, {}).get("fdr") for p in PATHWAYS},
                     **{f"{p}|n": by.get(p, {}).get("number_in_list") for p in PATHWAYS},
                     "chosen_snps": ";".join(chosen)})
    df = pd.DataFrame(reps)
    df.to_csv(E2 / "locus_collapse_replicates.csv", index=False)
    lines = [f"E2 part B: 5 locus-collapsed reruns of the union arm. Rule: {RULE}; one SNP per locus drawn with "
             f"random.Random(seed).choice over the locus members sorted by rsID; seeds {SEEDS}.",
             f"SNPs kept per replicate: {df.snps_kept.iloc[0]}; genes sent: {df.genes_sent.min()} to {df.genes_sent.max()}.", ""]
    for p in PATHWAYS:
        f, n = df[f"{p}|fdr"], df[f"{p}|n"]
        lines.append(f"{p}: FDR {f.min():.2g} to {f.max():.2g} (significant in {(f < 0.05).sum()}/5); supporting genes {n.min()} to {n.max()}")
    lines.append(f"PANTHER calls this part: {true_call_count() - c0}")
    (E2 / "e2_part_b_summary.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))
    log("E2 part B: locus-collapsed union reruns", [RULE, f"seeds {SEEDS}", *lines[2:]])


if __name__ == "__main__":
    {"A": part_a, "B": part_b}[sys.argv[1]]()
