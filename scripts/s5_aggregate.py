"""Step 5: aggregate null calibration across the nine arms.

Primary endpoint per arm: fraction of null sets with >= 1 over-represented ("+") PANTHER pathway
at FDR < 0.05, excluding UNCLASSIFIED, with a Wilson 95% CI. Also: mean significant terms per
null set, mean genes sent per set, the observed set's genes and significant terms alongside, and
the top 15 recurring false-positive term labels per arm.

Observed-vs-null position (no API calls): (a) number of significant over-represented pathways
(higher = more extreme) and (b) minimum raw FDR over over-represented pathways excluding
UNCLASSIFIED (1.0 if a set has none; lower = more extreme). Percentile = mid-rank
100 x (less extreme + 0.5 x ties) / 300; empirical p = (1 + #null as or more extreme) / 301.
"""
import json
import math
from collections import Counter, defaultdict

import pandas as pd

from common import ARMS, OUT, arm_mapping, read_annoq_tsv

S3, S4, S5 = OUT / "step3", OUT / "step4" / "panther", OUT / "step5"
N_SETS = 300
# query variants (sampler "query" column) with < 50 distinct matched controls (Step 2 gate)
try:  # query variants with < 50 distinct matched controls, from this run's Step 2 gate
    LOW_DIVERSITY = {q for q, _ in json.loads((OUT / "step2" / "matching_summary.json").read_text(encoding="utf-8"))["query_lt_50_distinct"]}
except FileNotFoundError:
    LOW_DIVERSITY = set()


def wilson(k: int, n: int, z: float = 1.959964) -> tuple[float, float]:
    if n == 0:
        return float("nan"), float("nan")
    p = k / n
    denom = 1 + z * z / n
    centre = (p + z * z / (2 * n)) / denom
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / denom
    return max(0.0, centre - half), min(1.0, centre + half)


def min_fdr(rec: dict) -> float:
    """Raw minimum FDR over over-represented ("+") pathways, excluding UNCLASSIFIED; 1.0 if none."""
    vals = [t["fdr"] for t in rec["all_terms"]
            if t["plus_minus"] == "+" and "UNCLASSIFIED" not in str(t["label"]).upper()]
    return min(vals) if vals else 1.0


def empirical_position(obs: float, null: list[float], higher_is_extreme: bool) -> tuple[float, float]:
    """(mid-rank percentile of obs among nulls, empirical p with +1 correction)."""
    n = len(null)
    if higher_is_extreme:
        less, ties, more_or_eq = sum(v < obs for v in null), sum(v == obs for v in null), sum(v >= obs for v in null)
    else:
        less, ties, more_or_eq = sum(v > obs for v in null), sum(v == obs for v in null), sum(v <= obs for v in null)
    return 100 * (less + 0.5 * ties) / n, (1 + more_or_eq) / (n + 1)


def position_columns(obs: dict, sets: list[dict]) -> dict:
    """Observed run vs its null sets: (a) number of significant pathways, (b) minimum FDR."""
    pa, pa_p = empirical_position(obs["n_sig_over"], [s["n_sig_over"] for s in sets], higher_is_extreme=True)
    ob_min = min_fdr(obs)
    pb, pb_p = empirical_position(ob_min, [min_fdr(s) for s in sets], higher_is_extreme=False)
    return {"observed_n_sig_percentile": round(pa, 1), "observed_n_sig_empirical_p": round(pa_p, 4),
            "observed_min_fdr": float(f"{ob_min:.3g}"),
            "observed_min_fdr_percentile": round(pb, 1), "observed_min_fdr_empirical_p": round(pb_p, 4)}


def gene_sources(arm: str, null_sets: list[dict], nulls_df) -> list[dict]:
    """Per null set: raw gene ID -> set of query variants whose control maps to it."""
    m = arm_mapping(nulls_df, ARMS[arm], force_chr_pos_keys=True)
    out = []
    for s in null_sets:
        src = defaultdict(set)
        for query, ctrl in s.items():
            c, p = ctrl.split(":")[:2]
            for g in m.get(f"chr{c.removeprefix('chr')}:{p}", []):
                src[g].add(query)
        out.append(src)
    return out


def main():
    S5.mkdir(parents=True, exist_ok=True)
    null_sets = json.loads((S3 / "null_sets.json").read_text(encoding="utf-8"))["sets"]
    nulls_df = read_annoq_tsv(S3 / "nulls_annoq.tsv")
    rows, recurring = [], {}
    for arm in ARMS:
        sets = [json.loads((S4 / arm / f"set_{k:03d}.json").read_text(encoding="utf-8")) for k in range(N_SETS)]
        obs = json.loads((S4 / arm / "observed.json").read_text(encoding="utf-8"))
        k = sum(s["n_sig_over"] > 0 for s in sets)
        lo, hi = wilson(k, len(sets))
        counts = Counter(t["label"] for s in sets for t in s["sig_terms"])
        sources = gene_sources(arm, null_sets, nulls_df)
        recurring[arm] = []
        for lab, n in counts.most_common(15):
            # control-recycling check: share of the term's supporting genes that come only from the
            # four low-diversity variants' controls, averaged over the null sets where it is significant
            shares = []
            for i, s in enumerate(sets):
                for t in s["sig_terms"]:
                    if t["label"] == lab and t.get("mapped_ids"):
                        g = t["mapped_ids"]
                        shares.append(sum(bool(sources[i].get(x)) and sources[i][x] <= LOW_DIVERSITY for x in g) / len(g))
            mean_share = sum(shares) / len(shares) if shares else None
            recurring[arm].append({"term": lab, "n_null_sets": n, "fraction": round(n / len(sets), 4),
                                   "mean_share_supporting_genes_only_from_low_diversity_variants":
                                       None if mean_share is None else round(mean_share, 3),
                                   "flag_possible_control_recycling_artifact": bool(mean_share is not None and mean_share > 0.5)})
        rows.append({
            "arm": arm, "n_null_sets": len(sets), "null_sets_with_ge1_sig": k,
            "fwer_rate": round(k / len(sets), 4), "wilson_lo": round(lo, 4), "wilson_hi": round(hi, 4),
            "mean_sig_terms_per_null_set": round(sum(s["n_sig_over"] for s in sets) / len(sets), 3),
            "mean_genes_per_null_set": round(sum(s["n_genes_sent"] for s in sets) / len(sets), 1),
            "mean_panther_mapped_per_null_set": round(sum((s["panther_mapped_count"] or 0) for s in sets) / len(sets), 1),
            "null_sets_with_zero_genes": sum(s["n_genes_sent"] == 0 for s in sets),
            "observed_genes_sent": obs["n_genes_sent"], "observed_panther_mapped": obs["panther_mapped_count"],
            "observed_n_sig": obs["n_sig_over"],
            "observed_sig_terms": "; ".join(f"{t['label']} ({t['fdr']:.2g})" for t in obs["sig_terms"]),
            "observed_sig_terms_seen_in_null_sets": "; ".join(
                f"{t['label']} {counts.get(t['label'], 0)}/{len(sets)}" for t in obs["sig_terms"]),
            "top15_terms_flagged_control_recycling": "; ".join(
                r["term"] for r in recurring[arm] if r["flag_possible_control_recycling_artifact"]),
            **position_columns(obs, sets),
        })
    df = pd.DataFrame(rows)
    df.to_csv(S5 / "calibration_summary.csv", index=False)
    (S5 / "recurring_false_positive_terms.json").write_text(json.dumps(recurring, indent=1), encoding="utf-8")
    print(df.drop(columns=["observed_sig_terms"]).to_string(index=False))


if __name__ == "__main__":
    main()
