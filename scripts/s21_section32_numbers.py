"""Section 3.2 numbers from the existing outputs (no API calls; reads files and the PANTHER response cache only).

Inputs: outputs/step1 (observed_source_membership.csv = UpSet table, genes_per_snp*.csv, observed_arm_gene_lists.json,
snp_gene_map_by_arm.csv), outputs/step4/panther/<arm>/observed.json (per-arm observed results), outputs/step4/cache
(raw PANTHER responses for the per-arm observed lists), outputs/step5/null_genes_per_snp_summary.txt.
Output: outputs/step6/section32_numbers.json
"""
import ast
import csv
import hashlib
import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
S1, S4, S5, S6 = (ROOT / "outputs" / s for s in ("step1", "step4", "step5", "step6"))
SIX = ["ANNOVAR_ensembl_Gene_ID", "ANNOVAR_refseq_Gene_ID", "SnpEff_ensembl_Gene_ID", "SnpEff_refseq_Gene_ID",
       "VEP_ensembl_Gene_ID", "VEP_refseq_Gene_Name"]
ENH = "enhancer_linked_genes"
SEVEN = SIX + [ENH]
ARMS = SEVEN + ["union", "union_no_enhancer"]
TABLE1 = ["TGF-beta signaling pathway", "Gonadotropin-releasing hormone receptor pathway",
          "Alzheimer disease-presenilin pathway", "Cadherin signaling pathway"]


def rows(p):
    return list(csv.DictReader(p.read_text(encoding="utf-8-sig").splitlines()))


def membership_stats(members):
    """members: gene -> set of sources (of the seven)."""
    per = {s: sum(s in m for m in members.values()) for s in SEVEN}
    six = {s: per[s] for s in SIX}
    return {
        "n_genes_union": len(members),
        "per_source": per,
        "annotator_min": [min(six.values()), [s for s, v in six.items() if v == min(six.values())]],
        "annotator_max": [max(six.values()), [s for s, v in six.items() if v == max(six.values())]],
        "enhancer": per[ENH],
        "enhancer_unique": sum(m == {ENH} for m in members.values()),
        "in_all_six_annotator_sources": sum(set(SIX) <= m for m in members.values()),
        "in_all_seven": sum(set(SEVEN) <= m for m in members.values()),
        "in_exactly_one_source": sum(len(m) == 1 for m in members.values()),
        "unique_per_source": {s: sum(m == {s} for m in members.values()) for s in SEVEN},
    }


def panther_genes(genes):
    blob = json.dumps({"genes": sorted(set(genes)), "dataset": "ANNOT_TYPE_ID_PANTHER_PATHWAY", "test": "FISHER",
                       "correction": "FDR"}, separators=(",", ":"))
    p = S4 / "cache" / f"{hashlib.sha256(blob.encode()).hexdigest()}.json"
    res = json.loads(p.read_text(encoding="utf-8"))["response"]["results"]  # missing cache -> error, never a call
    terms = res["result"] if isinstance(res["result"], list) else [res["result"]]
    keys = set()
    for t in terms:
        for x in str((t.get("input_list") or {}).get("mapped_panther_ids", "")).split(","):
            if x.strip():
                m = re.search(r"HGNC=(\d+)", x)
                keys.add(f"HGNC:{m.group(1)}" if m else f"panther:{x.strip()}")
    mapped = {x.strip() for x in str(res["input_list"].get("mapped_ids", "")).split(",") if x.strip()}
    return keys, mapped


def main():
    out = {}

    # 1. per-source gene counts
    upset = rows(S1 / "observed_source_membership.csv")
    out["1_upset_table_hgnc_coding_genes"] = membership_stats(
        {r["hgnc_id"]: {s for s in SEVEN if r[s] == "1"} for r in upset})
    lists = json.loads((S1 / "observed_arm_gene_lists.json").read_text(encoding="utf-8"))["gene_lists"]
    pg = {arm: panther_genes(lists[arm]) for arm in ARMS}
    pmembers = {}
    for s in SEVEN:
        for g in pg[s][0]:
            pmembers.setdefault(g, set()).add(s)
    st = membership_stats(pmembers)
    st["distinct_panther_genes_by_arm"] = {arm: len(pg[arm][0]) for arm in ARMS}
    st["union_arm_equals_union_of_single_source_arms"] = pg["union"][0] == set(pmembers)
    out["1_panther_mapped_genes"] = st

    # 2. coverage
    gps = rows(S1 / "genes_per_snp.csv")
    raw = rows(S1 / "genes_per_snp_raw_ids.csv")
    n = len(gps)

    def cover(rs, col):
        k = sum(int(r[col]) > 0 for r in rs)
        return {"n": k, "pct": round(100 * k / n, 1), "pct_no_gene": round(100 * (n - k) / n, 1)}

    cov = {"n_variants": n}
    for label, rs, suffix in (("hgnc_coding", gps, ""), ("raw_ids", raw, "")):
        cov[label] = {c: cover(rs, f"n_{c}") for c in SEVEN + ["union", "union_no_enhancer", "proximal", "enhancer"]}
    # PANTHER-mapped coverage: a variant is covered if any of its union raw IDs is in PANTHER's mapped_ids
    # (".N" suffix dropped, since PANTHER lists HLA-C.7 as HLA-C).
    smap = rows(S1 / "snp_gene_map_by_arm.csv")
    for arm in SEVEN + ["union"]:
        mapped = pg[arm][1]
        hit = {r["rsID"] for r in smap if (arm == "union" or r["source"] == arm)
               and (r["raw_id"] in mapped or re.sub(r"\.\d+$", "", r["raw_id"]) in mapped)}
        cov.setdefault("panther_mapped", {})[arm] = {"n": len(hit), "pct": round(100 * len(hit) / n, 1),
                                                     "pct_no_gene": round(100 * (n - len(hit)) / n, 1)}
    out["2_coverage"] = cov

    # 3. genes per variant
    import statistics
    gpv = {}
    for label, rs in (("hgnc_coding", gps), ("raw_ids", raw)):
        v = [int(r["n_union"]) for r in rs]
        gpv[label] = {"median": statistics.median(v), "max": max(v), "mean": round(statistics.mean(v), 2)}
    txt = (S5 / "null_genes_per_snp_summary.txt").read_text(encoding="utf-8")
    gpv["observed_vs_null_line"] = next(line for line in txt.splitlines()
                                        if line.startswith("n_union, variants with an AnnoQ row"))
    out["3_genes_per_variant_union"] = gpv

    # 4. per-arm observed over-representation for the four Table 1 pathways
    arms = {}
    for arm in ARMS:
        obs = json.loads((S4 / "panther" / arm / "observed.json").read_text(encoding="utf-8"))
        terms = obs["all_terms"]
        terms = ast.literal_eval(terms) if isinstance(terms, str) else terms
        by = {t["label"]: t for t in terms}
        arms[arm] = {"genes_sent": obs["n_genes_sent"], "n_sig": obs["n_sig_over"], "pathways": {
            p: {"fdr": by[p]["fdr"], "n_genes": by[p]["number_in_list"], "plus_minus": by[p]["plus_minus"],
                "significant": by[p]["fdr"] < 0.05 and by[p]["plus_minus"] == "+",
                "miss": None if by[p]["fdr"] < 0.05 else ("absent" if by[p]["number_in_list"] == 0
                                                          else "fdr_short")} for p in TABLE1}}
    out["4_per_arm"] = arms

    # 5. figures
    out["5_figures"] = {str(p.relative_to(ROOT)): p.exists() for p in (
        S1 / "genes_per_snp_hist.png", S1 / "genes_per_snp_hist.pdf", S1 / "genes_per_snp_by_source.png",
        S1 / "genes_per_snp_by_source.pdf", S5 / "genes_per_snp_observed_vs_null.png",
        S5 / "genes_per_snp_observed_vs_null.pdf", S1 / "observed_source_membership.csv")}
    S6.mkdir(exist_ok=True)
    (S6 / "section32_numbers.json").write_text(json.dumps(out, indent=1, default=list), encoding="utf-8")
    print(json.dumps(out, indent=1, default=list))


if __name__ == "__main__":
    main()
