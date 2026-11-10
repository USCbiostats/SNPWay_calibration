"""Step 4: PANTHER runs (fixed extractor; raw per-arm IDs as PANTHER input, exactly as the tool sends).

  python s4_panther_runs.py nullgenes          build per-arm gene lists for every null set (no network)
  python s4_panther_runs.py observed-fixed     E3: fixed-extractor observed union vs as-deployed call
  python s4_panther_runs.py smoke              E4: 3 null sets, union arm -> smoke_report.md
  python s4_panther_runs.py full               E5: 9 arms x (observed + 300 null sets), resumable
  python s4_panther_runs.py raw-vs-harmonized  E6: union observed, raw tool IDs vs harmonized coding symbols

One JSON per (arm, set) in outputs/step4/panther/<arm>/; existing files are skipped (resumable).
Gene lists are sent sorted; the backend sends list(set(...)), same contents, order irrelevant.
"""
import json
import sys

import pandas as pd

from common import ARMS, OUT, arm_mapping, log, read_annoq_tsv
from panther_client import spacing, true_call_count, overrep

S1, S3, S4 = OUT / "step1", OUT / "step3", OUT / "step4"
PANTHER_DIR = S4 / "panther"
FDR = 0.05


def summarize(data: dict) -> dict:
    results = data.get("results", {})
    rows = results.get("result", [])
    rows = [rows] if isinstance(rows, dict) else rows
    terms, mapped = [], {}
    for r in rows:
        term = r.get("term", {}) or {}
        terms.append({"id": term.get("id", ""), "label": term.get("label", ""), "plus_minus": r.get("plus_minus"),
                      "fdr": float(r.get("fdr", 1.0)), "pValue": float(r.get("pValue", 1.0)),
                      "fold_enrichment": r.get("fold_enrichment"), "number_in_list": r.get("number_in_list"),
                      "number_in_reference": r.get("number_in_reference"), "expected": r.get("expected")})
        ids = (r.get("input_list") or {}).get("mapped_ids", "")
        mapped[term.get("label", "")] = [g.strip() for g in (ids if isinstance(ids, list) else str(ids).split(",")) if g.strip()]
    sig = [{**t, "mapped_ids": mapped.get(t["label"], [])} for t in terms
           if t["plus_minus"] == "+" and t["fdr"] < FDR and "UNCLASSIFIED" not in str(t["label"]).upper()]
    il = results.get("input_list", {}) or {}
    return {"n_terms": len(terms), "n_sig_over": len(sig),
            "sig_terms": sorted(sig, key=lambda t: t["fdr"]),
            "panther_mapped_count": il.get("mapped_count"), "panther_unmapped_count": il.get("unmapped_count"),
            "annot_version_release_date": results.get("annot_version_release_date"),
            "tool_release_date": results.get("tool_release_date"), "all_terms": terms}


def run_one(arm: str, set_id: str, genes: list[str]) -> dict:
    out = PANTHER_DIR / arm / f"{set_id}.json"
    if out.exists():
        return json.loads(out.read_text(encoding="utf-8"))
    data, cached = overrep(genes, f"{arm}/{set_id}")
    rec = {"arm": arm, "set": set_id, "n_genes_sent": len(genes), "from_cache": cached, **summarize(data)}
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(rec, indent=1), encoding="utf-8")
    return rec


def observed_lists() -> dict:
    return json.loads((S1 / "observed_arm_gene_lists.json").read_text(encoding="utf-8"))["gene_lists"]


def build_null_genes():
    sets = json.loads((S3 / "null_sets.json").read_text(encoding="utf-8"))["sets"]
    df = read_annoq_tsv(S3 / "nulls_annoq.tsv")
    out = {}
    for arm, cols in ARMS.items():
        m = arm_mapping(df, cols, force_chr_pos_keys=True)  # keys "chr<C>:<POS>", as the backend's ids input
        per_set = []
        for s in sets:
            keys = {f"chr{v.split(':')[0].removeprefix('chr')}:{v.split(':')[1]}" for v in s.values()}
            per_set.append(sorted({g for k in keys for g in m.get(k, [])}))
        out[arm] = per_set
    (S3 / "null_arm_gene_lists.json").write_text(json.dumps(out), encoding="utf-8")
    print({arm: f"mean genes/set {sum(map(len, v)) / len(v):.1f}" for arm, v in out.items()})


def null_genes() -> dict:
    return json.loads((S3 / "null_arm_gene_lists.json").read_text(encoding="utf-8"))


def observed_fixed():
    rec = run_one("union", "observed", observed_lists()["union"])
    deployed = json.loads((S4 / "as_deployed" / "union_observed.json").read_text(encoding="utf-8"))
    dep = {t["label"]: t["fdr"] for t in deployed["sig_terms"]}
    fix = {t["label"]: t["fdr"] for t in rec["sig_terms"]}
    rows = [{"pathway": p, "fdr_as_deployed": dep.get(p), "fdr_fixed": fix.get(p)} for p in sorted(set(dep) | set(fix))]
    report = {"n_genes_as_deployed": deployed["n_genes_sent"], "n_genes_fixed": rec["n_genes_sent"],
              "same_significant_set": set(dep) == set(fix), "pathways": rows}
    (S4 / "observed_union_fixed_vs_deployed.json").write_text(json.dumps(report, indent=1), encoding="utf-8")
    print(json.dumps(report, indent=1))


def smoke():
    genes = null_genes()["union"]
    lines = ["# PANTHER smoke test: union arm, null sets 0-2", "",
             f"Spacing {spacing():.0f} s; true PANTHER calls before smoke: {true_call_count()}", "",
             "| set | genes sent | from cache | terms | over-represented at FDR < 0.05 (excl. UNCLASSIFIED) | mapped / unmapped |",
             "|---|---|---|---|---|---|"]
    errors = []
    for k in range(3):
        try:
            r = run_one("union", f"set_{k:03d}", genes[k])
            lines.append(f"| {k} | {r['n_genes_sent']} | {r['from_cache']} | {r['n_terms']} | {r['n_sig_over']} "
                         f"({', '.join(t['label'] for t in r['sig_terms']) or 'none'}) | "
                         f"{r['panther_mapped_count']} / {r['panther_unmapped_count']} |")
        except Exception as exc:  # noqa: BLE001
            errors.append(f"set {k}: {exc}")
    lines += ["", f"True PANTHER calls after smoke: {true_call_count()}", "",
              "Errors: " + ("; ".join(errors) if errors else "none")]
    (S4 / "smoke_report.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))
    if errors:
        sys.exit(1)


def full():
    obs, nulls = observed_lists(), null_genes()
    for arm in ARMS:
        run_one(arm, "observed", obs[arm])
        for k, genes in enumerate(nulls[arm]):
            run_one(arm, f"set_{k:03d}", genes)
        print(f"{arm} done; true calls so far {true_call_count()}", flush=True)
    log("Step 4: full PANTHER run complete", [f"true PANTHER calls (cumulative, incl. retries): {true_call_count()}",
                                              f"final spacing {spacing():.0f} s"])


def raw_vs_harmonized():
    raw = run_one("union", "observed", observed_lists()["union"])
    long_df = pd.read_csv(S1 / "snp_gene_map_by_arm.csv", dtype=str).fillna("")
    coding = sorted(set(long_df.loc[long_df.match_status == "matched", "symbol"]))
    harm = run_one("union_harmonized", "observed", coding)

    def table(r):
        return {t["label"]: t for t in r["all_terms"]}
    a, b = table(raw), table(harm)
    rows = []
    for label in sorted(set(a) | set(b)):
        ta, tb = a.get(label, {}), b.get(label, {})
        rows.append({"term": label, "raw_plus_minus": ta.get("plus_minus"), "raw_fdr": ta.get("fdr"),
                     "raw_n_in_list": ta.get("number_in_list"), "harm_plus_minus": tb.get("plus_minus"),
                     "harm_fdr": tb.get("fdr"), "harm_n_in_list": tb.get("number_in_list"),
                     "raw_sig_over": label in {t["label"] for t in raw["sig_terms"]},
                     "harm_sig_over": label in {t["label"] for t in harm["sig_terms"]}})
    pd.DataFrame(rows).to_csv(S4 / "observed_union_raw_vs_harmonized.csv", index=False)
    rep = {"raw_ids_sent": raw["n_genes_sent"], "harmonized_symbols_sent": harm["n_genes_sent"],
           "raw_mapped": raw["panther_mapped_count"], "harm_mapped": harm["panther_mapped_count"],
           "raw_sig": [(t["label"], t["fdr"]) for t in raw["sig_terms"]],
           "harm_sig": [(t["label"], t["fdr"]) for t in harm["sig_terms"]],
           "same_significant_set": {t["label"] for t in raw["sig_terms"]} == {t["label"] for t in harm["sig_terms"]}}
    (S4 / "observed_union_raw_vs_harmonized.json").write_text(json.dumps(rep, indent=1), encoding="utf-8")
    print(json.dumps(rep, indent=1))


if __name__ == "__main__":
    {"nullgenes": build_null_genes, "observed-fixed": observed_fixed, "smoke": smoke, "full": full,
     "raw-vs-harmonized": raw_vs_harmonized}[sys.argv[1]]()
