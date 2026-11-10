"""E4d report, no network: from outputs/e4/scz/scz_run_summary.json, scz_response.json and scz_go_bp_response.json.
Glutamate-receptor pathways (PANTHER Pathways, whatever their FDR) and GO BP terms; ionotropic glutamate receptor
pathway context from the calibration (outputs/step5/recurring_false_positive_terms.json, union arm).
Writes outputs/e4/scz/scz_report.json and scz_go_bp_significant.csv.
"""
import csv
import json
import re

from common import OUT
from e4_followup_panther import row, symbolizer, terms

SCZ = OUT / "e4" / "scz"


def main():
    s = json.loads((SCZ / "scz_run_summary.json").read_text(encoding="utf-8"))
    body = json.loads((SCZ / "scz_response.json").read_text(encoding="utf-8"))
    p = s["pathways"]
    sym = symbolizer()
    go = [row(t, sym) for t in terms(SCZ / "scz_go_bp_response.json") if t.get("plus_minus") == "+"]
    go_sig = sorted((r for r in go if r["fdr"] < 0.05), key=lambda r: r["fdr"])
    rec = json.loads((OUT / "step5" / "recurring_false_positive_terms.json").read_text(encoding="utf-8"))
    iono_null = {arm: next((r["n_null_sets"] for r in rows if "onotropic glutamate" in r["term"]), 0)
                 for arm, rows in rec.items()}
    union_null = {r["term"]: r["n_null_sets"] for r in rec["union"]}
    support = {}
    for x in body["overrepresentation_results"]:
        if x["fdr"] < 0.05 and x["overUnder"] == "+" and x["process"] != "UNCLASSIFIED" or re.search("glutamate", x["process"], re.I):
            ids = set(x["mapped_ids"])
            vs = sorted(v for v, g in body["rsId_genes_map"].items() if ids & set(g))
            support[x["process"]] = {"panther_genes": x["uploadCount"], "supporting_variants": len(vs), "variants": vs,
                                     "crc_union_null_sets_of_300": union_null.get(x["process"], 0)}
    out = {
        "input_report_summary": p["input_report_summary"],
        "no_record": [v["input"] for v in body["input_report"]["variants"] if v["status"] == "no_record"],
        "annoq_coverage_pct": p["annoq_coverage_pct"], "identifiers_sent": p["identifiers_sent"],
        "identifiers_mapped_by_panther": p["identifiers_mapped_by_panther"],
        "hgnc_genes_panther_mapped": p["hgnc_genes_panther_mapped"],
        "variants_with_panther_mapped_gene": p["variants_with_panther_mapped_gene"],
        "enhancer": {k: v for k, v in p["enhancer"].items() if k != "variants_only_enhancer_list"},
        "variant_support": p["variant_support"], "annovar_refseq_intergenic": p["annovar_refseq_intergenic"],
        "significant_pathways": [{k: v for k, v in x.items() if k != "mapped_ids"} | {"genes": sorted({sym(i) for i in x["mapped_ids"]})}
                                 for x in p["significant_pathways"]],
        "glutamate_pathways_panther": [{k: v for k, v in g.items() if k != "mapped_ids"} | {"genes": sorted({sym(i) for i in g["mapped_ids"]})}
                                       for g in p["glutamate_pathways_all"]],
        "go_bp_significant_n": len(go_sig),
        "go_bp_significant": go_sig,
        "go_bp_glutamate_terms_significant": [r for r in go_sig if re.search("glutamat", r["name"], re.I)],
        "go_bp_synaptic_terms_significant_n": sum(bool(re.search("synap", r["name"], re.I)) for r in go_sig),
        "calibration_context_ionotropic_null_sets": iono_null,
        "pathway_variant_support_and_null_context": support,
    }
    (SCZ / "scz_report.json").write_text(json.dumps(out, indent=1), encoding="utf-8")
    with (SCZ / "scz_go_bp_significant.csv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["id", "name", "fdr", "p_value", "number_in_list", "expected", "fold_enrichment", "genes"])
        for r in go_sig:
            w.writerow([r["id"], r["name"], r["fdr"], r["p_value"], r["number_in_list"], r["expected"],
                        r["fold_enrichment"], ";".join(r["genes"])])
    print(json.dumps({k: v for k, v in out.items() if k != "go_bp_significant"}, indent=1)[:6000])
    for r in go_sig[:30]:
        print(f"  {r['id']} {r['name']} FDR {r['fdr']:.3g} n {r['number_in_list']}")


if __name__ == "__main__":
    main()
