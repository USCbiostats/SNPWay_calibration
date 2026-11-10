"""E3 follow-up, no network: g:SNPense's protein-coding genes (outputs/e3/raw/snpense_response.json, Ensembl IDs
resolved to HGNC via coding_reference.csv, as in e3_gprofiler.py report) against each of our seven source arms and
the union, from the membership files:
  PANTHER-mapped  outputs/step1/observed_source_membership_panther.csv (the UpSet input)
  HGNC coding     outputs/step1/observed_source_membership.csv (251 genes)
Writes outputs/e3/e3_containment.json.
"""
import csv
import json

from common import OUT, ROOT, SOURCE_COLS

E3 = OUT / "e3"


def main():
    snp = json.loads((E3 / "raw" / "snpense_response.json").read_text(encoding="utf-8"))
    ref = {r["ensembl_gene_id"]: (r["hgnc_id"], r["symbol"])
           for r in csv.DictReader((ROOT / "reference" / "coding_reference.csv").open(encoding="utf-8")) if r["ensembl_gene_id"]}
    gp = {ref[g][0]: ref[g][1] for r in snp["result"] for g in (r.get("ensgs") or []) if g in ref}
    out = {"gprofiler_protein_coding_genes": len(gp)}
    for view, path, key in (("panther_mapped", "observed_source_membership_panther.csv", "panther_gene"),
                            ("hgnc_coding", "observed_source_membership.csv", "hgnc_id")):
        rows = list(csv.DictReader((OUT / "step1" / path).open(encoding="utf-8")))
        arms = {c: {r[key] for r in rows if r[c] == "1"} for c in SOURCE_COLS}
        arms["union"] = {r[key] for r in rows}
        arms["union_no_enhancer"] = set().union(*(arms[c] for c in SOURCE_COLS if c != "enhancer_linked_genes"))
        res = {}
        for arm, genes in arms.items():
            inside = set(gp) & genes
            res[arm] = {"arm_size": len(genes), "contained": len(inside), "outside": sorted(gp[h] for h in set(gp) - genes),
                        "jaccard": round(len(inside) / len(set(gp) | genes), 3),
                        "arm_genes_not_in_gprofiler": len(genes - set(gp))}
        single = {a: r for a, r in res.items() if a in SOURCE_COLS}
        best = max(single, key=lambda a: (single[a]["contained"], single[a]["jaccard"]))
        out[view] = {"per_arm": res, "closest_single_arm_by_containment_then_jaccard": best,
                     "closest_single_arm_by_jaccard": max(single, key=lambda a: single[a]["jaccard"]),
                     "single_arms_fully_containing": [a for a, r in single.items() if r["contained"] == len(gp)]}
    (E3 / "e3_containment.json").write_text(json.dumps(out, indent=1), encoding="utf-8")
    for view in ("panther_mapped", "hgnc_coding"):
        print(f"== {view}: closest {out[view]['closest_single_arm_by_containment_then_jaccard']}, by Jaccard "
              f"{out[view]['closest_single_arm_by_jaccard']}, full containment: {out[view]['single_arms_fully_containing']}")
        for arm, r in out[view]["per_arm"].items():
            print(f"  {arm:26} size {r['arm_size']:>3} contained {r['contained']:>2}/{len(gp)} J {r['jaccard']} "
                  f"outside {r['outside']}")


if __name__ == "__main__":
    main()
