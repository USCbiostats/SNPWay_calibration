"""E4 follow-up, no network: from the saved E4 runs (outputs/e4/<list>_response.json, <list>_annoq.tsv), with the
CRC S3 list (outputs/step1) for context.
  - variant support classes from the backend provenance labels: genic annotator column; ANNOVAR closest-gene
    fallback only (plus enhancer); enhancer only
  - intergenic share (ANNOVAR RefSeq genic column without a gene, i.e. the closest-gene fallback applies)
  - breast: allele type of the variants with no AnnoQ record (Supplementary Table 6 alleles)
  - lipids: where canonical LDL/TC genes landed (PANTHER-mapped, pathway or UNCLASSIFIED)
Writes outputs/e4/e4_report.json.
"""
import csv
import json
from collections import Counter

from common import OUT, read_annoq_tsv  # noqa: F401  (read_annoq_tsv unused: the E4 TSVs are the backend's own)

E4 = OUT / "e4"
ENH = "enhancer_linked_genes"
CLOSEST = {"ANNOVAR_ensembl_Closest_gene", "ANNOVAR_refseq_Closest_gene"}
LIPID_GENES = ["LDLR", "APOB", "PCSK9", "APOE", "APOC1", "HMGCR", "CETP", "LPL", "ABCG5", "ABCG8", "NPC1L1",
               "LDLRAP1", "ANGPTL3", "SORT1", "CELSR2", "MYLIP", "HNF1A", "LIPC", "TRIB1", "FADS1", "FADS2", "ABCA1"]


def support_classes(sources):
    out = Counter()
    for genes in sources.values():
        cols = {c for cs in genes.values() for c in cs}
        if not cols:
            out["no_gene"] += 1
        elif cols - CLOSEST - {ENH}:
            out["genic_annotator"] += 1
        elif cols & CLOSEST:
            out["closest_gene_fallback_only"] += 1
        else:
            out["enhancer_only"] += 1
    return dict(out)


def intergenic_share(path, col="ANNOVAR_refseq_Gene_ID", closest="ANNOVAR_refseq_Closest_gene"):
    rows = list(csv.DictReader(path.open(encoding="utf-8"), delimiter="\t"))
    closest = closest if closest in rows[0] else f"{closest}(intergenic_only)"
    n = sum(1 for r in rows if r[closest] not in ("", "."))
    return {"rows": len(rows), "with_closest_gene_cell": n, "pct": round(100 * n / len(rows), 1)}


def main():
    out = {}
    for label in ("lipids", "breast"):
        body = json.loads((E4 / f"{label}_response.json").read_text(encoding="utf-8"))
        out[label] = {"variant_support": support_classes(body["rsId_gene_sources"]),
                      "annovar_refseq_intergenic": intergenic_share(E4 / f"{label}_annoq.tsv")}
    out["crc_s3"] = {"annovar_refseq_intergenic": intergenic_share(OUT / "step1" / "observed_annoq.tsv")}

    table6 = {r["rsID"]: r for r in csv.DictReader((E4 / "breast_lead_variants_table6.csv").open(encoding="utf-8"))}
    body = json.loads((E4 / "breast_response.json").read_text(encoding="utf-8"))
    nr = [v["input"] for v in body["input_report"]["variants"] if v["status"] == "no_record"]
    kind = {rs: ("SNV" if len(table6[rs]["alleles_major_minor"]) == 3 and "I/D" not in table6[rs]["alleles_major_minor"]
                 else "indel") for rs in nr}
    sub = [r for r in table6.values() if r["submitted"] == "True"]
    out["breast"]["no_record"] = {"n": len(nr), "by_type": dict(Counter(kind.values())),
                                  "variants": [(rs, table6[rs]["alleles_major_minor"], kind[rs]) for rs in nr],
                                  "indels_submitted": sum(len(r["alleles_major_minor"]) != 3
                                                          or "I/D" in r["alleles_major_minor"] for r in sub)}

    body = json.loads((E4 / "lipids_response.json").read_text(encoding="utf-8"))
    ids = {g["identifier"]: g for g in body["input_report"]["gene_identifiers"] or []}
    where = {}
    for r in body["overrepresentation_results"]:
        for i in r["mapped_ids"]:
            where.setdefault(i, []).append(r["process"])
    lip = {}
    for g in LIPID_GENES:
        hits = [i for i in ids if i == g]
        lip[g] = {"submitted_as_symbol": bool(hits), "mapped_by_panther": ids[g]["mapped_by_panther"] if hits else None,
                  "panther_pathways": where.get(g, [])}
    out["lipids"]["canonical_genes_by_symbol"] = lip
    (E4 / "e4_report.json").write_text(json.dumps(out, indent=1), encoding="utf-8")
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
