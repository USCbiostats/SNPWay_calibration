"""E4b input: lead variants of the 65 new breast cancer loci, Michailidou et al. 2017 Nature 551:92
(doi:10.1038/nature24284, PMID 29059683), Supplementary Table 6 ("sixty-five newly identified susceptibility loci
for overall breast cancer"; footnote 1 "The most significant variant at each locus is shown"; footnote 3 "Build 37
position"), file 41586_2017_BFnature24284_MOESM4_ESM.xlsx from the Nature article page. No AnnoQ, no PANTHER.

The GWAS Catalog entry for this paper (GCST004988, 803 associations, 428 at P >= 5e-8) is not a lead-SNP list, so
it is used only as a cross-check. One lead variant has no rsID in the table (4:84370124, TA/TAA, HELQ); it is
listed but not submitted, since the run uses the rsID route.
Writes outputs/e4/breast_lead_variants_table6.csv (all 65) and outputs/e4/breast_input_rsids.txt (64 rsIDs).
"""
import csv
import hashlib
import json
import warnings

import openpyxl

from common import OUT, log

E4 = OUT / "e4"
XLSX = E4 / "raw" / "nature24284_esm" / "MOESM4_ESM.xlsx"
URL = ("https://static-content.springer.com/esm/art%3A10.1038%2Fnature24284/MediaObjects/"
       "41586_2017_BFnature24284_MOESM4_ESM.xlsx")
SOURCE = "Michailidou et al. 2017 Nature, Supplementary Table 6 (lead variant per new locus)"


def main():
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        rows = list(openpyxl.load_workbook(XLSX, read_only=True, data_only=True).worksheets[0].iter_rows(values_only=True))
    data = [r for r in rows[3:] if r[2] is not None]
    assert len(data) == 65, len(data)
    catalog = json.loads((E4 / "raw" / "breast_GCST004988_associations.json").read_text(encoding="utf-8"))
    cat_ids = {s["rs_id"] for a in catalog for s in a["snp_allele"]}
    out = []
    for r in data:
        var = str(r[1])
        has_rs = var.startswith("rs")
        out.append({"locus": r[0], "variant": var, "rsID": var if has_rs else "", "chr": r[2], "pos_GRCh37": r[3],
                    "alleles_major_minor": r[4], "combined_p": r[12], "genes_within_2kb": r[13],
                    "in_gwas_catalog_GCST004988": var in cat_ids or f"chr{var}" in cat_ids,
                    "submitted": has_rs, "source_table": SOURCE})
    path = E4 / "breast_lead_variants_table6.csv"
    with path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0]))
        w.writeheader()
        w.writerows(out)
    rsids = [o["rsID"] for o in out if o["submitted"]]
    (E4 / "breast_input_rsids.txt").write_text("\n".join(rsids) + "\n", encoding="utf-8")
    sha = hashlib.sha256(XLSX.read_bytes()).hexdigest()
    lines = [f"Source: {URL} (fetched 2026-11-01 21:17:51 PST, HTTP 200, 18,390 bytes, sha256 {sha})",
             "Article page https://www.nature.com/articles/nature24284 lists it as 'Supplementary Table 6: sixty-five "
             "newly identified susceptibility loci for overall breast cancer'; footnotes: 'The most significant "
             "variant at each locus is shown', 'Build 37 position'",
             f"65 lead variants at {len({o['locus'] for o in out})} cytobands; {len(rsids)} with rsID submitted; not submitted "
             "(no rsID in the table): 4:84370124 TA/TAA (HELQ)",
             f"Cross-check: {sum(o['in_gwas_catalog_GCST004988'] for o in out)}/65 also in GWAS Catalog GCST004988",
             "GWAS Catalog GCST004988 (803 associations, 375 at P < 5e-8) not used as the input list: it includes "
             "sub-threshold and previously reported SNPs, so it is not a lead-SNP list",
             "Supplementary Table 2 (106 previously reported SNPs, from earlier papers) not used: not this paper's lead SNPs"]
    log("E4b input: breast cancer lead variants (Michailidou 2017 Supplementary Table 6)", lines)
    print("\n".join(lines))


if __name__ == "__main__":
    main()
