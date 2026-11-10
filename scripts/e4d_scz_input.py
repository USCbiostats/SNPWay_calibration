"""E4d input: schizophrenia index SNPs, Trubetskoy et al. 2022 Nature 604:502 (PGC3; doi:10.1038/s41586-022-04434-5,
PMID 35396580). Source: Supplementary Table 3 ("287 distinct genomic regions containing at least one genome-wide
significant SNP from combined discovery-replication meta-analysis"; column top-index = "index SNP with highest
significance"), file "Supplementary Table 3.xls" in 41586_2022_4434_MOESM11_ESM.zip from the Nature article page.
GWAS Catalog GCST90128471 (1,117 associations) is used only as a cross-check: it is not a per-locus list.
One index variant has no rsID (8:4180090_T_A); it is listed but not submitted (rsID route). No AnnoQ, no PANTHER.
Writes outputs/e4/scz/scz_index_snps_st3.csv (all 287), outputs/e4/scz/scz_input_rsids.txt (286),
outputs/e4/scz/raw/scz_GCST90128471_associations.json.
"""
import csv
import datetime
import hashlib
import json
import re

import httpx
import xlrd

from common import OUT, log

SCZ = OUT / "e4" / "scz"
ZIP_URL = ("https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-022-04434-5/MediaObjects/"
           "41586_2022_4434_MOESM11_ESM.zip")
XLS = SCZ / "raw" / "moesm11" / "2020-08-14908C-s11" / "Supplementary Table 3.xls"
SOURCE = "Trubetskoy et al. 2022 Nature (PGC3), Supplementary Table 3 (top-index SNP per locus)"
API = "https://www.ebi.ac.uk/gwas/rest/api/v2"


def catalog(requests_log):
    out, page = [], 0
    with httpx.Client(timeout=60.0) as client:
        while True:
            started = datetime.datetime.now().astimezone().isoformat(timespec="seconds")
            resp = client.get(f"{API}/associations", params={"accession_id": "GCST90128471", "size": 200, "page": page})
            requests_log.append(f"GET {resp.url} {started} HTTP {resp.status_code}")
            resp.raise_for_status()
            d = resp.json()
            out += d.get("_embedded", {}).get("associations", [])
            if page + 1 >= d["page"]["totalPages"]:
                return out, d["page"]["totalElements"]
            page += 1


def main():
    sh = xlrd.open_workbook(XLS).sheets()[0]
    hdr = sh.row_values(0)
    rows = [dict(zip(hdr, sh.row_values(i))) for i in range(1, sh.nrows)]
    assert len(rows) == 287, len(rows)
    requests_log = []
    assoc, total = catalog(requests_log)
    assert len(assoc) == total
    (SCZ / "raw" / "scz_GCST90128471_associations.json").write_text(json.dumps(assoc, indent=1), encoding="utf-8")
    cat_ids = {s["rs_id"] for a in assoc for s in a["snp_allele"]}
    out = []
    for r in rows:
        var = str(r["top-index"])
        has_rs = var.startswith("rs")
        out.append({"locus_rank": len(out) + 1, "variant": var, "rsID": var if has_rs else "",
                    "chr": "X" if int(r["Chromosome"]) == 23 else str(int(r["Chromosome"])),
                    "pos_GRCh37": str(int(r["top-pos"])), "alleles_A1_A2": r["top-alleles"],
                    "variant_type": "SNV" if re.fullmatch(r"[ACGT]/[ACGT]", r["top-alleles"]) else "indel/other",
                    "top_P": r["top-P"], "indices_in_region": r["indices"], "in_gwas_catalog_GCST90128471": var in cat_ids,
                    "submitted": has_rs, "source_table": SOURCE})
    with (SCZ / "scz_index_snps_st3.csv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0]))
        w.writeheader()
        w.writerows(out)
    rsids = [o["rsID"] for o in out if o["submitted"]]
    (SCZ / "scz_input_rsids.txt").write_text("\n".join(rsids) + "\n", encoding="utf-8")
    zsha = hashlib.sha256((SCZ / "raw" / "MOESM11_ESM.zip").read_bytes()).hexdigest()
    xsha = hashlib.sha256(XLS.read_bytes()).hexdigest()
    types = {t: sum(o["variant_type"] == t for o in out) for t in {o["variant_type"] for o in out}}
    lines = [f"Source zip {ZIP_URL} (fetched 2026-11-01 21:57:54 PST, HTTP 200, 29,096,887 bytes, sha256 {zsha}); "
             f"'Supplementary Table 3.xls' sha256 {xsha}",
             "Nature article page (https://www.nature.com/articles/s41586-022-04434-5, fetched 2026-11-01 21:57:35 PST): "
             "'This zip folder contains excel workbooks for all Supplementary Tables (1-29)'",
             "ST3 readme: '287 distinct genomic regions containing at least one genome-wide significant SNP from combined "
             "discovery-replication meta-analysis'; top-index = 'index SNP with highest significance'. Build not stated in "
             "the readme (PGC Ricopili output is hg19; checked against AnnoQ GRCh37 positions in e4d_scz_run.py)",
             f"Accounting: 287 index variants; types {types}; chrX {sum(o['chr'] == 'X' for o in out)}; with rsID "
             f"{len(rsids)} (submitted); without rsID 1 (8:4180090_T_A, not submitted)",
             f"GWAS Catalog GCST90128471: {total} associations (not a per-locus list); {sum(o['in_gwas_catalog_GCST90128471'] for o in out)}"
             "/287 index variants present",
             "Not used: Supplementary Table 1 (584 LD-independent index SNPs with p < 1e-6, discovery), Table 2 (1,187 "
             "clumps, replication), Table 4 (337 genome-wide significant SNPs, sex-stratified)",
             "xlrd 2.0.2 installed into .venv to read the .xls tables"] + requests_log
    log("E4d input: schizophrenia index SNPs (Trubetskoy 2022 Supplementary Table 3)", lines)
    print("\n".join(lines))


if __name__ == "__main__":
    main()
