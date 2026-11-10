"""E4 inputs: lead SNPs for the two new example lists, from the NHGRI-EBI GWAS Catalog REST API v2 (no AnnoQ,
no PANTHER). Every request URL, time and the catalog release metadata are saved with the raw responses.

  a. Lipids positive control: Willer et al. 2013 Nat Genet (PMID 24097068, GLGC), LDL cholesterol GCST002222 and
     total cholesterol GCST002221 (European discovery + European replication). GCST002220 (LDL, African-ancestry
     replication arm) is not used.
  b. Breast cancer: Michailidou et al. 2017 Nature (PMID 29059683), GCST004988 (overall breast cancer).
Writes outputs/e4/raw/*.json and outputs/e4/{lipids,breast}_catalog_rsids.csv.
"""
import csv
import datetime
import json

import httpx

from common import OUT, log

API = "https://www.ebi.ac.uk/gwas/rest/api/v2"
E4 = OUT / "e4"
LISTS = {
    "lipids": {"pubmed_id": "24097068", "studies": {"GCST002222": "LDL cholesterol", "GCST002221": "Cholesterol, total"}},
    "breast": {"pubmed_id": "29059683", "studies": {"GCST004988": "Breast cancer"}},
}


def get(client, url, params, requests_log):
    started = datetime.datetime.now().astimezone().isoformat(timespec="seconds")
    resp = client.get(url, params=params)
    requests_log.append({"time": started, "url": str(resp.url), "status": resp.status_code})
    resp.raise_for_status()
    return resp.json()


def associations(client, accession, requests_log):
    out, page = [], 0
    while True:
        d = get(client, f"{API}/associations", {"accession_id": accession, "size": 200, "page": page}, requests_log)
        out += d.get("_embedded", {}).get("associations", [])
        if page + 1 >= d["page"]["totalPages"]:
            return out, d["page"]["totalElements"]
        page += 1


def main():
    (E4 / "raw").mkdir(parents=True, exist_ok=True)
    requests_log = []
    with httpx.Client(timeout=60.0) as client:
        meta = get(client, f"{API}/metadata", None, requests_log)
        (E4 / "raw" / "gwas_catalog_metadata.json").write_text(json.dumps(meta, indent=1), encoding="utf-8")
        summary = {"catalog_metadata": meta}
        for name, spec in LISTS.items():
            studies = get(client, f"{API}/studies", {"pubmed_id": spec["pubmed_id"], "size": 100}, requests_log)
            (E4 / "raw" / f"{name}_studies.json").write_text(json.dumps(studies, indent=1), encoding="utf-8")
            per_rsid, notes = {}, []
            for acc, trait in spec["studies"].items():
                assoc, total = associations(client, acc, requests_log)
                assert len(assoc) == total, (acc, len(assoc), total)
                (E4 / "raw" / f"{name}_{acc}_associations.json").write_text(json.dumps(assoc, indent=1), encoding="utf-8")
                for a in assoc:
                    rs = [s["rs_id"] for s in a["snp_allele"]]
                    if a["multi_snp_haplotype"] or a["snp_interaction"] or len(rs) != 1 or not rs[0].startswith("rs"):
                        notes.append(f"{acc} association {a['association_id']} skipped (not a single rsID): {rs}")
                        continue
                    loc = a["locations"][0].split(":") if a["locations"] else ["", ""]
                    rec = per_rsid.setdefault(rs[0], {"rsID": rs[0], "chr_catalog": loc[0], "pos_GRCh38": loc[1],
                                                      "studies": [], "p_values": [], "catalog_mapped_genes": set(),
                                                      "association_ids": []})
                    rec["studies"].append(f"{acc} ({trait})")
                    rec["p_values"].append(f"{a['p_value']:.3g}")
                    rec["catalog_mapped_genes"].update(a["mapped_genes"] or [])
                    rec["association_ids"].append(str(a["association_id"]))
                summary[f"{name}:{acc}"] = {"trait": trait, "associations": total}
            path = E4 / f"{name}_catalog_rsids.csv"
            with path.open("w", encoding="utf-8", newline="") as fh:
                w = csv.writer(fh)
                w.writerow(["rsID", "chr_catalog", "pos_GRCh38", "source", "p_value", "catalog_mapped_genes",
                            "association_ids"])
                for rec in per_rsid.values():
                    w.writerow([rec["rsID"], rec["chr_catalog"], rec["pos_GRCh38"], "; ".join(rec["studies"]),
                                "; ".join(rec["p_values"]), "; ".join(sorted(rec["catalog_mapped_genes"])),
                                "; ".join(rec["association_ids"])])
            summary[name] = {"unique_rsids": len(per_rsid), "skipped": notes,
                             "in_more_than_one_study": sum(len(r["studies"]) > 1 for r in per_rsid.values())}
    summary["requests"] = requests_log
    (E4 / "e4_inputs_summary.json").write_text(json.dumps(summary, indent=1), encoding="utf-8")
    lines = [f"GWAS Catalog REST API v{meta['version']}, data release {meta['data_release_date']}, "
             f"dbSNP {meta['dbsnp_build']}, gene build {meta['gene_build']}, Ensembl {meta['ensembl_version']}, "
             f"EFO {meta['efo_version']}, API release {meta['api_release_date']}, commit {meta['commit_hash']}"]
    for name, spec in LISTS.items():
        studies = ", ".join(f"{acc} {t} ({summary[f'{name}:{acc}']['associations']} associations)"
                            for acc, t in spec["studies"].items())
        lines.append(f"{name}: PMID {spec['pubmed_id']}; {studies}; {summary[name]['unique_rsids']} unique rsIDs "
                     f"({summary[name]['in_more_than_one_study']} in more than one study); skipped {len(summary[name]['skipped'])}")
    lines += [f"GET {r['url']} {r['time']} HTTP {r['status']}" for r in requests_log]
    log("E4 inputs: GWAS Catalog lead SNPs (lipids, breast cancer)", lines)
    print(json.dumps({k: v for k, v in summary.items() if k != "requests"}, indent=1)[:4000])


if __name__ == "__main__":
    main()
