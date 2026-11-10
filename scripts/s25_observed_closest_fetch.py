"""Observed AnnoQ download with the two ANNOVAR closest-gene fields (no PANTHER call).

  python s25_observed_closest_fetch.py   live AnnoQ field list + one rsID download (the 204 S3 rsIDs; SNPWay fields
                                         plus ANNOVAR_ensembl_Closest_gene and ANNOVAR_refseq_Closest_gene)

Writes outputs/observed_closest/observed_annoq_closest.tsv. Copied unchanged to outputs/step1/observed_annoq.tsv, it is
the observed AnnoQ input of the analysis (see README, "Order of execution"); common.read_annoq_tsv maps the download's
"(intergenic_only)" headers to the field names.
"""
import asyncio
import csv
import datetime
import json

import httpx

from common import INPUT_CSV, OUT, annoq, log

P0 = OUT / "observed_closest"
CLOSEST = {"ANNOVAR_ensembl_Gene_ID": "ANNOVAR_ensembl_Closest_gene",
           "ANNOVAR_refseq_Gene_ID": "ANNOVAR_refseq_Closest_gene"}


def rsids():
    return [r["rsID"].strip() for r in csv.DictReader(INPUT_CSV.read_text(encoding="utf-8-sig").splitlines())]


def fetch():
    P0.mkdir(parents=True, exist_ok=True)
    day = datetime.date.today().strftime("%Y%m%d")
    started = datetime.datetime.now().astimezone().isoformat(timespec="seconds")
    meta = httpx.get("https://api-v2.annoq.org/annotations", timeout=60).json()
    (P0 / f"annoq_annotations_metadata_{day}.json").write_text(json.dumps(meta), encoding="utf-8")
    fields = {r.get("api_field"): r for r in meta["results"] if r.get("api_field")}
    for f in CLOSEST.values():
        assert f in fields, f"{f} not in the live field list"

    base = annoq._get_query_fields()
    params = {"fields": base + list(CLOSEST.values()), "rsIDs": rsids()}
    gql = "\n    query {\n        download: download_SNPs_by_RsIDs(" + ",".join(
        f"{k}: {json.dumps(v)}" for k, v in params.items()) + ")\n    }\n    "
    (P0 / "observed_rsid_query_closest.graphql").write_text(gql, encoding="utf-8")
    url = asyncio.run(annoq.get_download_url(gql))
    df = asyncio.run(annoq.download_data(url))
    df.replace(".", "", inplace=True)
    df.to_csv(P0 / "observed_annoq_closest.tsv", sep="\t", index=False)
    log("Observed AnnoQ download with the closest-gene fields", [
        f"query started {started}; GET https://api-v2.annoq.org/annotations (snapshot outputs/observed_closest/annoq_annotations_metadata_{day}.json)",
        "POST https://api-v2.annoq.org/graphql download_SNPs_by_RsIDs, SNPWay fields + "
        + ", ".join(CLOSEST.values()) + " (query text outputs/observed_closest/observed_rsid_query_closest.graphql); "
        f"TSV via https://api-v2.annoq.org/download{url.split('/download', 1)[1]}",
        f"{len(params['rsIDs'])} rsIDs sent, {len(df)} rows returned; columns: {', '.join(df.columns)}",
        "no PANTHER call"])
    for f in CLOSEST.values():
        r = fields[f]
        print(f, "| name:", r["name"], "| type:", r.get("field_type"), "| detail:", r.get("detail"))
    print(len(df), "rows;", list(df.columns))


if __name__ == "__main__":
    fetch()
