"""E3 (Section 3.5): g:Profiler on the 204 S3 rsIDs, and PANTHER GO BP on our union list.

  python e3_gprofiler.py gprofiler   g:SNPense (1 POST) then g:GOSt with default settings (1 POST) on the
                                     SNPense Ensembl gene IDs; single attempt each, raw responses saved
  python e3_gprofiler.py panther     PANTHER overrep, GO biological process complete (GO:0008150), on the
                                     observed union list (outputs/step1/observed_arm_gene_lists.json); one call,
                                     single attempt, no widening
  python e3_gprofiler.py report      no network: genes vs our PANTHER-mapped union genes, significant GO BP
                                     terms from both tools, overlap with the four Table 1 pathway themes
Writes outputs/e3/.
"""
import csv
import datetime
import json
import re
import sys
import time

import httpx

import panther_client as pc
from common import INPUT_CSV, OUT, ROOT, log

E3 = OUT / "e3"
GP = "https://biit.cs.ut.ee/gprofiler/api"
GO_BP = "GO:0008150"
# Keyword themes for the four Table 1 pathways (case-insensitive, matched against term names).
THEMES = {
    "TGF-beta signaling": r"transforming growth factor|\bTGF|\bBMP|bone morphogenetic|\bSMAD|activin|\bnodal\b",
    "GnRH receptor": r"gonadotropin|\bGnRH",
    "Alzheimer disease-presenilin": r"notch|presenilin|gamma-secretase|amyloid",
    "Cadherin signaling": r"cadherin|cell-cell adhesion|adherens junction|catenin|\bWnt",
}


def stamp():
    return datetime.datetime.now().astimezone().isoformat(timespec="seconds")


def post_once(url, body, name):
    started, t0 = stamp(), time.time()
    with httpx.Client(timeout=300.0) as client:
        resp = client.post(url, json=body, headers={"User-Agent": "SNPWay-calibration (CSBJ revision)"})
    rec = {"time": started, "url": url, "status": resp.status_code, "seconds": round(time.time() - t0, 2),
           "request_body": body}
    (E3 / "raw" / f"{name}_request.json").write_text(json.dumps(rec, indent=1), encoding="utf-8")
    resp.raise_for_status()
    data = resp.json()
    (E3 / "raw" / f"{name}_response.json").write_text(json.dumps(data, indent=1), encoding="utf-8")
    return data, rec


def gprofiler():
    (E3 / "raw").mkdir(parents=True, exist_ok=True)
    rsids = [r["rsID"] for r in csv.DictReader(INPUT_CSV.open(encoding="utf-8-sig"))]
    snp, rec1 = post_once(f"{GP}/snpense/snpense/", {"organism": "hsapiens", "query": rsids}, "snpense")
    ensgs = sorted({g for r in snp["result"] for g in (r.get("ensgs") or [])})
    # Default settings: only organism and query are sent; every other parameter takes the server default.
    gost, rec2 = post_once(f"{GP}/gost/profile/", {"organism": "hsapiens", "query": ensgs}, "gost")
    meta = gost.get("meta", {})
    lines = [f"POST {r['url']} {r['time']} HTTP {r['status']} {r['seconds']} s" for r in (rec1, rec2)]
    lines += [f"g:SNPense: {len(rsids)} rsIDs sent; {len(snp['result'])} result rows; {len(ensgs)} distinct Ensembl genes",
              f"g:GOSt: default settings (organism hsapiens, query = SNPense ENSG IDs; server defaults: all sources, "
              f"domain_scope 'annotated', significance_threshold_method 'g_SCS', user_threshold 0.05, no_iea false); "
              f"{len(gost['result'])} significant terms",
              f"g:GOSt meta version: {meta.get('version')}; timestamp {meta.get('timestamp')}; "
              f"query_metadata {json.dumps(meta.get('query_metadata', {}))[:400]}"]
    log("E3 g:Profiler (g:SNPense + g:GOSt) on the 204 S3 rsIDs", lines)
    print("\n".join(lines))


def panther():
    pc.MAX_ATTEMPTS = 1  # single call: no retry, no widening
    pc._widen = lambda reason: None
    genes = json.loads((OUT / "step1" / "observed_arm_gene_lists.json").read_text(encoding="utf-8"))["gene_lists"]["union"]
    before = pc.true_call_count()
    started = stamp()
    data, cached = pc.overrep(genes, "e3:union:GO_BP_complete", dataset=GO_BP)
    (E3 / "panther_go_bp_union_response.json").write_text(json.dumps(data, indent=1), encoding="utf-8")
    res = data["results"]["result"]
    res = res if isinstance(res, list) else [res]
    sig = [t for t in res if t["fdr"] < 0.05 and t.get("plus_minus") == "+" and "term" in t and t["term"].get("id")]
    lines = [f"POST {pc.PANTHER_OVERREP_URL} {started}; annotDataSet {GO_BP} (GO biological process complete), "
             f"FISHER, FDR; union list {len(genes)} IDs; from cache: {cached}",
             f"PANTHER tool release {data['results'].get('tool_release_date')}, annotation version "
             f"{data['results'].get('annotDataSet')} / {json.dumps(data['results'].get('search', {}))[:200]}",
             f"{len(sig)} GO BP terms over-represented at FDR < 0.05",
             f"PANTHER call count {before} -> {pc.true_call_count()}"]
    log("E3 PANTHER GO BP (complete) on the union list", lines)
    print("\n".join(lines))


def theme_hits(names):
    return {t: sorted(n for n in names if re.search(rx, n, re.I)) for t, rx in THEMES.items()}


def report():
    snp = json.loads((E3 / "raw" / "snpense_response.json").read_text(encoding="utf-8"))
    gost = json.loads((E3 / "raw" / "gost_response.json").read_text(encoding="utf-8"))
    pan = json.loads((E3 / "panther_go_bp_union_response.json").read_text(encoding="utf-8"))
    ref = {r["ensembl_gene_id"]: r["hgnc_id"] for r in csv.DictReader((ROOT / "reference" / "coding_reference.csv").open(encoding="utf-8"))
           if r["ensembl_gene_id"]}
    ours = {r["panther_gene"] for r in csv.DictReader((OUT / "step1" / "observed_source_membership_panther.csv")
                                                     .open(encoding="utf-8"))}
    rs_with_gene = [r for r in snp["result"] if r.get("ensgs")]
    ensgs = sorted({g for r in snp["result"] for g in (r.get("ensgs") or [])})
    gp_hgnc = {ref[g] for g in ensgs if g in ref}
    gp_bp = [t for t in gost["result"] if t["source"] == "GO:BP" and t["significant"]]
    res = pan["results"]["result"]
    res = res if isinstance(res, list) else [res]
    pan_bp = [t for t in res if t["fdr"] < 0.05 and t.get("plus_minus") == "+" and t.get("term", {}).get("id")]
    gp_ids, pan_ids = {t["native"] for t in gp_bp}, {t["term"]["id"] for t in pan_bp}
    out = {
        "snpense": {"rsids_sent": 204, "result_rows": len(snp["result"]), "rsids_with_gene": len({r["rs_id"] for r in rs_with_gene}),
                    "distinct_ensembl_genes": len(ensgs), "ensembl_genes_with_hgnc_coding_id": len(gp_hgnc),
                    "ensembl_genes_without_hgnc_coding_id": sorted(g for g in ensgs if g not in ref)},
        "vs_our_union": {"ours": len(ours), "gprofiler_hgnc": len(gp_hgnc), "shared": len(gp_hgnc & ours),
                       "gprofiler_only": sorted(gp_hgnc - ours), "ours_only_n": len(ours - gp_hgnc)},
        "gost_sources_significant": {s: sum(t["source"] == s for t in gost["result"]) for s in
                                     sorted({t["source"] for t in gost["result"]})},
        "gost_go_bp_significant": [{"id": t["native"], "name": t["name"], "p_value": t["p_value"],
                                    "intersection_size": t["intersection_size"], "term_size": t["term_size"]}
                                   for t in sorted(gp_bp, key=lambda t: t["p_value"])],
        "panther_go_bp_significant": [{"id": t["term"]["id"], "name": t["term"]["label"], "fdr": t["fdr"],
                                       "number_in_list": t["number_in_list"], "fold_enrichment": t.get("fold_enrichment")}
                                      for t in sorted(pan_bp, key=lambda t: t["fdr"])],
        "go_bp_shared_ids": sorted(gp_ids & pan_ids),
        "themes_gprofiler_go_bp": theme_hits([t["name"] for t in gp_bp]),
        "themes_gprofiler_all_sources": theme_hits([f"{t['source']}: {t['name']}" for t in gost["result"]]),
        "themes_panther_go_bp": theme_hits([t["term"]["label"] for t in pan_bp]),
        "theme_regex": THEMES,
    }
    (E3 / "e3_report.json").write_text(json.dumps(out, indent=1), encoding="utf-8")
    for name, rows in (("gprofiler_gost_go_bp_significant.csv", out["gost_go_bp_significant"]),
                       ("panther_go_bp_union_significant.csv", out["panther_go_bp_significant"])):
        with (E3 / name).open("w", encoding="utf-8", newline="") as fh:
            if rows:
                w = csv.DictWriter(fh, fieldnames=list(rows[0]))
                w.writeheader()
                w.writerows(rows)
    with (E3 / "gprofiler_gost_all_significant.csv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["source", "id", "name", "p_value", "intersection_size", "term_size", "query_size",
                    "effective_domain_size"])
        for t in sorted(gost["result"], key=lambda t: (t["source"], t["p_value"])):
            w.writerow([t["source"], t["native"], t["name"], t["p_value"], t["intersection_size"], t["term_size"],
                        t["query_size"], t["effective_domain_size"]])
    print(json.dumps(out, indent=1)[:6000])


if __name__ == "__main__":
    {"gprofiler": gprofiler, "panther": panther, "report": report}[sys.argv[1]]()
