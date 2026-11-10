"""E4 runs (Section 3.4): the two new example lists through the SNPWay backend (SNPWay_Workflow commit
1bfdada, backend/: fixed extractor, ANNOVAR closest genes), POST
/workflow/overrepresentation, rsIdList input, default union (no geneMappingFields), PANTHER pathways / FISHER / FDR.

Calls: one AnnoQ download and one PANTHER overrep call per list, sequential, lipids first; a failed call stops the
run before the next list. geneinfo is stubbed (no call); Google Analytics disabled. Each PANTHER call is appended to
the project call log. Run in an environment with the backend's requirements installed (see README).
Gene-level summaries resolve identifiers to HGNC IDs offline (coding_reference.csv; PANTHER long IDs carry HGNC=):
an HGNC gene counts as PANTHER-mapped when any of its submitted identifiers is mapped by PANTHER.
Writes outputs/e4/<list>_* and outputs/e4/e4_run_summary.json; supplementary inputs outputs/e4/supp_input_snps_<list>.csv.
"""
import asyncio
import csv
import datetime
import json
import os
import re
import sys
import tempfile
from collections import Counter
from pathlib import Path

from common import OUT, ROOT, log
from panther_client import CALL_LOG, true_call_count

# SNPWay backend checkout (https://github.com/USCbiostats/SNPWay_Workflow, backend/); see README.
BACKEND = Path(os.environ.get("SNPWAY_BACKEND", ROOT / "external" / "SNPWay_Workflow" / "backend"))
E4 = OUT / "e4"
SETTINGS = {"annotDataSet": "ANNOT_TYPE_ID_PANTHER_PATHWAY", "correction": "FDR", "enrichmentTestType": "FISHER"}
ENHANCER = "enhancer_linked_genes"

os.environ["ANNOTATION_API_V2"] = "https://api-v2.annoq.org/graphql"  # backend/.env.example
os.environ["ANNOTATION_DOWNLOAD_V2"] = "https://api-v2.annoq.org/download"
os.environ["GA_MEASUREMENT_ID"] = "unused"
os.environ["GA_API_SECRET"] = "unused"
for name in [m for m in sys.modules if m == "src" or m.startswith("src.")]:
    del sys.modules[name]  # scripts/ imports the verbatim port as "src"; use the SNPWay backend's
sys.path.insert(0, str(BACKEND))
cwd = os.getcwd()
static_root = Path(tempfile.mkdtemp())
(static_root / "dist").mkdir()
os.chdir(static_root)  # main.py mounts ./dist at import time
import main  # noqa: E402
os.chdir(cwd)
from fastapi.testclient import TestClient  # noqa: E402

annoq_dfs, panther_raw = {}, {}
real_get_annoq_df = main.get_annoq_df
real_get_overrepresentation = main.get_overrepresentation
current = {"label": None}


async def recording_get_annoq_df(input_type, query, on_progress=None):
    started = datetime.datetime.now().astimezone().isoformat(timespec="seconds")
    df = await real_get_annoq_df(input_type, query, on_progress)
    annoq_dfs[current["label"]] = (df, started)
    return df


async def logged_get_overrepresentation(**kwargs):
    started = datetime.datetime.now().astimezone().isoformat(timespec="seconds")
    status = None
    try:
        data = await real_get_overrepresentation(**kwargs)
        status = 200
        panther_raw[current["label"]] = (data, started)
        return data
    finally:
        with CALL_LOG.open("a", encoding="utf-8") as fh:
            fh.write(json.dumps({"time": started, "label": f"e4/{current['label']}", "key": None, "attempt": 1,
                                 "status": status, "n_genes": len(kwargs["gene_list"]),
                                 "endpoint": "overrep via SNPWay backend (1bfdada)"}) + "\n")


async def no_gene_details(genes, on_progress=None):
    return {}, {}


async def no_analytics(*args, **kwargs):
    return None


main.get_annoq_df = recording_get_annoq_df
main.get_overrepresentation = logged_get_overrepresentation
main.get_panther_info = no_gene_details
main.send_event = no_analytics


def load_lists():
    lipids = list(csv.DictReader((E4 / "lipids_catalog_rsids.csv").open(encoding="utf-8")))
    breast = list(csv.DictReader((E4 / "breast_lead_variants_table6.csv").open(encoding="utf-8")))
    return {"lipids": [r["rsID"] for r in lipids], "breast": [r["rsID"] for r in breast if r["submitted"] == "True"]}


def hgnc_resolver():
    by_ensg, by_symbol = {}, {}
    for r in csv.DictReader((ROOT / "reference" / "coding_reference.csv").open(encoding="utf-8")):
        if r["ensembl_gene_id"]:
            by_ensg[r["ensembl_gene_id"]] = r["hgnc_id"]
        by_symbol[r["symbol"]] = r["hgnc_id"]

    def resolve(ident):
        m = re.search(r"HGNC=(\d+)", ident)
        if m:
            return f"HGNC:{m.group(1)}"
        return by_ensg.get(ident.split(".")[0]) or by_symbol.get(ident) or f"unresolved:{ident}"
    return resolve


def analyse(label, body, rsids):
    rep = body["input_report"]
    sources = body["rsId_gene_sources"]  # variant -> identifier -> gene columns
    mapped = {g["identifier"]: g["mapped_by_panther"] for g in rep["gene_identifiers"] or []}
    resolve = hgnc_resolver()
    gene_sources, gene_mapped = {}, {}
    for var, genes in sources.items():
        for ident, cols in genes.items():
            h = resolve(ident)
            gene_sources.setdefault(h, set()).update(cols)
            gene_mapped[h] = gene_mapped.get(h, False) or mapped.get(ident) == "yes"
    pm = {h for h, ok in gene_mapped.items() if ok}
    enh_any = {h for h in pm if ENHANCER in gene_sources[h]}
    enh_only = {h for h in pm if gene_sources[h] == {ENHANCER}}
    var_only_enh = [v for v, genes in sources.items() if genes and all(set(c) == {ENHANCER} for c in genes.values())]
    var_only_enh_pm = [v for v, genes in sources.items()
                       if any(mapped.get(i) == "yes" for i in genes)
                       and all(set(c) == {ENHANCER} for i, c in genes.items() if mapped.get(i) == "yes")]
    var_with_pm = [v for v, genes in sources.items() if any(mapped.get(i) == "yes" for i in genes)]
    ident_pm = [i for i, ok in mapped.items() if ok == "yes"]
    enh_ident_pm = {i for genes in sources.values() for i, c in genes.items() if ENHANCER in c and mapped.get(i) == "yes"}
    results = body["overrepresentation_results"]
    sig = sorted(({"pathway": r["process"], "fdr": r["fdr"], "n_genes": r["uploadCount"], "expected": r["expected"],
                   "fold_enrichment": r["foldEnrichment"], "mapped_ids": r["mapped_ids"]}
                  for r in results if r["fdr"] < 0.05 and r["overUnder"] == "+" and r["process"] != "UNCLASSIFIED"),
                 key=lambda r: r["fdr"])
    status = Counter(v["status"] for v in rep["variants"])
    return {
        "list_size": len(rsids), "input_report_summary": rep["summary"], "variant_status": dict(status),
        "annoq_coverage_pct": round(100 * rep["summary"]["n_annotated"] / rep["summary"]["n_input"], 1),
        "identifiers_sent": len(body["gene_list"]), "identifiers_mapped_by_panther": len(ident_pm),
        "hgnc_genes_any": len(gene_sources), "hgnc_genes_panther_mapped": len(pm),
        "unresolved_identifiers": sorted(h for h in gene_sources if h.startswith("unresolved:")),
        "variants_with_gene": sum(bool(g) for g in sources.values()),
        "variants_with_panther_mapped_gene": len(var_with_pm),
        "enhancer": {
            "panther_mapped_genes_with_enhancer_source": len(enh_any),
            "panther_mapped_genes_enhancer_only": len(enh_only),
            "share_of_panther_mapped_genes_any_pct": round(100 * len(enh_any) / len(pm), 1) if pm else None,
            "share_of_panther_mapped_genes_only_pct": round(100 * len(enh_only) / len(pm), 1) if pm else None,
            "panther_mapped_identifiers_from_enhancer": len(enh_ident_pm),
            "variants_mapped_only_through_enhancer_any_gene": len(var_only_enh),
            "variants_mapped_only_through_enhancer_panther_mapped": len(var_only_enh_pm),
            "variants_only_enhancer_list": sorted(var_only_enh),
        },
        "per_source_panther_mapped_genes": {c: sum(c in gene_sources[h] for h in pm) for c in
                                            sorted({c for s in gene_sources.values() for c in s})},
        "significant_pathways": sig,
        "run_versions": body.get("run_versions"),
    }


def write_reports(label, body):
    rep = body["input_report"]
    head = [f"# {k},{'' if v is None else v}" for k, v in rep["summary"].items()]
    lines = head + ["rsId,variant_key,status,n_genes"]
    lines += [f"\"{v['input']}\",\"{v['variant_key'] or ''}\",{v['status']},{v['n_genes']}" for v in rep["variants"]]
    (E4 / f"{label}_input_variant_report.csv").write_text("\n".join(lines) + "\n", encoding="utf-8")
    lines = head + ["identifier,mapped_by_panther,panther_listed_as,panther_match"]
    lines += [f"\"{g['identifier']}\",{g['mapped_by_panther']},\"{g['panther_listed_as'] or ''}\",{g['panther_match']}"
              for g in rep["gene_identifiers"] or []]
    (E4 / f"{label}_gene_identifier_report.csv").write_text("\n".join(lines) + "\n", encoding="utf-8")


def write_supp(label, df):
    rs_col = "rs_dbSNP151" if "rs_dbSNP151" in df.columns else next(c for c in df.columns if c.startswith("rs"))
    annoq = {}
    for _, r in df.iterrows():
        annoq.setdefault(r[rs_col], (str(r["chr"]), str(r["pos"])))
    rows = []
    if label == "lipids":
        for r in csv.DictReader((E4 / "lipids_catalog_rsids.csv").open(encoding="utf-8")):
            chr_, pos = annoq.get(r["rsID"], (r["chr_catalog"], ""))
            rows.append({"rsID": r["rsID"], "chr": chr_, "pos_GRCh37": pos, "pos_GRCh38_gwas_catalog": r["pos_GRCh38"],
                         "source_table": "Willer et al. 2013 Nat Genet (GLGC) via GWAS Catalog " + r["source"],
                         "note": "" if r["rsID"] in annoq else "no AnnoQ record; GRCh37 position not available"})
    else:
        for r in csv.DictReader((E4 / "breast_lead_variants_table6.csv").open(encoding="utf-8")):
            a = annoq.get(r["rsID"])
            note = "" if r["submitted"] == "True" else "no rsID in the source table; not submitted"
            if a and a[1] != r["pos_GRCh37"]:
                note = f"AnnoQ position {a[0]}:{a[1]} differs from the table"
            elif r["submitted"] == "True" and not a:
                note = "no AnnoQ record"
            rows.append({"rsID": r["rsID"] or r["variant"], "chr": r["chr"], "pos_GRCh37": r["pos_GRCh37"],
                         "source_table": r["source_table"], "note": note})
    path = E4 / f"supp_input_snps_{label}.csv"
    with path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    return Counter(r["note"] for r in rows)


def main_run():
    E4.mkdir(parents=True, exist_ok=True)
    client = TestClient(main.app)
    before = true_call_count()
    out = {"panther_calls_before": before, "settings": SETTINGS, "runs": {}}
    for label, rsids in load_lists().items():  # sequential: one PANTHER call at a time
        current["label"] = label
        started = datetime.datetime.now().astimezone().isoformat(timespec="seconds")
        resp = client.post("/workflow/overrepresentation",
                           json={"input_type": "rsIdList", "rsIdListQuery": {"rsIdList": rsids}, **SETTINGS})
        body = resp.json()
        (E4 / f"{label}_response.json").write_text(json.dumps(body, indent=1), encoding="utf-8")
        if label in annoq_dfs:
            annoq_dfs[label][0].to_csv(E4 / f"{label}_annoq.tsv", sep="\t", index=False)
        if label in panther_raw:
            (E4 / f"{label}_panther_raw.json").write_text(json.dumps(panther_raw[label][0], indent=1), encoding="utf-8")
        if resp.status_code != 200:
            out["runs"][label] = {"http_status": resp.status_code, "detail": body, "started": started}
            out["stopped"] = f"{label}: HTTP {resp.status_code}; later lists not run"
            break
        write_reports(label, body)
        res = analyse(label, body, rsids)
        res.update({"started": started, "annoq_download_started": annoq_dfs[label][1],
                    "panther_call_started": panther_raw.get(label, (None, None))[1], "http_status": 200,
                    "supp_csv_notes": dict(write_supp(label, annoq_dfs[label][0]))})
        out["runs"][label] = res
    out["panther_calls_after"] = true_call_count()
    (E4 / "e4_run_summary.json").write_text(json.dumps(out, indent=1), encoding="utf-8")
    lines = [f"SNPWay backend @ 1bfdada; POST /workflow/overrepresentation (TestClient), rsIdList, "
             f"default union, {SETTINGS}; geneinfo stubbed; PANTHER calls {before} -> {out['panther_calls_after']}"]
    for label, r in out["runs"].items():
        if r.get("http_status") != 200:
            lines.append(f"{label}: HTTP {r['http_status']} at {r['started']}: {str(r['detail'])[:300]}")
            continue
        s = r["input_report_summary"]
        lines.append(f"{label}: {r['list_size']} rsIDs; AnnoQ download {r['annoq_download_started']}: {s['n_annotated']} "
                     f"annotated, {s['n_no_record']} no record, {s['n_no_gene']} no gene; {r['identifiers_sent']} identifiers "
                     f"sent, {r['identifiers_mapped_by_panther']} mapped by PANTHER; PANTHER call {r['panther_call_started']}; "
                     f"{len(r['significant_pathways'])} pathways FDR < 0.05: "
                     + "; ".join(f"{p['pathway']} ({p['fdr']:.2g}, {p['n_genes']})" for p in r["significant_pathways"]))
        lines.append(f"{label}: run_versions {r['run_versions']}")
    if "stopped" in out:
        lines.append("STOPPED: " + out["stopped"])
    log("E4 runs: lipids and breast cancer through the SNPWay backend (default union)", lines)
    print(json.dumps({k: ({l: {kk: vv for kk, vv in r.items() if kk not in ("significant_pathways",)}
                           for l, r in v.items()} if k == "runs" else v) for k, v in out.items()}, indent=1)[:8000])
    for label, r in out["runs"].items():
        for p in r.get("significant_pathways", []):
            print(label, f"{p['pathway']} FDR {p['fdr']:.3g} n {p['n_genes']} FE {p['fold_enrichment']}")


if __name__ == "__main__":
    main_run()
