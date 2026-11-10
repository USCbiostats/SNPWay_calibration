"""E4d run: schizophrenia index SNPs (outputs/e4/scz/scz_input_rsids.txt) through the SNPWay backend exactly as e4_run.py
(SNPWay_Workflow commit 1bfdada, POST /workflow/overrepresentation, rsIdList, default union, PANTHER Pathways /
FISHER / FDR; one AnnoQ download, one PANTHER call), then PANTHER GO BP complete on the same gene_list (one call,
panther_client, single attempt, no widening). The GO BP call is made only if the first run returns HTTP 200.
Run in an environment with the backend's requirements installed (see README). Writes outputs/e4/scz/.
"""
import csv
import json
import re

import e4_run  # sets up the SNPWay backend app, the recording AnnoQ wrapper and the logged PANTHER wrapper
import panther_client as pc
from common import OUT, log
from e4_report import intergenic_share, support_classes

SCZ = OUT / "e4" / "scz"
GLUTAMATE = r"glutamate"


def supp(df):
    annoq = {}
    for _, r in df.iterrows():
        annoq.setdefault(r["rs_dbSNP151"], (str(r["chr"]), str(r["pos"])))
    rows, mism = [], []
    for r in csv.DictReader((SCZ / "scz_index_snps_st3.csv").open(encoding="utf-8")):
        a = annoq.get(r["rsID"])
        note = "" if r["submitted"] == "True" else "no rsID in the source table; not submitted"
        if a and (a[0], a[1]) != (r["chr"], r["pos_GRCh37"]):
            note = f"AnnoQ position {a[0]}:{a[1]} differs from the table"
            mism.append(r["rsID"])
        elif r["submitted"] == "True" and not a:
            note = "no AnnoQ record"
        rows.append({"rsID": r["rsID"] or r["variant"], "chr": r["chr"], "pos_GRCh37": r["pos_GRCh37"],
                     "source_table": r["source_table"], "note": note})
    with (SCZ / "supp_input_snps_scz.csv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    with (OUT / "e4" / "supp_input_snps_scz.csv").open("w", encoding="utf-8", newline="") as fh:  # beside the others
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    matched = sum(1 for r in rows if r["note"] == "")
    return {"notes": {n: sum(r["note"] == n for r in rows) for n in {r["note"] for r in rows}},
            "position_matches_annoq_grch37": matched, "position_mismatches": mism}


def glutamate_rows(results):
    return [{"pathway": r["process"], "fdr": r["fdr"], "p": r["pValue"], "n": r["uploadCount"], "expected": r["expected"],
             "over_under": r["overUnder"], "mapped_ids": r["mapped_ids"]}
            for r in results if re.search(GLUTAMATE, r["process"], re.I)]


def main():
    SCZ.mkdir(parents=True, exist_ok=True)
    rsids = [l.strip() for l in (SCZ / "scz_input_rsids.txt").read_text(encoding="utf-8").splitlines() if l.strip()]
    client = e4_run.TestClient(e4_run.main.app)
    before = pc.true_call_count()
    e4_run.current["label"] = "scz"
    resp = client.post("/workflow/overrepresentation",
                       json={"input_type": "rsIdList", "rsIdListQuery": {"rsIdList": rsids}, **e4_run.SETTINGS})
    body = resp.json()
    (SCZ / "scz_response.json").write_text(json.dumps(body, indent=1), encoding="utf-8")
    df, annoq_started = e4_run.annoq_dfs.get("scz", (None, None))
    if df is not None:
        df.to_csv(SCZ / "scz_annoq.tsv", sep="\t", index=False)
    if "scz" in e4_run.panther_raw:
        (SCZ / "scz_panther_raw.json").write_text(json.dumps(e4_run.panther_raw["scz"][0], indent=1), encoding="utf-8")
    out = {"panther_calls_before": before, "http_status": resp.status_code, "annoq_download_started": annoq_started,
           "pathways_call_started": e4_run.panther_raw.get("scz", (None, None))[1]}
    lines = []
    if resp.status_code != 200:
        out["stopped"] = f"pathways run HTTP {resp.status_code}: {str(body)[:300]}; GO BP call not made"
        lines.append("STOPPED: " + out["stopped"])
    else:
        e4_run.E4 = SCZ
        e4_run.write_reports("scz", body)
        res = e4_run.analyse("scz", body, rsids)
        res["variant_support"] = support_classes(body["rsId_gene_sources"])
        res["annovar_refseq_intergenic"] = intergenic_share(SCZ / "scz_annoq.tsv")
        res["glutamate_pathways_all"] = glutamate_rows(body["overrepresentation_results"])
        res["supp_csv"] = supp(df)
        out["pathways"] = res
        pc.MAX_ATTEMPTS = 1
        pc._widen = lambda reason: None
        try:
            data, cached = pc.overrep(body["gene_list"], "e4d:scz:go_bp", dataset="GO:0008150")
            (SCZ / "scz_go_bp_response.json").write_text(json.dumps(data, indent=1), encoding="utf-8")
            call = json.loads(pc.CALL_LOG.read_text(encoding="utf-8").splitlines()[-1])
            out["go_bp_call"] = {"time": call["time"], "status": call["status"], "from_cache": cached}
        except RuntimeError as exc:
            out["stopped"] = f"GO BP call failed: {exc}"
            lines.append("STOPPED: " + out["stopped"])
    out["panther_calls_after"] = pc.true_call_count()
    (SCZ / "scz_run_summary.json").write_text(json.dumps(out, indent=1), encoding="utf-8")
    if "pathways" in out:
        r, s = out["pathways"], out["pathways"]["input_report_summary"]
        lines.insert(0, f"scz: {r['list_size']} rsIDs; AnnoQ download {annoq_started}: {s['n_annotated']} annotated, "
                        f"{s['n_no_record']} no record, {s['n_no_gene']} no gene; {r['identifiers_sent']} identifiers sent, "
                        f"{r['identifiers_mapped_by_panther']} mapped by PANTHER; Pathways call {out['pathways_call_started']} "
                        f"HTTP 200; {len(r['significant_pathways'])} pathways FDR < 0.05: "
                        + "; ".join(f"{p['pathway']} ({p['fdr']:.2g}, {p['n_genes']})" for p in r["significant_pathways"]))
        if "go_bp_call" in out:
            lines.append(f"GO BP complete: POST {pc.PANTHER_OVERREP_URL} {out['go_bp_call']['time']} HTTP "
                         f"{out['go_bp_call']['status']}, {len(body['gene_list'])} IDs")
        lines.append(f"supplementary CSV: {r['supp_csv']}")
    lines.append(f"PANTHER call count {before} -> {out['panther_calls_after']}")
    log("E4d run: schizophrenia through the SNPWay backend (default union) + GO BP", lines)
    print("\n".join(lines))


if __name__ == "__main__":
    main()
