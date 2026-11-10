"""E4 follow-up: extra PANTHER annotation sets for the existing E4 union lists (gene_list in outputs/e4/<list>_response.json,
i.e. the identifiers the SNPWay backend sent for PANTHER Pathways). FISHER, FDR, same payload as the backend.

  python e4_followup_panther.py run      lipids GO BP complete, lipids Reactome, breast GO BP complete: 3 calls,
                                         sequential, single attempt, no widening; stops at the first failure
  python e4_followup_panther.py report   no network: significant terms, lipid themes with supporting genes, breast top terms
Reactome availability: PANTHER geneinfo responses carry ANNOT_TYPE_ID_REACTOME_PATHWAY
(release_version 86), and the SNPWay frontend lists the dataset.
Writes outputs/e4/followup/.
"""
import csv
import json
import re
import sys

import panther_client as pc
from common import OUT, ROOT, log

E4 = OUT / "e4"
FU = E4 / "followup"
GO_BP, REACTOME = "GO:0008150", "ANNOT_TYPE_ID_REACTOME_PATHWAY"
CALLS = [("lipids", GO_BP, "go_bp"), ("lipids", REACTOME, "reactome"), ("breast", GO_BP, "go_bp")]
LIPID_CORE = r"cholesterol|sterol|lipoprotein"
LIPID_BROAD = r"lipid|triglyceride|triacylglycerol|fatty acid|bile acid|chylomicron|phospholipid|isoprenoid"


def genes_of(label):
    return json.loads((E4 / f"{label}_response.json").read_text(encoding="utf-8"))["gene_list"]


def run():
    pc.MAX_ATTEMPTS = 1  # one attempt per call: no retry, no widening
    pc._widen = lambda reason: None
    FU.mkdir(parents=True, exist_ok=True)
    before = pc.true_call_count()
    lines = []
    for label, dataset, tag in CALLS:
        genes = genes_of(label)
        try:
            data, cached = pc.overrep(genes, f"e4_followup:{label}:{tag}", dataset=dataset)
        except RuntimeError as exc:
            lines.append(f"STOPPED at {label} {tag}: {exc}")
            break
        (FU / f"{label}_{tag}_response.json").write_text(json.dumps(data, indent=1), encoding="utf-8")
        call = json.loads(pc.CALL_LOG.read_text(encoding="utf-8").splitlines()[-1])
        lines.append(f"{label} {tag} ({dataset}): {len(genes)} IDs; POST {pc.PANTHER_OVERREP_URL} {call['time']} "
                     f"HTTP {call['status']}; from cache {cached}; tool release {data['results'].get('tool_release_date')}")
    lines.append(f"PANTHER call count {before} -> {pc.true_call_count()}")
    log("E4 follow-up PANTHER calls (lipids GO BP + Reactome, breast GO BP)", lines)
    print("\n".join(lines))


def terms(path):
    res = json.loads(path.read_text(encoding="utf-8"))["results"]
    res = res["result"] if isinstance(res["result"], list) else [res["result"]]
    return [t for t in res if t.get("term", {}).get("id")]


def symbolizer():
    by_ensg, by_hgnc = {}, {}
    for r in csv.DictReader((ROOT / "reference" / "coding_reference.csv").open(encoding="utf-8")):
        by_ensg[r["ensembl_gene_id"]] = r["symbol"]
        by_hgnc[r["hgnc_id"]] = r["symbol"]

    def sym(i):
        m = re.search(r"HGNC=(\d+)", i)
        return by_hgnc.get(f"HGNC:{m.group(1)}", i) if m else by_ensg.get(i, i)
    return sym


def row(t, sym):
    ids = str((t.get("input_list") or {}).get("mapped_ids", "") or "").split(",")
    return {"id": t["term"]["id"], "name": t["term"]["label"], "fdr": t["fdr"], "p_value": t["pValue"],
            "number_in_list": t["number_in_list"], "expected": t.get("expected"), "fold_enrichment": t.get("fold_enrichment"),
            "genes": sorted({sym(i.strip()) for i in ids if i.strip()})}


def report():
    sym = symbolizer()
    out = {}
    for label, dataset, tag in CALLS:
        path = FU / f"{label}_{tag}_response.json"
        if not path.exists():
            out[f"{label}_{tag}"] = "not run"
            continue
        ts = terms(path)
        over = [row(t, sym) for t in ts if t.get("plus_minus") == "+"]
        sig = sorted((r for r in over if r["fdr"] < 0.05), key=lambda r: r["fdr"])
        top = sorted(over, key=lambda r: r["p_value"])[:20]
        rec = {"dataset": dataset, "terms_tested": len(ts), "significant_over_fdr_lt_0_05": len(sig),
               "significant": sig, "top20_by_p": top}
        if label == "lipids":
            rec["lipid_core_significant"] = [r for r in sig if re.search(LIPID_CORE, r["name"], re.I)]
            rec["lipid_broad_significant"] = [r for r in sig if re.search(LIPID_BROAD, r["name"], re.I)
                                              and not re.search(LIPID_CORE, r["name"], re.I)]
            rec["lipid_core_genes"] = sorted({g for r in rec["lipid_core_significant"] for g in r["genes"]})
        out[f"{label}_{tag}"] = rec
        with (FU / f"{label}_{tag}_significant.csv").open("w", encoding="utf-8", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["id", "name", "fdr", "p_value", "number_in_list", "expected", "fold_enrichment", "genes"])
            for r in (sig if sig else top):
                w.writerow([r["id"], r["name"], r["fdr"], r["p_value"], r["number_in_list"], r["expected"],
                            r["fold_enrichment"], ";".join(r["genes"])])
    out["theme_regex"] = {"lipid_core": LIPID_CORE, "lipid_broad": LIPID_BROAD}
    (FU / "e4_followup_report.json").write_text(json.dumps(out, indent=1), encoding="utf-8")
    for k, v in out.items():
        if isinstance(v, dict) and "significant" in v:
            print(f"== {k}: {v['terms_tested']} terms tested, {v['significant_over_fdr_lt_0_05']} significant")
            for r in (v["significant"] or v["top20_by_p"])[:25]:
                print(f"   {r['id']} {r['name']} FDR {r['fdr']:.3g} p {r['p_value']:.3g} n {r['number_in_list']}"
                      + (f" [{','.join(r['genes'][:12])}]" if re.search(LIPID_CORE + '|' + LIPID_BROAD, r['name'], re.I) else ""))
            if "lipid_core_genes" in v:
                print(f"   lipid core terms {len(v['lipid_core_significant'])}, broad {len(v['lipid_broad_significant'])}; "
                      f"core genes {v['lipid_core_genes']}")


if __name__ == "__main__":
    {"run": run, "report": report}[sys.argv[1]]()
