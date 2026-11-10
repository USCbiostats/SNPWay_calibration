"""Step 1: observed CRC run through the verbatim SNPWay AnnoQ path.

rsID query (download_SNPs_by_RsIDs) exactly as the backend builds it; rsIDs with
no AnnoQ row are retried by position (download_SNPs_by_IDs, bare CHR:POS expanded
to the 16 REF>ALT combos by the backend's own _expand_ids_for_annoq).
"""
import asyncio
import csv
import json
import statistics
import sys

import pandas as pd

from common import (ARMS, DEFAULT_EXTRACTOR, ENHANCER_COL, INPUT_CSV, OUT, PROXIMAL_COLS, SOURCE_COLS, annoq,
                    arm_mapping, log, read_annoq_tsv)
from src.query import IdsQuery, InputType, RsIdListQuery

S1 = OUT / "step1"


def read_input() -> list[dict]:
    text = INPUT_CSV.read_text(encoding="utf-8-sig")
    delim = csv.Sniffer().sniff(text.splitlines()[0], delimiters=",\t").delimiter
    rows = list(csv.DictReader(text.splitlines(), delimiter=delim))
    seen_rs, seen_pos, snps = set(), set(), []
    for r in rows:
        key_pos = f"{r['chr'].strip()}:{r['pos'].strip()}"
        if r["rsID"].strip() in seen_rs or key_pos in seen_pos:
            continue
        seen_rs.add(r["rsID"].strip())
        seen_pos.add(key_pos)
        snps.append({"rsID": r["rsID"].strip(), "chr": r["chr"].strip(), "pos": r["pos"].strip(),
                     "OTHER_ALLELE": r["OTHER_ALLELE"].strip(), "EFFECT_ALLELE": r["EFFECT_ALLELE"].strip()})
    stats = {"delimiter": "tab" if delim == "\t" else "comma", "rows": len(rows),
             "unique_rsID": len({r["rsID"].strip() for r in rows}),
             "unique_chr_pos": len({f"{r['chr'].strip()}:{r['pos'].strip()}" for r in rows}),
             "kept_after_dedup": len(snps)}
    return snps, stats


def share_bins(values: list[int]) -> dict:
    n = len(values)
    bins = {"0": sum(v == 0 for v in values), "1": sum(v == 1 for v in values),
            "2-5": sum(2 <= v <= 5 for v in values), "6-10": sum(6 <= v <= 10 for v in values),
            ">10": sum(v > 10 for v in values)}
    return {k: (c, c / n) for k, c in bins.items()}


def main() -> None:
    snps, in_stats = read_input()
    rsids = [s["rsID"] for s in snps]

    # rsID route, exactly as the backend's rsIdList input. --from-saved re-parses the logged
    # saved query (outputs/step1/observed_annoq.tsv) instead of querying AnnoQ again.
    from_saved = "--from-saved" in sys.argv
    if from_saved:
        df_rs = read_annoq_tsv(S1 / "observed_annoq.tsv")
    else:
        rs_query = RsIdListQuery(rsIdList=rsids)
        gql = annoq.create_gql_query(InputType.rsIdList, rs_query)
        df_rs = asyncio.run(annoq.get_annoq_df(InputType.rsIdList, rs_query))
        df_rs.to_csv(S1 / "observed_annoq.tsv", sep="\t", index=False)
        (S1 / "observed_rsid_query.graphql").write_text(gql, encoding="utf-8")

    # rs_dbSNP151 may hold more than one ID per row in principle; check
    rs_vals = df_rs["rs_dbSNP151"].astype(str).str.strip()
    multi_id_rows = int(rs_vals.str.contains(r"[;,|]").sum())
    rows_per_rsid = rs_vals.value_counts()
    with_row = set(rs_vals) & set(rsids)

    # coordinate consistency between AnnoQ rows and the input CSV
    csv_pos = {s["rsID"]: (s["chr"], s["pos"]) for s in snps}
    coord_mismatch = []
    for _, row in df_rs.iterrows():
        rs = str(row["rs_dbSNP151"]).strip()
        if rs in csv_pos and (str(row["chr"]).replace("chr", ""), str(row["pos"])) != csv_pos[rs]:
            coord_mismatch.append({"rsID": rs, "csv": ":".join(csv_pos[rs]), "annoq": f"{row['chr']}:{row['pos']}"})

    # position fallback for rsIDs without a row
    no_row = [s for s in snps if s["rsID"] not in with_row]
    df_pos = pd.DataFrame()
    if no_row and from_saved:
        df_pos = read_annoq_tsv(S1 / "observed_annoq_position_fallback.tsv")
    elif no_row:
        ids = [f"{s['chr']}:{s['pos']}" for s in no_row]
        df_pos = asyncio.run(annoq.get_annoq_df(InputType.ids, IdsQuery(ids=ids)))
        df_pos.to_csv(S1 / "observed_annoq_position_fallback.tsv", sep="\t", index=False)
    pos_found = set()
    if not df_pos.empty:
        pos_found = {f"chr{str(c).replace('chr', '')}:{p}" for c, p in zip(df_pos["chr"], df_pos["pos"])}

    # per-arm mappings: rsID route keyed by rs_dbSNP151, position route keyed by chr:pos
    arm_rs = {arm: arm_mapping(df_rs, cols) for arm, cols in ARMS.items()}
    arm_pos = {arm: arm_mapping(df_pos, cols, force_chr_pos_keys=True) for arm, cols in ARMS.items()}

    categories = {"mapped_by_rsid": [], "found_only_by_position": [], "absent_from_annoq": []}
    route = {}
    for s in snps:
        cp = f"chr{s['chr']}:{s['pos']}"
        if s["rsID"] in with_row:
            categories["mapped_by_rsid"].append(s["rsID"]); route[s["rsID"]] = ("rsid", s["rsID"])
        elif cp in pos_found:
            categories["found_only_by_position"].append(s["rsID"]); route[s["rsID"]] = ("position", cp)
        else:
            categories["absent_from_annoq"].append(s["rsID"]); route[s["rsID"]] = ("absent", None)

    def genes_for(rs: str, arm: str) -> list[str]:
        kind, key = route[rs]
        if kind == "rsid":
            return arm_rs[arm].get(key, [])
        if kind == "position":
            return arm_pos[arm].get(key, [])
        return []

    row_zero_genes = [rs for rs in rsids if route[rs][0] != "absent" and not genes_for(rs, "union")]
    with_genes_rsid_route = [rs for rs in rsids if route[rs][0] == "rsid" and genes_for(rs, "union")]
    with_genes_any_route = [rs for rs in rsids if genes_for(rs, "union")]

    # observed gene lists: rsID route only, as the deployed tool would produce for this rsID input
    observed_lists = {arm: sorted({g for genes in m.values() for g in genes}) for arm, m in arm_rs.items()}
    (S1 / "observed_arm_gene_lists.json").write_text(json.dumps(
        {"keyed_by": "rs_dbSNP151 (rsID route only, mirrors SNPWay rsID-list input)",
         "extractor": DEFAULT_EXTRACTOR,
         "arm_columns": ARMS,
         "gene_lists": observed_lists,
         "per_rsid": arm_rs}, indent=1), encoding="utf-8")

    (S1 / "observed_unmapped_rsids.txt").write_text(
        "# rsIDs with no AnnoQ row from download_SNPs_by_RsIDs (dbSNP151 / HRC.r1-1)\n"
        + "".join(f"{s['rsID']}\t{s['chr']}:{s['pos']}\n" for s in no_row), encoding="utf-8")
    (S1 / "observed_mapping_categories.json").write_text(json.dumps(
        {**{k: {"n": len(v), "rsids": v} for k, v in categories.items()},
         "row_but_zero_genes": {"n": len(row_zero_genes), "rsids": row_zero_genes},
         "with_genes_rsid_route": {"n": len(with_genes_rsid_route)},
         "with_genes_any_route": {"n": len(with_genes_any_route)}}, indent=1), encoding="utf-8")

    # source membership (UpSet input) over the observed union list
    union = observed_lists["union"]
    per_source = {c: set(observed_lists[c]) for c in SOURCE_COLS}
    with (S1 / "observed_source_membership_raw_ids.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["gene"] + SOURCE_COLS)
        for g in union:
            w.writerow([g] + [int(g in per_source[c]) for c in SOURCE_COLS])
    unique_counts = {c: {"total": len(per_source[c]),
                         "unique_to_source": len(per_source[c] - set().union(*(per_source[o] for o in SOURCE_COLS if o != c)))}
                     for c in SOURCE_COLS}
    (S1 / "observed_source_unique_counts_raw_ids.json").write_text(json.dumps(unique_counts, indent=1), encoding="utf-8")

    # genes per SNP (R1 1c)
    gps_rows = []
    for s in snps:
        rs = s["rsID"]
        row = {"rsID": rs, "chr": s["chr"], "pos": s["pos"], "mapping_route": route[rs][0]}
        for arm in ARMS:
            row[f"n_{arm}"] = len(genes_for(rs, arm))
        row["n_proximal"] = row["n_union_no_enhancer"]
        row["n_enhancer"] = row[f"n_{ENHANCER_COL}"]
        row["union_genes"] = ";".join(genes_for(rs, "union"))
        gps_rows.append(row)
    gps = pd.DataFrame(gps_rows)
    gps.drop(columns=["union_genes"]).to_csv(S1 / "genes_per_snp_raw_ids.csv", index=False)

    lines = [f"Genes per input SNP, n = {len(gps)} SNPs (SNPs with zero genes included as 0).",
             "Counts are unique gene identifiers as emitted by the SNPWay extractors (Ensembl IDs and symbols are not harmonized).",
             f"n_proximal = union of {', '.join(PROXIMAL_COLS)}; n_enhancer = {ENHANCER_COL}; n_union = all 7.", ""]
    for col in ["n_proximal", "n_enhancer", "n_union"]:
        v = gps[col].tolist()
        lines.append(f"{col}: mean {statistics.mean(v):.2f}, median {statistics.median(v):g}, max {max(v)}")
        for b, (c, f) in share_bins(v).items():
            lines.append(f"    {b:>5} genes: {c:4d} SNPs ({f:6.1%})")
        lines.append("")
    top = gps.sort_values(["n_union", "rsID"], ascending=[False, True]).head(10)
    lines.append("Top 10 SNPs by n_union:")
    for _, r in top.iterrows():
        lines.append(f"  {r['rsID']} ({r['chr']}:{r['pos']}): n_union {r['n_union']}, n_proximal {r['n_proximal']}, "
                     f"n_enhancer {r['n_enhancer']}; genes: {r['union_genes']}")
    (S1 / "genes_per_snp_raw_ids_summary.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")

    summary = {
        "input": in_stats,
        "annoq_rows_rsid_query": len(df_rs),
        "rows_with_multiple_ids_in_rs_dbSNP151": multi_id_rows,
        "rsids_with_more_than_one_row": int((rows_per_rsid > 1).sum()),
        "unexpected_rsids_returned": sorted(set(rs_vals) - set(rsids)),
        "coordinate_mismatches_vs_csv": coord_mismatch,
        "position_fallback_rows": len(df_pos),
        "categories": {k: len(v) for k, v in categories.items()},
        "row_but_zero_genes": len(row_zero_genes),
        "with_genes_rsid_route": len(with_genes_rsid_route),
        "with_genes_any_route": len(with_genes_any_route),
        "observed_gene_list_sizes": {arm: len(g) for arm, g in observed_lists.items()},
        "union_ensembl_ids": sum(g.upper().startswith("ENSG") for g in union),
        "union_symbols": sum(not g.upper().startswith("ENSG") for g in union),
        "source_unique_counts": unique_counts,
    }
    (S1 / "step1_summary.json").write_text(json.dumps(summary, indent=1), encoding="utf-8")
    if from_saved:
        lines = [f"no AnnoQ call; re-parsed the saved query ({len(df_rs)} rsID rows, {len(df_pos)} position-fallback rows)",
                 f"union raw IDs: {len(observed_lists['union'])}"]
    else:
        lines = [
            "POST https://api-v2.annoq.org/graphql download_SNPs_by_RsIDs (query text: outputs/step1/observed_rsid_query.graphql); TSV via https://api-v2.annoq.org/download<path>",
            f"rsID query: {len(rsids)} rsIDs sent, {len(df_rs)} rows returned",
            f"position fallback: {len(no_row)} rsIDs retried via download_SNPs_by_IDs (16-combo expansion), {len(df_pos)} rows returned",
        ]
    log(f"Step 1: observed run ({DEFAULT_EXTRACTOR} extractor{', re-parsed from saved AnnoQ TSV' if from_saved else ''})", lines)
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()
