"""Step 1b: classify SNPWay raw gene IDs against the project's protein-coding reference.

Reference: reference/coding_reference.csv, derived once from the HGNC complete set
(locus_group == "protein-coding gene"). "Protein-coding" in manuscript-facing outputs means
"matched to this file".

Matching rules per raw ID type:
  ENSG IDs          -> ensembl_gene_id (version suffix stripped)
  gene symbols      -> symbol (exact, case-insensitive); if no hit, prev_symbol; then alias_symbol.
                       A prev/alias value mapping to more than one gene stays unmatched (listed).
                       A trailing ".<digits>" version suffix may be stripped before the symbol match
                       (match_type symbol_version_stripped; classification only), but only for IDs
                       seen solely in SnpEff's RefSeq column (SnpEff duplicate-name versioning).
                       Guard: a raw symbol that is the current HGNC symbol of a non-coding gene
                       (hgnc_current_symbols.csv) is never resolved through prev/alias.
  PANTHER long IDs  -> hgnc_id by HGNC number; UniProtKB accession cross-checked
                       against uniprot_ids ("|"-separated)
Reporting only: nothing here changes the PANTHER inputs, which stay the raw SNPWay lists.
"""
import csv
import json
import re
import statistics
from collections import defaultdict

import pandas as pd

from common import ARMS, ENHANCER_COL, INPUT_CSV, OUT, PROXIMAL_COLS, ROOT, SOURCE_COLS, read_annoq_tsv

S1 = OUT / "step1"
REF_FILE = ROOT / "reference" / "coding_reference.csv"
CURRENT_SYMBOLS = ROOT / "reference" / "hgnc_current_symbols.csv"  # current symbol -> locus_group, all HGNC genes
REFSEQ_COLS = ["ANNOVAR_refseq_Gene_ID", "SnpEff_refseq_Gene_ID", "VEP_refseq_Gene_Name"]
LONG_ID = re.compile(r"HGNC=(\d+)\|UniProtKB=([A-Za-z0-9-]+)")


def load_reference():
    text = REF_FILE.read_text(encoding="utf-8-sig")
    delim = csv.Sniffer().sniff(text[:4096], delimiters=",\t;").delimiter
    rows = [r for r in csv.DictReader(text.splitlines(), delimiter=delim)
            if any((v or "").strip() for v in r.values())]
    by_hgnc, by_ens, by_sym, by_uniprot = {}, {}, {}, defaultdict(set)
    by_prev, by_alias = defaultdict(set), defaultdict(set)
    for r in rows:
        rec = {k: (v or "").strip() for k, v in r.items()}
        rec["uniprot_set"] = {u.strip() for u in rec["uniprot_ids"].split("|") if u.strip()}
        by_hgnc[rec["hgnc_id"]] = rec
        if rec["ensembl_gene_id"]:
            by_ens[rec["ensembl_gene_id"].upper()] = rec["hgnc_id"]
        by_sym.setdefault(rec["symbol"].upper(), set()).add(rec["hgnc_id"])
        for u in rec["uniprot_set"]:
            by_uniprot[u].add(rec["hgnc_id"])
        for v in filter(None, rec["prev_symbol"].split("|")):
            by_prev[v.strip().upper()].add(rec["hgnc_id"])
        for v in filter(None, rec["alias_symbol"].split("|")):
            by_alias[v.strip().upper()].add(rec["hgnc_id"])
    sym_collisions = {s: ids for s, ids in by_sym.items() if len(ids) > 1}
    by_sym = {s: next(iter(ids)) for s, ids in by_sym.items() if len(ids) == 1}
    return rows, delim, by_hgnc, by_ens, by_sym, by_uniprot, sym_collisions, by_prev, by_alias


def id_type(raw: str) -> str:
    if LONG_ID.search(raw):
        return "panther_long_id"
    if re.fullmatch(r"ENSG\d+(\.\d+)?", raw, re.IGNORECASE):
        return "ensembl"
    return "symbol"


def refseq_tokens(cell: str) -> list[str]:
    """Sub-entries as the deployed extract_refseq_gene_ids sees them, before its hyphen split."""
    if not cell:
        return []
    entry = re.sub(r"^CHR_START-?", "", cell)
    return [sub.split(":")[0] for sub in re.split(r"[|,]", entry) if "NONE" not in sub.upper()]


def main():
    ref_rows, delim, by_hgnc, by_ens, by_sym, by_uniprot, sym_collisions, by_prev, by_alias = load_reference()
    prev_unmatched_file = S1 / "unmatched_raw_ids.csv"
    prev_unmatched = set(pd.read_csv(prev_unmatched_file).raw_id) if prev_unmatched_file.exists() else set()
    current_locus = {r["symbol"].upper(): r["locus_group"] for r in
                     csv.DictReader(CURRENT_SYMBOLS.open(encoding="utf-8"))}

    def is_current_noncoding(sym: str) -> bool:
        return current_locus.get(sym.upper(), "protein-coding gene") != "protein-coding gene"
    ambiguous = []
    obs = json.loads((S1 / "observed_arm_gene_lists.json").read_text(encoding="utf-8"))
    per_rsid = obs["per_rsid"]

    # ".N" stripping only for SnpEff's duplicate-name versioning (HLA-C.7, MICA.4). Names that
    # ANNOVAR or VEP also report (e.g. CAND1.11, a chr11 RefSeq gene, not CAND1 on chr12) are real names.
    non_snpeff_refseq_ids = {g for col in ("ANNOVAR_refseq_Gene_ID", "VEP_refseq_Gene_Name")
                             for genes in per_rsid[col].values() for g in genes}
    # read_annoq_tsv applies the closest-gene fallback, so the raw RefSeq cells below are the ones extracted
    annoq_rows = {r["rs_dbSNP151"].strip(): r for r in read_annoq_tsv(S1 / "observed_annoq.tsv").to_dict("records")}
    snps = list(csv.DictReader(INPUT_CSV.read_text(encoding="utf-8-sig").splitlines()))

    # extractor-split evidence from the raw RefSeq cells. SnpEff writes intergenic regions as
    # GENE1-GENE2, so splitting on "-" is often correct; a part counts as a fragment only when it
    # joins with a hyphen neighbour into a reference symbol (HLA + C -> HLA-C), or is a short
    # alphabetic piece (HLA, G, CAA, LINC), ignoring any ".N" suffix.
    split_parent = defaultdict(set)   # (rsID, raw_id) -> parent tokens where it looks like a fragment
    joins_reference = defaultdict(set)  # subset: part joins a neighbour into a reference symbol
    lost_genes = []                   # reference symbols that exist only as a hyphenated token

    def strip_n(x):
        return re.sub(r"\.\d+$", "", x)

    def short_piece(x):  # unmatched short alphabetic piece such as HLA, G, CAA, LINC
        return re.fullmatch(r"[A-Za-z]{1,4}", strip_n(x)) and strip_n(x).upper() not in by_sym

    for rs, row in annoq_rows.items():
        for col in REFSEQ_COLS:
            for tok in refseq_tokens(row.get(col, "")):
                parts = tok.split("-")
                if len(parts) < 2:
                    continue
                for k, p in enumerate(parts):
                    neighbours = [strip_n("-".join(parts[a:b])) for a in range(len(parts)) for b in range(a + 2, len(parts) + 1)
                                  if a <= k < b]
                    partner_short = len(parts) == 2 and short_piece(parts[1 - k]) and strip_n(p).upper() not in by_sym
                    if any(n.upper() in by_sym for n in neighbours):
                        joins_reference[(rs, p)].add(tok)
                        split_parent[(rs, p)].add(tok)
                    elif short_piece(p) or partner_short:
                        split_parent[(rs, p)].add(tok)

    # fragments are never resolved through prev_symbol / alias_symbol (e.g. "B" from HLA-B -> alias of PPIB)
    fragment_ids = {raw for (_, raw) in split_parent}
    alias_blocked = []

    crosscheck = []

    def match(raw: str):
        kind, mtype = id_type(raw), ""
        if kind == "ensembl":
            hid = by_ens.get(raw.upper().split(".")[0])
            mtype = "ensembl_gene_id" if hid else ""
        elif kind == "symbol":
            hid = by_sym.get(raw.upper())
            mtype = "symbol" if hid else ""
            stripped = re.sub(r"\.\d+$", "", raw)
            if not hid and stripped != raw and raw not in non_snpeff_refseq_ids and by_sym.get(stripped.upper()):
                hid, mtype = by_sym[stripped.upper()], "symbol_version_stripped"
            if not hid and raw in fragment_ids:
                hits = {col: sorted(by_hgnc[h]["symbol"] for h in t.get(raw.upper(), set()))
                        for col, t in (("prev_symbol", by_prev), ("alias_symbol", by_alias))}
                if any(hits.values()):
                    alias_blocked.append({"raw_id": raw, **{f"would_match_{c}": ";".join(v) for c, v in hits.items()}})
            if not hid and not is_current_noncoding(raw) and not is_current_noncoding(stripped) and raw not in fragment_ids:
                for col, table in (("prev_symbol", by_prev), ("alias_symbol", by_alias)):
                    hits = table.get(raw.upper(), set())
                    if len(hits) == 1:
                        hid, mtype = next(iter(hits)), col
                        break
                    if len(hits) > 1:
                        ambiguous.append({"raw_id": raw, "matched_column": col, "n_genes": len(hits),
                                          "candidate_symbols": ";".join(sorted(by_hgnc[h]["symbol"] for h in hits))})
                        break
        else:
            num, acc = LONG_ID.search(raw).groups()
            hid = f"HGNC:{num}" if f"HGNC:{num}" in by_hgnc else None
            acc_genes = sorted(by_uniprot.get(acc, set()))
            if hid is None or acc not in by_hgnc[hid]["uniprot_set"]:
                crosscheck.append({"raw_id": raw, "hgnc_id_from_long_id": f"HGNC:{num}",
                                   "hgnc_in_reference": hid is not None,
                                   "reference_uniprot_ids": by_hgnc[hid]["uniprot_ids"] if hid else "",
                                   "uniprot_in_long_id": acc,
                                   "reference_genes_listing_that_uniprot": ";".join(acc_genes)})
            mtype = "hgnc_id" if hid else ""
        return kind, hid, mtype

    # long table: one row per (rsID, source, raw_id), rsID route
    cache, long_rows = {}, []
    for s in snps:
        rs = s["rsID"].strip()
        for src in SOURCE_COLS:
            for raw in per_rsid[src].get(rs, []):
                if raw not in cache:
                    cache[raw] = match(raw)
                kind, hid, mtype = cache[raw]
                long_rows.append({"rsID": rs, "chr": s["chr"].strip(), "pos": s["pos"].strip(), "source": src,
                                  "raw_id": raw, "id_type": kind, "match_status": "matched" if hid else "unmatched",
                                  "match_type": mtype, "hgnc_id": hid or "", "symbol": by_hgnc[hid]["symbol"] if hid else ""})
    long_df = pd.DataFrame(long_rows)
    long_df.to_csv(S1 / "snp_gene_map_by_arm.csv", index=False)
    pd.DataFrame(ambiguous, columns=["raw_id", "matched_column", "n_genes", "candidate_symbols"]
                 ).to_csv(S1 / "ambiguous_alias_ids.csv", index=False)
    pd.DataFrame(alias_blocked).to_csv(S1 / "alias_resolution_blocked_fragments.csv", index=False)
    pd.DataFrame(crosscheck, columns=["raw_id", "hgnc_id_from_long_id", "hgnc_in_reference", "reference_uniprot_ids",
                                      "uniprot_in_long_id", "reference_genes_listing_that_uniprot"]
                 ).to_csv(S1 / "panther_long_id_uniprot_crosscheck.csv", index=False)

    # reference symbols that exist only as a hyphenated token (extractor split)
    lost_genes = []
    for rs, row in annoq_rows.items():
        for col in REFSEQ_COLS:
            for tok in refseq_tokens(row.get(col, "")):
                parts = tok.split("-")
                if len(parts) < 2:
                    continue
                for i in range(len(parts)):
                    for j in range(i + 2, len(parts) + 1):
                        joined = "-".join(parts[i:j])
                        for cand, note in ((joined, "exact"), (re.sub(r"\.\d+$", "", joined), "after removing .N suffix")):
                            hid = by_sym.get(cand.upper())
                            if hid and cand not in per_rsid[col].get(rs, []):
                                lost_genes.append({"rsID": rs, "source": col, "annoq_token": tok, "reference_symbol": by_hgnc[hid]["symbol"],
                                                   "hgnc_id": hid, "match": note,
                                                   "symbol_matched_elsewhere_for_snp": hid in set(long_df.loc[long_df.rsID == rs, "hgnc_id"])})
                                break
    lost_df = pd.DataFrame(lost_genes).drop_duplicates()
    lost_df.to_csv(S1 / "extractor_split_lost_genes.csv", index=False)

    # matched symbols that only ever arise as a fragment of a hyphenated token (possible false matches)
    frag_matched = []
    for r in long_rows:
        if r["source"] in REFSEQ_COLS and r["match_status"] == "matched" and r["id_type"] == "symbol":
            parents = joins_reference.get((r["rsID"], r["raw_id"]), set())
            whole = r["raw_id"] in refseq_tokens(annoq_rows[r["rsID"]].get(r["source"], ""))
            if parents and not whole:
                frag_matched.append({**r, "annoq_tokens": ";".join(sorted(parents))})
    pd.DataFrame(frag_matched).to_csv(S1 / "extractor_fragment_matched_symbols.csv", index=False)

    # unmatched IDs for review
    um = long_df[long_df.match_status == "unmatched"]
    unmatched = []
    for raw, g in um.groupby("raw_id"):
        parents = set().union(*(split_parent.get((rs, raw), set()) for rs in g.rsID))
        kind = g.id_type.iloc[0]
        if kind == "ensembl":
            cat = "ENSG not in coding reference"
        elif kind == "panther_long_id":
            cat = "PANTHER long ID not in reference"
        elif parents:
            cat = "looks like extractor fragment"
        else:
            cat = "plain symbol that may be an alias or non-coding"
        note = ""
        base = re.sub(r"\.\d+$", "", raw)
        if kind == "symbol" and base != raw and base.upper() in by_sym:
            note = f"base symbol {by_hgnc[by_sym[base.upper()]]['symbol']} is in reference after removing .N suffix"
        unmatched.append({"raw_id": raw, "id_type": kind, "sources": ";".join(sorted(set(g.source))),
                          "n_snps": g.rsID.nunique(), "rsids": ";".join(sorted(set(g.rsID))),
                          "best_guess_category": cat, "evidence_annoq_tokens": ";".join(sorted(parents)), "note": note,
                          "hgnc_current_symbol_locus_group": current_locus.get(raw.upper(), current_locus.get(re.sub(r"\.\d+$", "", raw).upper(), "")),
                          "ambiguous_prev_or_alias": raw in {a["raw_id"] for a in ambiguous}})
    um_df = pd.DataFrame(unmatched).sort_values(["best_guess_category", "raw_id"])
    um_df.to_csv(S1 / "unmatched_raw_ids.csv", index=False)

    # per-arm coding gene sets
    matched = long_df[long_df.match_status == "matched"]
    arm_coding = {arm: set(matched[matched.source.isin(cols)].hgnc_id) for arm, cols in ARMS.items()}
    arm_raw = {arm: set(long_df[long_df.source.isin(cols)].raw_id) for arm, cols in ARMS.items()}
    arm_unmatched = {arm: set(um[um.source.isin(cols)].raw_id) for arm, cols in ARMS.items()}

    # source membership on symbols (UpSet input)
    src_sets = {c: set(matched[matched.source == c].hgnc_id) for c in SOURCE_COLS}
    with (S1 / "observed_source_membership.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["symbol", "hgnc_id"] + SOURCE_COLS)
        for hid in sorted(arm_coding["union"], key=lambda h: by_hgnc[h]["symbol"]):
            w.writerow([by_hgnc[hid]["symbol"], hid] + [int(hid in src_sets[c]) for c in SOURCE_COLS])
    unique_counts = {}
    for c in SOURCE_COLS:
        others = set().union(*(src_sets[o] for o in SOURCE_COLS if o != c))
        unique_counts[c] = {"coding_genes": len(src_sets[c]), "unique_to_source": len(src_sets[c] - others),
                            "unique_symbols": sorted(by_hgnc[h]["symbol"] for h in src_sets[c] - others)}
    (S1 / "observed_source_unique_counts.json").write_text(json.dumps(unique_counts, indent=1), encoding="utf-8")

    # genes per SNP: primary = distinct matched coding genes; raw identifier counts kept alongside
    def per_snp(rs, cols, coding=True):
        sub = long_df[(long_df.rsID == rs) & long_df.source.isin(cols)]
        return sub[sub.match_status == "matched"].hgnc_id.nunique() if coding else sub.raw_id.nunique()

    gps = []
    for s in snps:
        rs = s["rsID"].strip()
        row = {"rsID": rs, "chr": s["chr"].strip(), "pos": s["pos"].strip(),
               "has_annoq_row": rs in annoq_rows}
        for arm, cols in ARMS.items():
            row[f"n_{arm}"] = per_snp(rs, cols)
        row["n_proximal"] = per_snp(rs, PROXIMAL_COLS)
        row["n_enhancer"] = per_snp(rs, [ENHANCER_COL])
        row["n_union"] = per_snp(rs, SOURCE_COLS)
        row["n_proximal_raw_ids"] = per_snp(rs, PROXIMAL_COLS, coding=False)
        row["n_enhancer_raw_ids"] = per_snp(rs, [ENHANCER_COL], coding=False)
        row["n_union_raw_ids"] = per_snp(rs, SOURCE_COLS, coding=False)
        row["union_symbols"] = ";".join(sorted(by_hgnc[h]["symbol"] for h in
                                               set(matched[matched.rsID == rs].hgnc_id)))
        gps.append(row)
    gps_df = pd.DataFrame(gps)
    gps_df.drop(columns=["union_symbols"]).to_csv(S1 / "genes_per_snp.csv", index=False)

    def block(col):
        v = gps_df[col].tolist()
        bins = {"0": sum(x == 0 for x in v), "1": sum(x == 1 for x in v), "2-5": sum(2 <= x <= 5 for x in v),
                "6-10": sum(6 <= x <= 10 for x in v), ">10": sum(x > 10 for x in v)}
        out = [f"{col}: mean {statistics.mean(v):.2f}, median {statistics.median(v):g}, max {max(v)}"]
        out += [f"    {b:>5} genes: {c:4d} SNPs ({c / len(v):6.1%})" for b, c in bins.items()]
        return out + [""]

    lines = [f"Genes per input SNP, n = {len(gps_df)} SNPs (SNPs with zero genes included as 0).",
             "Primary counts: distinct protein-coding genes, i.e. raw SNPWay IDs matched to the project",
             "reference (hgnc_complete_set - uniprot.csv); ENSG, symbol and PANTHER long IDs of one gene count once.",
             f"n_proximal = {', '.join(PROXIMAL_COLS)}; n_enhancer = {ENHANCER_COL} (PEREGRINE); n_union = all 7.", ""]
    for col in ["n_proximal", "n_enhancer", "n_union"]:
        lines += block(col)
    lines += ["Secondary: raw SNPWay identifiers per SNP (as sent to PANTHER, not harmonized):", ""]
    for col in ["n_proximal_raw_ids", "n_enhancer_raw_ids", "n_union_raw_ids"]:
        lines += block(col)
    lines.append("Top 10 SNPs by n_union (protein-coding):")
    for _, r in gps_df.sort_values(["n_union", "rsID"], ascending=[False, True]).head(10).iterrows():
        lines.append(f"  {r.rsID} ({r.chr}:{r.pos}): n_union {r.n_union}, n_proximal {r.n_proximal}, "
                     f"n_enhancer {r.n_enhancer}; genes: {r.union_symbols.replace(';', ', ')}")
    (S1 / "genes_per_snp_summary.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")

    snps_with_coding = {arm: sum(1 for s in snps if not arm_coding[arm].isdisjoint(
        set(matched[(matched.rsID == s["rsID"].strip()) & matched.source.isin(ARMS[arm])].hgnc_id)))
        for arm in ARMS}
    summary = {
        "reference": {"file": REF_FILE.name, "delimiter": "comma" if delim == "," else repr(delim),
                      "gene_rows": len(ref_rows), "case_insensitive_symbol_collisions": len(sym_collisions)},
        "match_type_counts_unique_raw_ids": long_df.drop_duplicates("raw_id").match_type.replace("", "unmatched").value_counts().to_dict(),
        "previously_unmatched_now_resolved": sorted(set(long_df[long_df.match_status == "matched"].raw_id) & prev_unmatched),
        "newly_unmatched": sorted(set(um.raw_id) - prev_unmatched) if prev_unmatched else [],
        "ambiguous_prev_or_alias": ambiguous,
        "alias_resolution_blocked_fragments": alias_blocked,
        "long_table_rows": len(long_df),
        "raw_ids_union": len(arm_raw["union"]),
        "raw_ids_matched_union": len(arm_raw["union"] - arm_unmatched["union"]),
        "raw_ids_unmatched_union": len(arm_unmatched["union"]),
        "unmatched_by_category": um_df.best_guess_category.value_counts().to_dict(),
        "match_rate_by_id_type": {k: f"{(g.match_status == 'matched').sum()}/{len(g)}" for k, g in
                                  long_df.drop_duplicates("raw_id").groupby("id_type")},
        "coding_genes_per_arm": {a: len(s) for a, s in arm_coding.items()},
        "raw_ids_per_arm": {a: len(s) for a, s in arm_raw.items()},
        "snps_with_ge1_coding_gene_per_arm": snps_with_coding,
        "panther_long_id_uniprot_disagreements": len(crosscheck),
        "extractor_split_lost_gene_rows": len(lost_df),
        "extractor_split_lost_genes_not_recovered_elsewhere": sorted(set(
            lost_df.loc[~lost_df.symbol_matched_elsewhere_for_snp, "reference_symbol"])) if len(lost_df) else [],
        "extractor_fragment_matched_symbols": sorted({r["raw_id"] for r in frag_matched}),
        "source_unique_coding_counts": {c: {k: v for k, v in d.items() if k != "unique_symbols"} for c, d in unique_counts.items()},
    }
    (S1 / "step1b_reference_summary.json").write_text(json.dumps(summary, indent=1), encoding="utf-8")
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()
