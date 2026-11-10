"""Gene list of the original analysis (ref 26; 265 PANTHER genes) vs the current union: symmetric difference
with attribution.

No API calls: PANTHER gene sets come from the cached overrep responses; raw ID -> PANTHER gene links from
cached geneinfo responses (requested by s12a_panther_inputs.py, read from disk here) plus HGNC harmonization (s8 Harmonizer).

2024 extraction rules, as reconstructed from the 2024 list: the deployed extractor's
column handling, except that RefSeq names are split at every hyphen not joining two digits (no AS<n> join) and
dots are deleted. Re-applied here to the current AnnoQ download (outputs/step1/observed_annoq.tsv).

Attribution per differing gene:
  (a) symbol handling: the gene's source raw ID(s) follow from the current AnnoQ records under one generation's
      rules but not the other's (the data hold it, the extraction differs);
  (b) AnnoQ records: under the 2024 rules the current AnnoQ download does (current-only) or does not (2024-only)
      yield the source raw ID, so the records themselves changed (e.g. enhancer links).
"""
import csv
import json
import re
from collections import defaultdict

from common import OUT
from panther_client import CACHE_DIR
from run_lists import run_lists
from s8_gene_list_reconciliation import Harmonizer, panther_set

S1, S6 = OUT / "step1", OUT / "step6"
ENS_COLS = ["ANNOVAR_ensembl_Gene_ID", "SnpEff_ensembl_Gene_ID", "VEP_ensembl_Gene_ID"]
REFSEQ_COLS = ["ANNOVAR_refseq_Gene_ID", "SnpEff_refseq_Gene_ID", "VEP_refseq_Gene_Name"]


def refseq_2024(cell):
    entry = re.sub(r"^CHR_START-?", "", cell or "")
    out = []
    for sub in re.split(r"[|,]", entry):
        if not sub or "NONE" in sub.upper():
            continue
        parts = sub.split(":")[0].split("-")
        cur = parts[0]
        for p in parts[1:]:
            if cur and p and cur[-1].isdigit() and p[0].isdigit():
                cur += "-" + p
            else:
                out.append(cur)
                cur = p
        out.append(cur)
    return [g.replace(".", "") for g in out if g.replace(".", "")]


def extract_2024(row):
    """(raw ID, column) pairs the 2024 rules produce from one AnnoQ row."""
    got = []
    for c in ENS_COLS:
        got += [(g, c) for g in re.findall(r"ENSG\d+", row[c] or "", re.I)]
    for c in REFSEQ_COLS:
        got += [(g, c) for g in refseq_2024(row[c])]
    got += [(g.strip(), "enhancer_linked_genes") for g in (row["enhancer_linked_genes"] or "").split(";") if g.strip()]
    return got


def raw_to_panther_from_cache():
    """Every cached geneinfo response on disk (no request is made)."""
    m = defaultdict(set)
    for f in CACHE_DIR.glob("geneinfo_*.json"):
        d = json.loads(f.read_text(encoding="utf-8"))
        gl = d["response"]["search"]["mapped_genes"]["gene"]
        for g in gl if isinstance(gl, list) else [gl]:
            h = re.search(r"HGNC=(\d+)", g["accession"])
            for i in str(g.get("mapped_id_list", "")).split(","):
                if i.strip():
                    m[i.strip()].add(f"HGNC:{h.group(1)}" if h else g["accession"])
    return m


def main():
    lists = run_lists()
    old, cur = lists["original_2024"], lists["current"]
    H = Harmonizer()
    p_old, mapped_old = panther_set(old)
    p_cur, mapped_cur = panther_set(cur)
    g2p = raw_to_panther_from_cache()

    annoq = list(csv.DictReader((S1 / "observed_annoq.tsv").open(encoding="utf-8"), delimiter="\t"))
    emu = defaultdict(set)  # raw ID -> {(rsID, column)} under 2024 rules on the current download
    for row in annoq:
        for g, c in extract_2024(row):
            emu[g].add((row["rs_dbSNP151"], c))
    cur_src = defaultdict(set)
    per_col = json.loads((S1 / "observed_arm_gene_lists.json").read_text(encoding="utf-8"))["per_rsid"]
    for col, d in per_col.items():
        if col in ("union", "union_no_enhancer"):
            continue
        for rs, raws in d.items():
            for r in raws:
                cur_src[r].add((rs, col))

    emu_set, old_set, cur_set = set(emu), set(old), set(cur)
    check = {"emulated_unique_ids": len(emu_set), "list_2024_unique_ids": len(old_set),
             "in_both": len(emu_set & old_set), "2024_list_only": sorted(old_set - emu_set),
             "emulation_only": sorted(emu_set - old_set)}

    def sources(key, raws_list, mapped):
        """Raw IDs in a list that PANTHER mapped and that yield this PANTHER gene."""
        out = set()
        for r in raws_list:
            if r not in mapped and re.sub(r"\.\d+$", "", r) not in mapped:  # PANTHER reports MICA.4 as MICA
                continue
            k = H.harmonize(r)[0]
            if k == key or key in g2p.get(r, set()):
                out.add(r)
        if not out:  # fragments PANTHER maps through HGNC prev/alias symbols (e.g. "H" -> FUT1)
            c = H.code.get(key)
            if c:
                names = {n.upper() for n in (c["prev_symbol"] + "|" + c["alias_symbol"]).split("|") if n}
                out |= {r for r in raws_list if r in mapped and r.upper() in names}
        return sorted(out)

    rows = []
    for side, A, B, pA, pB, mA in (("2024 only", old, cur, p_old, p_cur, mapped_old),
                                   ("current only", cur, old, p_cur, p_old, mapped_cur)):
        for key in sorted(pA - pB, key=lambda k: H.label(k)):
            src = sources(key, A, mA)
            basis = "harmonization / cached geneinfo"
            if not src:  # single PANTHER-mapped ID unique to this list that yields no other gene (as s8)
                attributed = {r for g in pA for r in sources(g, A, mA)}
                for g in pA:  # fragments matching an HGNC prev/alias symbol of a gene PANTHER returned (DQA1 -> HLA-DQA1)
                    c = H.code.get(g)
                    if c:
                        names = {n.upper() for n in (c["prev_symbol"] + "|" + c["alias_symbol"]).split("|") if n}
                        attributed |= {x for x in A if x.upper() in names}
                cands = [x for x in A if x in mA and x not in set(B) and x not in attributed]
                if len(cands) == 1:
                    src, basis = cands, "by elimination (not confirmed by a call)"
            hg = H.hgnc.get(key, {})
            r = {"side": side, "gene": H.label(key), "hgnc_id": key, "locus_group": hg.get("locus_group", ""),
                 "source_raw_ids": src, "source_basis": basis}
            if side == "2024 only":
                derivable = {s: sorted(emu[s]) for s in src if s in emu}
                r["source_ids_derivable_from_current_annoq_2024_rules"] = derivable
                r["current_release_handling"] = {s: ("also in current list" if s in cur_set else "not in current list") for s in src}
                r["attribution"] = ("(a) symbol handling" if derivable else
                                    "(b) AnnoQ records" if src else "unresolved: no traceable source ID")
            else:
                derivable = {s: sorted(emu[s]) for s in src if s in emu}
                r["current_source_columns"] = {s: sorted(cur_src.get(s, [])) for s in src}
                r["source_ids_derivable_from_current_annoq_2024_rules"] = derivable
                r["attribution"] = ("(b) AnnoQ records" if derivable else
                                    "(a) symbol handling" if src else "unresolved: no traceable source ID")
            rows.append(r)

    out = {"p_2024": len(p_old), "p_current": len(p_cur), "shared": len(p_old & p_cur),
           "emulation_check": check, "differences": rows}
    S6.mkdir(parents=True, exist_ok=True)
    (S6 / "panther_genes_2024_vs_current.json").write_text(json.dumps(out, indent=1), encoding="utf-8")
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
