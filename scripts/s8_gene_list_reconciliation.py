"""Helpers for the comparison with the original analysis (s12): HGNC harmonization of raw SNPWay IDs and PANTHER
gene sets from cached overrepresentation responses (no API calls).

Harmonization (as s1b_reference_match.py): PANTHER long ID -> HGNC number; ENSG -> coding_reference
ensembl_gene_id; symbol -> current HGNC symbol (any locus group), SnpEff .N stripping, then prev/alias
among coding genes (single-gene hits; never for fragments or current non-coding symbols).
"""
import csv
import json
import re
from collections import defaultdict

from common import OUT, ROOT
from panther_client import CACHE_DIR, cache_key
from snpway_fixed.fixed_extractors import extract_refseq_gene_ids_fixed

S1 = OUT / "step1"
REFSEQ_COLS = ["ANNOVAR_refseq_Gene_ID", "SnpEff_refseq_Gene_ID", "VEP_refseq_Gene_Name"]
GENE_COLS = ["ANNOVAR_ensembl_Gene_ID", "ANNOVAR_refseq_Gene_ID", "SnpEff_ensembl_Gene_ID", "SnpEff_refseq_Gene_ID",
             "VEP_ensembl_Gene_ID", "VEP_refseq_Gene_Name", "enhancer_linked_genes"]


class Harmonizer:
    def __init__(self):
        coding = list(csv.DictReader((ROOT / "reference" / "coding_reference.csv").open(encoding="utf-8")))
        self.code = {r["hgnc_id"]: r for r in coding}
        self.by_ens = {r["ensembl_gene_id"].upper(): r["hgnc_id"] for r in coding if r["ensembl_gene_id"]}
        self.prev, self.alias = defaultdict(set), defaultdict(set)
        for r in coding:
            for v in filter(None, r["prev_symbol"].split("|")):
                self.prev[v.upper()].add(r["hgnc_id"])
            for v in filter(None, r["alias_symbol"].split("|")):
                self.alias[v.upper()].add(r["hgnc_id"])
        cur = list(csv.DictReader((ROOT / "reference" / "hgnc_current_symbols.csv").open(encoding="utf-8")))
        self.sym = {r["symbol"].upper(): r for r in cur}
        self.hgnc = {r["hgnc_id"]: r for r in cur}
        annoq = list(csv.DictReader((S1 / "observed_annoq.tsv").open(encoding="utf-8"), delimiter="\t"))
        self.tokens, self.non_snpeff = set(), set()
        for row in annoq:
            for c in REFSEQ_COLS:
                for sub in re.split(r"[|,]", re.sub(r"^CHR_START-?", "", row[c] or "")):
                    if sub and "NONE" not in sub.upper():
                        self.tokens.add(sub.split(":")[0])
                        if c != "SnpEff_refseq_Gene_ID":  # names ANNOVAR/VEP also report are real names (CAND1.11)
                            self.non_snpeff.update(extract_refseq_gene_ids_fixed(sub.split(":")[0]))
        self.annoq_text = "\n".join("\t".join(row[c] or "" for c in GENE_COLS) for row in annoq)

    def parsing_origin(self, raw):
        """Evidence that a raw ID is a split piece or a dot-stripped form of a full AnnoQ name.

        A piece the fixed extractor itself emits from that token (e.g. MPPED1 from the SnpEff
        intergenic pair SCUBE1-MPPED1) is a correct split, not an artifact."""
        for tok in sorted(self.tokens):
            pieces = tok.split("-")
            if raw in extract_refseq_gene_ids_fixed(tok):
                continue
            if len(pieces) > 1 and raw in pieces and raw != tok:
                return f"piece of '{tok}'"
            if "." in tok and raw == tok.replace(".", ""):
                return f"'{tok}' with the dot removed"
            if len(pieces) > 1 and raw in [p.replace(".", "") for p in pieces] and raw not in pieces:
                return f"piece of '{tok}' with the dot removed"
        return ""

    def in_annoq(self, raw):
        return re.search(rf"(?<![A-Za-z0-9]){re.escape(raw)}(?![A-Za-z0-9])", self.annoq_text) is not None

    def harmonize(self, raw, allow_alias=True):
        m = re.search(r"HGNC=(\d+)", raw)
        if m:
            h = f"HGNC:{m.group(1)}"
            r = self.hgnc.get(h)
            return h, (r["symbol"] if r else raw), (r["locus_group"] if r else "not in HGNC"), "hgnc_id"
        if re.fullmatch(r"ENSG\d+(\.\d+)?", raw, re.I):
            h = self.by_ens.get(raw.upper().split(".")[0])
            return (h, self.code[h]["symbol"], "protein-coding gene", "ensembl_gene_id") if h else \
                (f"raw:{raw}", raw, "ENSG not in coding reference", "")
        strip_ok = raw not in self.non_snpeff  # SnpEff duplicate-name versioning only
        for cand, mt in ((raw, "symbol"), (re.sub(r"\.\d+$", "", raw) if strip_ok else raw, "symbol_version_stripped")):
            r = self.sym.get(cand.upper())
            if r:
                return r["hgnc_id"], r["symbol"], r["locus_group"], mt
        if allow_alias and not self.parsing_origin(raw):
            for col, table in (("prev_symbol", self.prev), ("alias_symbol", self.alias)):
                hits = table.get(raw.upper(), set())
                if len(hits) == 1:
                    h = next(iter(hits))
                    return h, self.code[h]["symbol"], "protein-coding gene", col
                if len(hits) > 1:
                    break
        return f"raw:{raw}", raw, "unresolved", ""

    def gene_table(self, raws):
        out = {}
        for raw in raws:
            key, sym, lg, mt = self.harmonize(raw)
            g = out.setdefault(key, {"symbol": sym, "locus_group": lg, "raw_ids": [], "match_types": set()})
            g["raw_ids"].append(raw)
            if mt:
                g["match_types"].add(mt)
        return out

    def label(self, key, *tables):
        for t in tables:
            if key in t:
                return t[key]["symbol"]
        r = self.hgnc.get(key)
        return r["symbol"] if r else key


def panther_set(raws):
    res = json.loads((CACHE_DIR / f"{cache_key(raws)}.json").read_text(encoding="utf-8"))["response"]["results"]
    terms = res["result"] if isinstance(res["result"], list) else [res["result"]]
    keys = set()
    for t in terms:
        for p in str((t.get("input_list") or {}).get("mapped_panther_ids", "")).split(","):
            if p.strip():
                m = re.search(r"HGNC=(\d+)", p)
                keys.add(f"HGNC:{m.group(1)}" if m else f"panther:{p.strip()}")
    mapped = {x.strip() for x in str(res["input_list"].get("mapped_ids", "")).split(",") if x.strip()}
    return keys, mapped
