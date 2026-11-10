"""Gene lists for the comparison with the original analysis (s12, s12a, ref26_s4_genes).

original_2024: the complete raw gene-identifier list of the original analysis in ref 26 (inputs/comparison/snpway_2024_gene_list.txt).
current: the union list of the current run (outputs/step1/observed_arm_gene_lists.json).
"""
import json
import re

from common import OUT, ROOT


def original_list():
    text = (ROOT / "inputs" / "comparison" / "snpway_2024_gene_list.txt").read_text(encoding="utf-8-sig")
    return list(dict.fromkeys(t.strip() for t in re.split(r"[,\s]+", text) if t.strip()))


def current_union():
    return json.loads((OUT / "step1" / "observed_arm_gene_lists.json").read_text(encoding="utf-8"))["gene_lists"]["union"]


def run_lists():
    return {"original_2024": original_list(), "current": current_union()}
