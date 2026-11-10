"""PANTHER responses read by the comparison with the original analysis (s12) that no other script requests.

  python s12a_panther_inputs.py   three calls, sequential, through panther_client (cache, pacing, call log):
    1. overrepresentation (PANTHER pathways, Fisher, FDR: the settings of every other run) for the gene list of the
       original analysis, inputs/comparison/snpway_2024_gene_list.txt
    2. gene information (POST https://pantherdb.org/services/oai/pantherdb/geneinfo, organism 9606) for the current
       union list, outputs/step1/observed_arm_gene_lists.json
    3. gene information for B5, DRB1 and DQA1: the identifiers of the original list that PANTHER maps, that the
       current union lacks and that harmonization leaves unresolved (s12 candidates for STT3A)
Lists already in the cache make no call.
"""
from common import log
from panther_client import geneinfo, overrep, true_call_count
from run_lists import run_lists

UNRESOLVED_2024 = ["B5", "DRB1", "DQA1"]


def main():
    lists = run_lists()
    before = true_call_count()
    _, cached_o = overrep(lists["original_2024"], "comparison/original_list")
    _, cached_g = geneinfo(lists["current"], "comparison/geneinfo_current_union")
    _, cached_u = geneinfo(UNRESOLVED_2024, "comparison/geneinfo_stt3a_candidates")
    lines = [f"overrep, original analysis list ({len(lists['original_2024'])} IDs): from cache {cached_o}",
             f"geneinfo, current union ({len(lists['current'])} IDs): from cache {cached_g}",
             f"geneinfo, {', '.join(UNRESOLVED_2024)}: from cache {cached_u}",
             f"PANTHER calls this step: {true_call_count() - before}"]
    log("PANTHER inputs of the comparison with the original analysis", lines)
    print("\n".join(lines))


if __name__ == "__main__":
    main()
