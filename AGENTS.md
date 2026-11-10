# AGENTS.md

Notes for people and coding agents running or changing this repository. Each statement is checked against the
code here; file references say where.

## What this repository is

The analysis code and inputs behind the calibration and use-case results of the SNPWay paper (citation to be
added on publication). It is a companion to SNPWay itself (https://github.com/USCbiostats/SNPWay_Workflow,
https://snpway.annoq.org): gene mapping uses unmodified copies of the SNPWay backend modules in
`vendor/snpway_port/`, so gene lists match the tool.

Repository: https://github.com/USCbiostats/SNPWay_calibration

## Environment

- Python 3.11; `pip install -r requirements.txt`.
- Run scripts from the repository root, e.g. `python scripts/s1_observed.py`. `scripts/common.py` sets the
  paths and puts `vendor/` on `sys.path`.
- Everything a script writes goes under `outputs/`, which is git-ignored (as are `tools/` and `external/`).
  `common.log` appends a record of each step to `outputs/run_log.md`.
- AnnoQ endpoints default to `https://api-v2.annoq.org/graphql` and `/download` (`ANNOTATION_API_V2`,
  `ANNOTATION_DOWNLOAD_V2`; set in `common.py` unless already in the environment).

## Two kinds of scripts

**Scripts that call live services** (by subcommand where a script has several):

| Script | Service |
|---|---|
| `s1_observed.py` (without `--from-saved`), `s3_null_sets.py annotate`, `s25_observed_closest_fetch.py`, `s28_closest_gene.py fetch` | AnnoQ |
| `s4_panther_runs.py observed-fixed`, `smoke`, `full`, `raw-vs-harmonized`; `s28_closest_gene.py panther`, `e2b`; `e2_locus_analysis.py B`; `e3_gprofiler.py panther`; `e4_followup_panther.py run`; `s12a_panther_inputs.py` | PANTHER |
| `e3_gprofiler.py gprofiler` | g:Profiler |
| `e4_inputs.py`, `e4d_scz_input.py` | NHGRI-EBI GWAS Catalog |
| `e4_run.py`, `e4d_scz_run.py` | AnnoQ and PANTHER through the SNPWay backend (`e4d_scz_run.py` also PANTHER GO BP through `panther_client.py`) |
| `ref26_s4_genes.py` | PLOS Genetics, only when `external/journal.pgen.1011543.s004.xlsx` is absent |

**Offline scripts** read earlier outputs (and the PANTHER cache) and fail when those are missing:
`s1b_reference_match`, `s1c_plot_genes_per_snp`, `s2_vsampler` (`input`, `summarize`, `gate`; `run` starts
vSampler locally), `s3_null_sets build`, `s4_panther_runs nullgenes`, `s5_aggregate`, `s9_null_genes_per_snp`,
`s19_make_supp_table_vsampler`, `s21_section32_numbers`, `s22_section32_figures`, `s31_table3`,
`e2_locus_analysis A`, `e3_containment`, `e3_gprofiler report`, `e4b_breast_input`, `e4_followup_panther report`,
`e4_report`, `e4d_scz_report`, `s12_2024_vs_current_panther_genes`, and `s28_closest_gene verify` and `step1`.
`common`, `panther_client`, `run_lists` and `s8_gene_list_reconciliation` are imported helpers.

## PANTHER calls

- `panther_client.py` (`overrep`, `geneinfo`) sends PANTHER calls one at a time: each request waits for the
  previous response, with no fixed delay, widening to 5 s for the rest of the run after an HTTP 429 or 5xx
  (`outputs/step4/cache/_widened_to_5s.txt`).
- Every response is cached in `outputs/step4/cache/`, keyed by the sorted gene list and settings; a cached list
  makes no call. Every HTTP request is appended to `outputs/step4/cache/_calls.jsonl`.
- Keep that behavior. No parallel PANTHER calls: no threads, async fan-out, or two PANTHER-calling scripts at once.
  Never bypass, edit or clear the cache. New PANTHER calls go through `panther_client.py`.
- Several scripts set `MAX_ATTEMPTS = 1` and disable widening so that a failed call stops the run
  (`e3_gprofiler.py`, `e4_followup_panther.py`, `e4d_scz_run.py`, `s28_closest_gene.py`). Keep that too.
- Exception: the pathway runs in `e4_run.py` and `e4d_scz_run.py` go through the SNPWay backend's own PANTHER
  request. The wrapper in `e4_run.py` (also used by `e4d_scz_run.py`) logs each in `_calls.jsonl`, and the lists run
  one after another, but these responses are not cached, so rerunning those scripts calls PANTHER again.
- g:Profiler and GWAS Catalog responses are saved under `outputs/e3/raw/`, `outputs/e4/raw/` and
  `outputs/e4/scz/raw/` but not reused: rerunning those steps calls the service again. AnnoQ downloads are saved
  as TSVs (`outputs/step1/observed_annoq.tsv`, `outputs/step3/nulls_annoq.tsv`); `s1_observed.py --from-saved` and
  `s28_closest_gene.py step1` re-parse the saved TSV.

## External setup

- **`s2_vsampler.py run`:** Java 8, the vSampler 1.0.2 jar and the 1000 Genomes Phase 3 EUR panel (`EUR.gz`
  with `EUR.gz.vanno`, `EUR.gz.vanno.vi` and `EUR.maf.idx` beside it). Set `VSAMPLER_JAVA` (default `java`),
  `VSAMPLER_JAR` (default `tools/VariantSampler-1.0.2.jar`) and `VSAMPLER_PANEL` (default `tools/panel/EUR.gz`).
  Sizes and SHA-256 checksums of the jar and panel files are in `vsampler/vsampler_parameters.json` and
  Supplementary Table S1. `s2_vsampler.py` does not check them; check them before running.
- **`e4_run.py`, `e4d_scz_run.py`:** a checkout of https://github.com/USCbiostats/SNPWay_Workflow at commit
  1bfdada420238fb145a07cbbab1abbebe503a618, with `SNPWAY_BACKEND` set to its `backend/` folder (default
  `external/SNPWay_Workflow/backend`) and that folder's `requirements.txt` installed in the same environment.
- **Source tables that are not downloaded by the scripts** (URLs in each script):
  - `e4b_breast_input.py` reads `outputs/e4/raw/nature24284_esm/MOESM4_ESM.xlsx`.
  - `e4d_scz_input.py` reads `outputs/e4/scz/raw/MOESM11_ESM.zip` and the extracted
    `outputs/e4/scz/raw/moesm11/2020-08-14908C-s11/Supplementary Table 3.xls`.
- **`ref26_s4_genes.py`** downloads S4 Table of ref 26 to `external/` if absent and stops on a SHA-256 mismatch.

## Where to find what

- Which script produces each table and figure, and where its output lands: the README table "Paper items and the
  scripts that produce them".
- Run order, including the step done outside the scripts (the closest-gene downloads copied to the standard input
  paths): the README section "Order of execution".
- Fixed seeds: vSampler `-S 20261027` (`SEED` in `s2_vsampler.py`); locus-collapse replicates 20261028 to
  20261032 (`SEEDS` in `e2_locus_analysis.py`).

## Cautions

- A complete rerun from an empty `outputs/` folder has not been tested.
- Results depend on the live AnnoQ and PANTHER releases and can differ between data releases.
- Do not commit anything under `outputs/` (including `outputs/step4/cache/` and `outputs/run_log.md`), `tools/` or
  `external/`, and no cached API responses or downloaded source tables.
- Table 4 and Figure 1 are not produced by code (Table 4 comes from a documentation review, Figure 1 is drawn by
  hand).
- In the README, script docstrings and this file: no internal notes, no download dates, no em dashes.
