"""Closest-gene columns: null-control AnnoQ re-fetch and PANTHER runs of the four affected arms.

  python s28_closest_gene.py fetch      re-fetch the null-control AnnoQ download with the two closest-gene fields
                                  -> outputs/step3/nulls_annoq_closest.tsv (same ids, id expansion and TSV handling as
                                  s3_null_sets.annotate; 12,500-id batches, halved on gateway timeout)
  python s28_closest_gene.py verify     standard columns of the re-fetch vs outputs/step3/nulls_annoq.tsv, cell by cell;
                                  exit 1 on any mismatch
  python s28_closest_gene.py step1      observed step1 outputs regenerated from outputs/step1/observed_annoq.tsv
  python s28_closest_gene.py panther    the four affected arms x 300 null sets (+ observed); sequential,
                                  one attempt per call, never widened; stops at the first failed call
  python s28_closest_gene.py e2b        E2 part B, same seeds, same rule (one attempt per call, never widened)
"""
import asyncio
import datetime
import json
import os
import sys
import time
from io import StringIO

import httpx
import pandas as pd

import common
from common import OUT, annoq, log, read_annoq_tsv

S3 = OUT / "step3"
NEW_TSV = S3 / "nulls_annoq_closest.tsv"
CLOSEST = ["ANNOVAR_ensembl_Closest_gene", "ANNOVAR_refseq_Closest_gene"]
AFFECTED = ["ANNOVAR_ensembl_Gene_ID", "ANNOVAR_refseq_Gene_ID", "union", "union_no_enhancer"]
BATCH = 12_500  # the standard download's effective batches were 12,500 / 12,500 / 25,000 / 6,172 after gateway 504s at 50,000 and 25,000


def now():
    return datetime.datetime.now().astimezone().isoformat(timespec="seconds")


def control_ids():
    sets = json.loads((S3 / "null_sets.json").read_text(encoding="utf-8"))["sets"]
    ids = sorted({c for s in sets for c in s.values()})
    out = []
    for c in ids:  # as s3_null_sets.annotate
        parts = c.split(":")
        chrom = parts[0].removeprefix("chr")
        out.append(f"{chrom}:{parts[1]}{parts[2]}>{parts[3]}" if len(parts) == 4 else f"{chrom}:{parts[1]}")
    return ids, out


def fetch():
    base_fields = annoq._get_query_fields()
    annoq._get_query_fields = lambda: base_fields + CLOSEST
    ids, annoq_ids = control_ids()
    expanded = annoq._expand_ids_for_annoq(annoq_ids)
    batches = annoq._chunk_items(expanded, BATCH)
    api, dl = os.environ["ANNOTATION_API_V2"], os.environ["ANNOTATION_DOWNLOAD_V2"]
    dfs, events = [], []

    async def one(client, batch, label):
        gql = annoq.generate_gql_download_query("download_SNPs_by_IDs", {"ids": batch})
        for attempt in range(1, 4):
            t0, started = time.time(), now()
            try:
                r = await client.post(api, json={"query": gql}, headers={"Content-Type": "application/json"})
                r.raise_for_status()
                url = dl + r.json()["data"]["download"]
                d = await client.get(url)
                d.raise_for_status()
                dfs.append(pd.read_csv(StringIO(d.text), sep="\t", header=0))
                events.append(f"batch {label} ({len(batch)} ids): POST {started}, attempt {attempt}, "
                              f"{len(dfs[-1])} rows, {time.time() - t0:.0f} s; GET {url}")
                print(events[-1], flush=True)
                return
            except (httpx.HTTPError, KeyError, ValueError) as exc:
                events.append(f"batch {label} ({len(batch)} ids): POST {started}, attempt {attempt} failed after "
                              f"{time.time() - t0:.0f} s: {type(exc).__name__} {exc}")
                print(events[-1], flush=True)
                timeout_like = isinstance(exc, httpx.TimeoutException) or (
                    isinstance(exc, httpx.HTTPStatusError) and exc.response.status_code == 504)
                if timeout_like and len(batch) > 5000:
                    half = len(batch) // 2
                    await asyncio.sleep(30)
                    await one(client, batch[:half], f"{label}a")
                    await one(client, batch[half:], f"{label}b")
                    return
                if attempt == 3:
                    raise
                await asyncio.sleep(60 * attempt)

    async def run():
        async with httpx.AsyncClient(verify=False, timeout=600.0) as client:
            for i, b in enumerate(batches, start=1):
                await one(client, b, f"{i}/{len(batches)}")

    started = now()
    asyncio.run(run())
    merged = pd.concat(dfs, ignore_index=True)
    merged.replace(".", "", inplace=True)
    merged.to_csv(NEW_TSV, sep="\t", index=False)
    (S3 / "nulls_query_fields_closest.json").write_text(json.dumps(base_fields + CLOSEST), encoding="utf-8")
    log("Closest-gene columns: null-control AnnoQ re-fetch", [
        f"started {started}; POST {api} download_SNPs_by_IDs, fields = SNPWay fields + {', '.join(CLOSEST)} "
        f"(outputs/step3/nulls_query_fields_closest.json); TSV via {dl}<path>",
        f"{len(ids)} unique controls, {len(expanded)} ids, nominal {len(batches)} batches of <= {BATCH}; "
        f"{len(merged)} rows; columns: {', '.join(merged.columns)}", *events,
        f"saved outputs/step3/nulls_annoq_closest.tsv (\".\" -> \"\" as the backend); no PANTHER call"])
    print(len(merged), "rows;", list(merged.columns))


def verify():
    old = read_annoq_tsv(S3 / "nulls_annoq.tsv")
    new = pd.read_csv(NEW_TSV, sep="\t", dtype=str, keep_default_na=False)
    std = list(old.columns)
    problems = []
    if not set(std) <= set(new.columns):
        problems.append(f"standard columns missing from the re-fetch: {sorted(set(std) - set(new.columns))}")
    closest = [c for c in new.columns if c not in std]
    if len(new) != len(old):
        problems.append(f"row count {len(new)} vs nulls_annoq.tsv {len(old)}")
    same_order = not problems and new[std].equals(old)
    if not problems and not same_order:
        a = new[std].sort_values(std).reset_index(drop=True)
        b = old.sort_values(std).reset_index(drop=True)
        if not a.equals(b):
            diff = (a != b).any(axis=1)
            problems.append(f"{int(diff.sum())} rows differ after sorting; first: {a[diff].head(3).to_dict('records')} "
                            f"vs {b[diff].head(3).to_dict('records')}")
    # closest-gene coverage: filled exactly where the same model's genic cell is empty?
    cov = {}
    if not problems:
        for c in closest:
            genic = "ANNOVAR_ensembl_Gene_ID" if "ensembl" in c else "ANNOVAR_refseq_Gene_ID"
            g_empty, c_full = new[genic].str.strip() == "", new[c].str.strip() != ""
            cov[c] = {"non_empty": int(c_full.sum()), "genic_empty": int(g_empty.sum()),
                      "non_empty_where_genic_non_empty": int((c_full & ~g_empty).sum()),
                      "empty_where_genic_empty": int((~c_full & g_empty).sum()),
                      "NONE_cells": int(new[c].str.contains("NONE").sum())}
    lines = [f"re-fetch {len(new)} rows x {len(new.columns)} columns; nulls_annoq.tsv {len(old)} rows x {len(std)} columns",
             f"closest-gene columns in the download header: {closest}"]
    if problems:
        lines += ["MISMATCH, stopping: " + p for p in problems]
    else:
        lines.append(f"standard columns ({len(std)}) identical to nulls_annoq.tsv cell by cell for all {len(old)} rows "
                     f"({'same row order' if same_order else 'same rows, different order'})")
        lines += [f"{c}: {v}" for c, v in cov.items()]
    log("Closest-gene columns: re-fetch vs nulls_annoq.tsv (no network)", lines)
    print("\n".join(lines))
    sys.exit(1 if problems else 0)


def step1():
    """Observed step1 outputs from a saved AnnoQ TSV (s1_observed --from-saved, s1b, s1c), without s1_observed's log line."""
    import contextlib
    import io
    import s1_observed
    import s1b_reference_match
    import s1c_plot_genes_per_snp
    s1_observed.log = lambda *a, **k: None
    sys.argv = [sys.argv[0], "--from-saved"]
    with contextlib.redirect_stdout(io.StringIO()):
        s1_observed.main()
        s1b_reference_match.main()
        s1c_plot_genes_per_snp.main()
    print("step1 regenerated from", OUT / "step1" / "observed_annoq.tsv")


def _strict_client():
    """One attempt per PANTHER call and no widening: a failed call stops the run for review."""
    import panther_client as pc
    if pc.WIDEN_FLAG.exists():
        sys.exit(f"{pc.WIDEN_FLAG} exists; stopping")
    pc.MAX_ATTEMPTS = 1
    pc._widen = lambda reason: None
    return pc


def panther():
    pc = _strict_client()
    import s4_panther_runs as s4
    obs, nulls = s4.observed_lists(), s4.null_genes()
    progress = OUT / "step4" / "closest_gene_progress.jsonl"
    c0, t_start = pc.true_call_count(), time.time()
    for arm in AFFECTED:
        rec = s4.run_one(arm, "observed", obs[arm])
        print(f"{arm} observed: from cache {rec['from_cache']}", flush=True)
        for k, genes in enumerate(nulls[arm]):
            if (s4.PANTHER_DIR / arm / f"set_{k:03d}.json").exists():
                continue
            started, t = now(), time.time()
            try:
                rec = s4.run_one(arm, f"set_{k:03d}", genes)
            except RuntimeError as exc:
                msg = (f"STOPPED at {arm}/set_{k:03d} (call {started}, {time.time() - t:.1f} s): {exc}; "
                       f"not retried, not widened; TRUE PANTHER CALL COUNT {pc.true_call_count()}")
                log("Closest-gene columns: PANTHER null run paused", [msg])
                print(msg, flush=True)
                sys.exit(2)
            with progress.open("a", encoding="utf-8") as fh:
                fh.write(json.dumps({"time": started, "arm": arm, "set": k, "s": round(time.time() - t, 2),
                                     "from_cache": rec["from_cache"], "n_genes": len(genes)}) + "\n")
        print(f"{arm} done; calls this run {pc.true_call_count() - c0}; {(time.time() - t_start) / 60:.1f} min", flush=True)
    log("Closest-gene columns: PANTHER null run complete (4 affected arms x 300 sets)", [
        f"calls this run {pc.true_call_count() - c0}, sequential, one attempt each, never widened; "
        f"{(time.time() - t_start) / 60:.1f} min; per-call log outputs/step4/closest_gene_progress.jsonl",
        f"TRUE PANTHER CALL COUNT (project): {pc.true_call_count()}"])


def e2b():
    _strict_client()
    import e2_locus_analysis
    e2_locus_analysis.part_a()
    e2_locus_analysis.part_b()


if __name__ == "__main__":
    {"fetch": fetch, "verify": verify, "step1": step1, "panther": panther, "e2b": e2b}[sys.argv[1]]()
