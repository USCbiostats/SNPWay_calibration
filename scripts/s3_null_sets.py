"""Step 3: build null sets from vSampler output and annotate all controls with AnnoQ in one pass.

  python s3_null_sets.py build      null_sets.json + null_sets_report.json
  python s3_null_sets.py annotate   nulls_annoq.tsv (backend download_SNPs_by_IDs path, 50000-id batches)

vSampler behaviour (from source, utils/GP.generateRandomArray): when a variant's matched
pool is smaller than -SN, vSampler itself refills the columns by cycling through the pool
(without replacement within each cycle), so control k >= pool repeats an earlier control.
The "ratio" column gives pool:SN. A pool of 0 yields "-" cells.
Null set k = control k of every query variant. Fallbacks counted:
  vsampler_refill  : k >= pool (repeat supplied by vSampler)
  seeded_resample  : "-" cell although pool > 0 (not expected); drawn from the variant's own controls
Variants with pool 0 are dropped and listed.
"""
import asyncio
import json
import random
import sys

import datetime
import os
from io import StringIO

import httpx
import pandas as pd

from common import OUT, annoq, log
from src.query import IdsQuery, InputType

S2, S3 = OUT / "step2", OUT / "step3"
SEED = 20261027


def build():
    path = S2 / "vsampler_out" / "sampler.out.txt"
    with path.open(encoding="utf-8") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        rows = [line.rstrip("\n").split("\t") for line in fh if line.strip()]
    expected = ["ratio", "query", "annotation"]
    if [h.lower() for h in header[:3]] != expected or not header[3].lower().startswith("control"):
        sys.exit(f"Unexpected header, stopping for review: {header[:5]}")
    n = len(header) - 3
    rng = random.Random(SEED)
    sets = [dict() for _ in range(n)]
    dropped, refill, resampled = [], 0, 0
    for r in rows:
        pool = int(r[0].split(":")[0])
        query = r[1]
        controls = r[3:3 + n]
        real = [c for c in controls if c != "-"]
        if pool == 0 or not real:
            dropped.append(query)
            continue
        for k in range(n):
            c = controls[k]
            if c == "-":
                c = rng.choice(real)
                resampled += 1
            elif k >= pool:
                refill += 1
            sets[k][query] = c
    S3.mkdir(parents=True, exist_ok=True)
    (S3 / "null_sets.json").write_text(json.dumps({"seed": SEED, "n_sets": n, "sets": sets}), encoding="utf-8")
    report = {"header": header[:4] + ["..."], "n_sets": n, "query_variants": len(rows),
              "variants_dropped_zero_controls": dropped, "variants_per_set": len(rows) - len(dropped),
              "fallback_vsampler_refill": refill, "fallback_seeded_resample": resampled,
              "unique_control_variants": len({c for s in sets for c in s.values()})}
    (S3 / "null_sets_report.json").write_text(json.dumps(report, indent=1), encoding="utf-8")
    log("Step 3: null sets built", [f"seed {SEED}; {n} sets; {report['variants_per_set']} variants per set; "
                                     f"dropped (zero controls): {dropped or 'none'}; vSampler refill cells {refill}; "
                                     f"seeded resamples {resampled}; unique control variants {report['unique_control_variants']}"])
    print(json.dumps(report, indent=1))


async def ids_query_long_timeout(raw_ids: list[str], timeout_s: float = 600.0, attempts: int = 3):
    """The backend's _get_annoq_df_for_ids_query with a longer HTTP timeout and per-batch retries.

    Same id expansion, 50,000-id batching, GraphQL query text, TSV parsing and "." -> "" replacement
    as the verbatim port; only the client timeout (backend: 60 s) and retries differ. A 50,000-id
    batch exceeded 60 s in our runs.
    """
    expanded = annoq._expand_ids_for_annoq(raw_ids)
    batches = annoq._chunk_items(expanded, annoq.ANNOQ_IDS_BATCH_SIZE)
    dfs, used_sizes = [], []

    async def fetch(client, batch, label):
        """One batch; on gateway timeout (504) or client timeout, halve it (floor 5,000) and retry."""
        gql = annoq.generate_gql_download_query("download_SNPs_by_IDs", {"ids": batch})
        for attempt in range(1, attempts + 1):
            try:
                r = await client.post(os.environ["ANNOTATION_API_V2"], json={"query": gql},
                                      headers={"Content-Type": "application/json"})
                r.raise_for_status()
                url = os.environ["ANNOTATION_DOWNLOAD_V2"] + r.json()["data"]["download"]
                d = await client.get(url)
                d.raise_for_status()
                dfs.append(pd.read_csv(StringIO(d.text), sep="\t", header=0))
                used_sizes.append(len(batch))
                print(f"AnnoQ batch {label} ({len(batch)} ids): {len(dfs[-1])} rows, attempt {attempt}", flush=True)
                return
            except (httpx.HTTPError, KeyError, ValueError) as exc:
                print(f"AnnoQ batch {label} ({len(batch)} ids) attempt {attempt} failed: {type(exc).__name__} {exc}", flush=True)
                timeout_like = isinstance(exc, httpx.TimeoutException) or (
                    isinstance(exc, httpx.HTTPStatusError) and exc.response.status_code == 504)
                if timeout_like and len(batch) > 5000:
                    half = len(batch) // 2
                    await asyncio.sleep(30)
                    await fetch(client, batch[:half], f"{label}a")
                    await fetch(client, batch[half:], f"{label}b")
                    return
                if attempt == attempts:
                    raise
                await asyncio.sleep(60 * attempt)

    async with httpx.AsyncClient(verify=False, timeout=timeout_s) as client:
        for i, batch in enumerate(batches, start=1):
            await fetch(client, batch, f"{i}/{len(batches)}")
    print(f"AnnoQ effective batch sizes: {used_sizes}", flush=True)
    merged = pd.concat(dfs, ignore_index=True)
    merged.replace(".", "", inplace=True)
    return merged


def annotate():
    sets = json.loads((S3 / "null_sets.json").read_text(encoding="utf-8"))["sets"]
    ids = sorted({c for s in sets for c in s.values()})
    annoq_ids = []
    for c in ids:  # chr:pos:ref:alt -> CHR:POS<REF>><ALT>; bare chr:pos left for backend 16-combo expansion
        parts = c.split(":")
        chrom = parts[0].removeprefix("chr")
        annoq_ids.append(f"{chrom}:{parts[1]}{parts[2]}>{parts[3]}" if len(parts) == 4 else f"{chrom}:{parts[1]}")
    started = datetime.datetime.now().astimezone().isoformat(timespec="seconds")
    df = asyncio.run(ids_query_long_timeout(annoq_ids))
    df.to_csv(S3 / "nulls_annoq.tsv", sep="\t", index=False)
    n_expanded = len(annoq._expand_ids_for_annoq(annoq_ids))
    n_batches = -(-n_expanded // annoq.ANNOQ_IDS_BATCH_SIZE)
    msg = (f"{len(ids)} unique controls, {n_expanded} ids sent in {n_batches} batch(es) of "
           f"<= {annoq.ANNOQ_IDS_BATCH_SIZE}, {len(df)} AnnoQ rows")
    log("Step 3: null-control AnnoQ annotation (one pass)", [
        f"query started {started}; POST https://api-v2.annoq.org/graphql download_SNPs_by_IDs (backend batching)",
        msg, f"allele-qualified ids: {sum('>' in i for i in annoq_ids)}; "
             f"bare CHR:POS (16-combo expansion): {sum('>' not in i for i in annoq_ids)}"])
    print(msg)


if __name__ == "__main__":
    {"build": build, "annotate": annotate}[sys.argv[1]]()
