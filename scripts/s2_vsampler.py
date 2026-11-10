"""Step 2: vSampler matched controls (local).

  python s2_vsampler.py input            write outputs/step2/observed.coordOnly.tsv from the input CSV
  python s2_vsampler.py run              run Sampler with the parameters below (needs EUR.gz + index)
  python s2_vsampler.py summarize        matching summary for the Step 2 gate

Flag notes from `Sampler --help` (jar self-reports Version:1.1-SNAPSHOT):
  -MD takes D1..D10 (D5 = +/-0.05 MAF). -DD, -GD, -LDD take integers (absolute deviations,
  default -1 = off). -GD needs -GP (KB100..KB1000) or -GLD (LD1..LD9) to define gene density;
  -LDD needs -LDB (LD1..LD9) to define LD buddies.
"""
import csv
import json
import os
import statistics
import subprocess
import sys
from pathlib import Path

from common import INPUT_CSV, OUT, ROOT, log

S2 = OUT / "step2"
# Java 8 runtime, vSampler jar and 1000 Genomes EUR panel are not distributed (see README, "Not included").
JAVA8 = os.environ.get("VSAMPLER_JAVA", "java")
JAR = Path(os.environ.get("VSAMPLER_JAR", ROOT / "tools" / "VariantSampler-1.0.2.jar"))
PANEL = Path(os.environ.get("VSAMPLER_PANEL", ROOT / "tools" / "panel" / "EUR.gz"))
QUERY = S2 / "observed.coordOnly.tsv"
OUT_DIR = S2 / "vsampler_out"
SEED = 20261027
ORIGINAL_ONLY = {"rs10159108": "1:22583066", "rs10062538": "5:39612157", "rs6904092": "6:105962625",
                 "rs62489410": "7:129632840", "rs11067228": "12:115094260"}
N_CONTROLS = 300

# vSampler web-server default deviations; r2 > 0.5 cutoffs per SNPsnap (Pers et al. 2015).
PARAMS = {
    "-MD": "D5",
    "-DD": "5000",  # DTCT deviation, bp (web server default)
    "-GD": "5",     # gene density deviation, count (web server default)
    "-GLD": "LD5",  # gene-density loci defined at r2 > 0.5 (SNPsnap precedent)
    "-LDD": "50",   # LD-buddy count deviation (web server default)
    "-LDB": "LD5",  # LD buddies defined at r2 > 0.5 (SNPsnap precedent)
    "-VFS": "true", # variant-type-specific sampling (SNPs for SNPs); jar default, set explicitly
}


def write_input():
    rows = list(csv.DictReader(INPUT_CSV.read_text(encoding="utf-8-sig").splitlines()))
    pairs = sorted({(r["chr"].strip().removeprefix("chr"), int(r["pos"])) for r in rows},
                   key=lambda p: (int(p[0]) if p[0].isdigit() else 99, p[1]))
    S2.mkdir(parents=True, exist_ok=True)
    with QUERY.open("w", newline="\n", encoding="ascii") as fh:
        for c, p in pairs:
            fh.write(f"{c}\t{p}\n")
    print(f"{len(pairs)} unique chr/pos pairs -> {QUERY}")


def run():
    missing = [k for k, v in PARAMS.items() if v is None]
    if missing:
        sys.exit(f"Refusing to run: parameters not set {missing}.")
    # VariantSampler-1.0.2.jar reads a VarNote database: <db>.gz + <db>.gz.vanno + <db>.gz.vanno.vi,
    # plus <db>.maf.idx (index/IndexMaf.java)
    needed = [PANEL, PANEL.parent / "EUR.gz.vanno", PANEL.parent / "EUR.gz.vanno.vi", PANEL.parent / "EUR.maf.idx"]
    if not all(p.exists() for p in needed):
        sys.exit(f"Reference panel files missing: {[p.name for p in needed if not p.exists()]}")
    cmd = [str(JAVA8), "-Xms2g", "-Xmx8g", "-jar", str(JAR), "Sampler", "-Q:coordOnly", str(QUERY),
           "-D", str(PANEL), "-O", str(OUT_DIR), "-SN", str(N_CONTROLS)]
    for k, v in PARAMS.items():
        cmd += [k, v]
    cmd += ["-EI", "true", "-S", str(SEED)]
    log("Step 2: vSampler run", [f"command: {' '.join(cmd)}", f"seed {SEED}"])
    subprocess.run(cmd, check=True)


def summarize():
    path = OUT_DIR / "sampler.out.txt"
    with path.open(encoding="utf-8") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        rows = [line.rstrip("\n").split("\t") for line in fh if line.strip()]
    pools = {r[1]: int(r[0].split(":")[0]) for r in rows}
    distinct = {r[1]: len({c for c in r[3:] if c != "-"}) for r in rows}
    refill = {r[1]: max(0, N_CONTROLS - pools[r[1]]) for r in rows if pools[r[1]] > 0}
    excluded = [l.strip() for l in (OUT_DIR / "input.exclude.txt").open(encoding="utf-8") if l.strip()]
    vals, dvals = list(pools.values()), sorted(distinct.values())
    p5 = dvals[max(0, int(round(0.05 * (len(dvals) - 1))))]  # nearest-rank on sorted values
    summary = {"header_first_cols": header[:4], "n_control_cols": len(header) - 3,
               "query_variants_with_output": len(rows), "input_excluded_not_in_panel": excluded,
               "pool_min": min(vals), "pool_median": statistics.median(vals), "pool_max": max(vals),
               "distinct_controls_min": dvals[0], "distinct_controls_p5": p5,
               "distinct_controls_median": statistics.median(dvals),
               "n_query_lt_50_distinct": sum(d < 50 for d in dvals),
               "query_lt_50_distinct": sorted(((q, d) for q, d in distinct.items() if d < 50), key=lambda x: x[1]),
               "zero_pool": [q for q, v in pools.items() if v == 0],
               "n_pool_lt_300": sum(v < N_CONTROLS for v in vals),
               "vsampler_refill_cells_total": sum(refill.values()),
               "pool_eq_distinct_check": all(min(pools[q], N_CONTROLS) == distinct[q] for q in distinct)}
    (S2 / "matching_summary.json").write_text(json.dumps(summary, indent=1), encoding="utf-8")
    print(json.dumps(summary, indent=1))
    return header, rows, summary, pools, distinct, excluded


def gate_report():
    """outputs/step2/gate_report.md; exits 1 if any listed failure condition is met."""
    header, rows, s, pools, distinct, excluded = summarize()
    snps = list(csv.DictReader(INPUT_CSV.read_text(encoding="utf-8-sig").splitlines()))
    rs_by_pos = {f"{r['chr'].strip().removeprefix('chr')}:{r['pos'].strip()}": r["rsID"].strip() for r in snps}

    def rsid(q):
        c, p = q.split(":")[:2]
        return rs_by_pos.get(f"{c.removeprefix('chr')}:{p}", "?")

    excl_q = [l.split("\t")[1] if "\t" in l else l for l in excluded]
    config = (OUT_DIR / "sampler.config.txt").read_text(encoding="utf-8", errors="replace")
    # Controls may be numbered from 0 or from 1 (VariantSampler-1.0.2 writes control1..controlN);
    # the parser is positional: null set k (0-based) = the (k+1)-th control column.
    controls = [h.lower() for h in header[3:]]
    header_ok = [h.lower() for h in header[:3]] == ["ratio", "query", "annotation"] and len(controls) == N_CONTROLS and \
        any(controls == [f"control{i + base}" for i in range(len(controls))] for base in (0, 1))
    n_bad = len(excl_q) + len(s["zero_pool"])
    fails = []
    if not header_ok:
        fails.append(f"sampler output header does not match the parser: {header[:5]}")
    if n_bad > 20:
        fails.append(f"{n_bad} of 204 variants excluded or with zero controls (> 20)")
    # the 5 S3 variants absent from an earlier version of the input list, reported separately
    maf = {}
    for line in (OUT_DIR / "anno.out.txt").read_text(encoding="utf-8", errors="replace").splitlines():
        f = line.split("\t")
        if f and f[0] == "query" and len(f) > 5:
            maf[f"{f[1]}:{f[2]}"] = f[5]
    excl_set = {q.split(":")[0].removeprefix("chr") + ":" + q.split(":")[1] for q in excl_q}
    five, pause = [], []
    for rs, pos in ORIGINAL_ONLY.items():
        q = pos
        d = distinct.get(q)
        m = maf.get(q)
        status = ("not reported" if m is None else "MAF 0 in panel" if float(m) == 0 else f"MAF {float(m):.4f}")
        is_excl = q in excl_set or d is None
        five.append(f"| {rs} | {q} | {'yes' if is_excl else 'no'} | {d if d is not None else '-'} | "
                    f"{pools.get(q, '-')} | {status} |")
        if is_excl or (d is not None and d < 10):
            pause.append(f"{rs} ({q}): {'excluded' if is_excl else f'{d} distinct controls'}")
    lines = [
        "# Step 2 gate report: vSampler matched controls", "",
        "## The 5 S3 variants absent from an earlier version of the input list", "",
        "| rsID | query | excluded | distinct controls | matched pool | MAF |", "|---|---|---|---|---|---|", *five, "",
        ("- PAUSE: " + "; ".join(pause)) if pause else "- none excluded; all have >= 10 distinct controls", "",
        f"Seed {SEED}; flags: " + " ".join(f"{k} {v}" for k, v in PARAMS.items()) + f" -EI true -SN {N_CONTROLS}", "",
        "## Database identity (sampler.config.txt)", "", "```", config.strip(), "```", "",
        "## Output header", "", f"`{' | '.join(header[:4])} | ... | {header[-1]}` ({len(header) - 3} control columns); "
        f"parser match: **{'yes' if header_ok else 'NO'}**", "",
        "## Query variants", "",
        f"- Input: 204 unique chr/pos; with sampler output: {len(rows)}",
        f"- Excluded by vSampler (input.exclude.txt, not in the EUR panel or not matchable): {len(excl_q)}",
        f"- Zero controls (pool 0): {len(s['zero_pool'])}", "",
        "### Excluded variants (named category: not in EUR reference panel)", "",
        "| rsID | query | input.exclude.txt line |", "|---|---|---|",
        *[f"| {rsid(q)} | {q} | `{l}` |" for q, l in zip(excl_q, excluded)], "",
        *(["### Zero-control variants", "", *[f"- {rsid(q)} ({q})" for q in s["zero_pool"]], ""] if s["zero_pool"] else []),
        "## Distinct controls per query variant", "",
        f"- min {s['distinct_controls_min']}, 5th percentile {s['distinct_controls_p5']}, median {s['distinct_controls_median']}",
        f"- matched pool: min {s['pool_min']}, median {s['pool_median']}, max {s['pool_max']}",
        f"- variants with pool < {N_CONTROLS} (vSampler refill used): {s['n_pool_lt_300']}; refill cells total {s['vsampler_refill_cells_total']}",
        f"- variants with fewer than 50 distinct controls: **{s['n_query_lt_50_distinct']}**", "",
        *(["| rsID | query | distinct controls |", "|---|---|---|",
           *[f"| {rsid(q)} | {q} | {d} |" for q, d in s["query_lt_50_distinct"]], ""] if s["query_lt_50_distinct"] else []),
        "## Failure conditions", "",
        *([f"- FAIL: {f}" for f in fails] or ["- none met (database accepted, header matches, excluded or zero-control variants <= 20)"]),
    ]
    (S2 / "gate_report.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines[:12]))
    print("\n".join(lines[-3:]))
    if fails:
        sys.exit(1)
    if pause:
        sys.exit(5)  # pause: one of these 5 variants excluded or with fewer than 10 distinct controls


if __name__ == "__main__":
    {"input": write_input, "run": run, "summarize": summarize, "gate": gate_report}[sys.argv[1]]()
