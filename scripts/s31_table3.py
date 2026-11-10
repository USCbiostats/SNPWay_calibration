"""Table 3 (calibration) from the pipeline outputs, no API calls. Values are copied verbatim from
outputs/step5/calibration_summary.csv; the display columns are derived from them and checked against an exact
recomputation (Wilson CI from the counts, add-one empirical p = (1 + #null as or more extreme) / 301 from the
per-set PANTHER results).
Writes outputs/step6/table3_calibration.csv.
"""
import csv
import json

from common import OUT, log
from s5_aggregate import position_columns, wilson
from s22_section32_figures import CONFIGS

COLS = ["configuration", "arm", "n_null_sets", "null_sets_with_ge1_sig", "null_rate", "null_rate_wilson_lo",
        "null_rate_wilson_hi", "null_rate_pct_wilson_ci", "observed_n_sig", "observed_n_sig_empirical_p",
        "observed_min_fdr", "observed_min_fdr_empirical_p"]


def load(arm, name):
    return json.loads((OUT / "step4" / "panther" / arm / name).read_text(encoding="utf-8"))


def check(r):
    """Recompute Wilson bounds and both add-one empirical p values; assert they match the summary."""
    k, n = int(r["null_sets_with_ge1_sig"]), int(r["n_null_sets"])
    lo, hi = wilson(k, n)
    assert (round(k / n, 4), round(lo, 4), round(hi, 4)) == \
        (float(r["fwer_rate"]), float(r["wilson_lo"]), float(r["wilson_hi"])), r["arm"]
    sets = [load(r["arm"], f"set_{i:03d}.json") for i in range(n)]
    pos = position_columns(load(r["arm"], "observed.json"), sets)
    for c in ("observed_n_sig_empirical_p", "observed_min_fdr", "observed_min_fdr_empirical_p"):
        assert pos[c] == float(r[c]), (r["arm"], c, pos[c], r[c])
    return lo, hi


def main():
    summary = {r["arm"]: r for r in csv.DictReader((OUT / "step5" / "calibration_summary.csv").open(encoding="utf-8"))}
    rows = []
    for arm, label in CONFIGS:
        r = summary[arm]
        lo, hi = check(r)
        k, n = int(r["null_sets_with_ge1_sig"]), int(r["n_null_sets"])
        rows.append({"configuration": label, "arm": arm, "n_null_sets": r["n_null_sets"],
                     "null_sets_with_ge1_sig": r["null_sets_with_ge1_sig"], "null_rate": r["fwer_rate"],
                     "null_rate_wilson_lo": r["wilson_lo"], "null_rate_wilson_hi": r["wilson_hi"],
                     "null_rate_pct_wilson_ci": f"{100 * k / n:.1f} ({100 * lo:.1f}-{100 * hi:.1f})",
                     "observed_n_sig": r["observed_n_sig"],
                     "observed_n_sig_empirical_p": r["observed_n_sig_empirical_p"],
                     "observed_min_fdr": r["observed_min_fdr"],
                     "observed_min_fdr_empirical_p": r["observed_min_fdr_empirical_p"]})
    path = OUT / "step6" / "table3_calibration.csv"
    with path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLS)
        w.writeheader()
        w.writerows(rows)
    log("Table 3 (calibration)", [f"{path.relative_to(OUT.parent)}: {len(rows)} configurations from "
                                      "outputs/step5/calibration_summary.csv; no API calls",
                                      "null rate = sets with >=1 FDR<0.05 over-representation / 300, Wilson 95% CI; "
                                      "empirical p = (1 + #null as or more extreme) / 301"])
    for row in rows:
        print(" | ".join(row[c] for c in COLS))


if __name__ == "__main__":
    main()
