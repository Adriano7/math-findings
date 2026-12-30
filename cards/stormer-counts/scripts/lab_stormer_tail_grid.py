#!/usr/bin/env python3
"""Largest smooth twins against the far tail of the pair model on a grid (measurement).

For the blind test MDs/30-insights/observations/stormer-tail-grid.md (predictions in 1caab8e, written
before this script). Inputs:
- MDs/40-agents/lab/stormer-records-order-statistics/msvw-all200twins.txt.gz: all 199-smooth twins n
  (Mulder-Sterner-van Woerden, Zenodo 18234089, complete by their Conjecture 7.1);
- MDs/40-agents/lab/stormer-tail-grid/tail_pred_0.005.json: levels X_m, Lambda_B at 2^60, 2^65, 2^70,
  order-statistic quantiles and the null distributions of the statistics.

Every twin is verified by trial division (largest_prime from scripts/lab_stormer_records.py, a clean
script). Checks: counts for k = 20..36 against OEIS A002071, counts below 10^10 against the sieve.
Writes one JSON with the per-k counts, the statistics with p-values from the nested Poisson null and the
criteria of the entry.

Usage: lab_stormer_tail_grid.py OUT.json
"""

import argparse
import bisect
import gzip
import json
import math
from pathlib import Path

from lab_stormer_records import A002071, PRIMES, largest_prime

LAB = Path(__file__).resolve().parent.parent / "MDs/40-agents/lab"
TEST_MS = ("3", "10", "30")
FIXED = ("60", "65", "70")
MAIN = (25, 35, 46)
JS = ("2", "3", "5", "10")


def p_upper(stat, obs):
    """P(stat >= obs) under the null, from its quantile table (resolution 0.0005)."""
    qs = stat["quantiles"]
    if obs <= qs[0][1]:
        return 1.0
    if obs > qs[-1][1]:
        return 0.0
    for (q0, v0), (q1, v1) in zip(qs, qs[1:]):
        if v0 <= obs <= v1:
            f = (obs - v0) / (v1 - v0) if v1 > v0 else 0.0
            return 1 - (q0 + f * (q1 - q0))
    return 0.0


def quantile(stat, q):
    return next(v for qq, v in stat["quantiles"] if abs(qq - q) < 1e-9)


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("out", type=Path)
    args = ap.parse_args()
    pred = json.loads((LAB / "stormer-tail-grid/tail_pred_0.005.json").read_text())
    msvw = [int(v) for v in gzip.open(LAB / "stormer-records-order-statistics/msvw-all200twins.txt.gz", "rt").read().split()]
    assert len(set(msvw)) == len(msvw)
    pmax = {}
    for n in msvw:
        a, b = largest_prime(n), largest_prime(n + 1)
        assert a is not None and b is not None and max(a, b) <= 199, n
        pmax[n] = max(a, b)
    sieve = json.loads((LAB / "stormer-counts/stormer_pred.sieve.json").read_text())
    out = {"inputs": {"msvw": len(msvw)}, "a002071_check": {}, "sieve_below_1e10_check": {}}
    for k, v in A002071.items():
        out["a002071_check"][str(k)] = [sum(1 for n in msvw if pmax[n] <= PRIMES[k - 1]), v]
    for k in range(25, 47):
        out["sieve_below_1e10_check"][str(k)] = [sum(1 for n in msvw if n < 10 ** 10 and pmax[n] <= PRIMES[k - 1]), sieve[str(k)]]
    out["checks_pass"] = all(a == b for a, b in out["a002071_check"].values()) and \
        all(a == b for a, b in out["sieve_below_1e10_check"].values())

    per_k = []
    for row in pred["per_k"]:
        k, B = row["k"], row["B"]
        lg = sorted(math.log2(n) for n in msvw if pmax[n] <= B)
        above = lambda x: len(lg) - bisect.bisect_right(lg, x)
        # independent count by integer comparison, guards the float log2 against off-by-one at a level
        ints = [n for n in msvw if pmax[n] <= B]
        for m, x in row["levels_log2"].items():
            assert above(x) == sum(1 for n in ints if n > 2 ** x), (k, m)
        counts = {m: above(x) for m, x in row["levels_log2"].items()}
        fixed = {T: above(float(T)) for T in FIXED}
        top = lg[::-1]
        order = {j: {"log2": top[int(j) - 1], "q05_q50_q95": row["order_quantiles_log2"][j]} for j in ("1",) + JS + ("30",)}
        per_k.append({"k": k, "B": B, "count": len(lg), "counts_above_levels": counts,
                      "ratio_above_levels": {m: counts[m] / float(m) for m in counts},
                      "counts_above_fixed": fixed,
                      "ratio_fixed": {T: fixed[T] / row["lambda_fixed"][T] for T in FIXED},
                      "lambda_fixed": row["lambda_fixed"], "order": order})
    out["per_k"] = per_k

    null = pred["null"]
    band = pred["poisson_band_95"]
    cells = [(r["k"], m, r["counts_above_levels"][m]) for r in per_k for m in TEST_MS]
    stats = {
        "R_pool": sum(c for _, _, c in cells) / sum(float(m) for _, m, _ in cells),
        "R_all": sum(c / float(m) for _, m, c in cells) / len(cells),
        "frac_in_band": sum(band[m][0] <= c <= band[m][1] for _, m, c in cells) / len(cells),
    }
    for m in TEST_MS:
        stats[f"R_{m}"] = sum(r["ratio_above_levels"][m] for r in per_k) / len(per_k)
    for T in FIXED:
        ks = pred["fixed_ks"][T]
        stats[f"R_fixed_{T}"] = sum(r["ratio_fixed"][T] for r in per_k if r["k"] in ks) / len(ks)
    out["stats"] = {key: {"obs": v, "p_upper": p_upper(null[key], v), "null_mean": null[key]["mean"],
                          "null_q025": quantile(null[key], 0.025), "null_q975": quantile(null[key], 0.975)}
                    for key, v in stats.items()}
    out["cells_outside_band"] = [[k, m, c] for k, m, c in cells if not band[m][0] <= c <= band[m][1]]

    rp = stats["R_pool"]
    lo, hi, q99 = quantile(null["R_pool"], 0.025), quantile(null["R_pool"], 0.975), quantile(null["R_pool"], 0.99)
    h0 = lo <= rp <= hi and stats["frac_in_band"] >= 0.8
    h1 = rp >= q99
    main_rows = [r for r in per_k if r["k"] in MAIN]
    c5_in = c5_above = 0
    for r in main_rows:
        for j in JS:
            v = r["order"][j]["log2"]
            q05, q50, q95 = r["order"][j]["q05_q50_q95"]
            c5_in += q05 <= v <= q95
            c5_above += v > q50
    out["criteria"] = {"c1_R_pool": rp, "c1_H0_interval": [lo, hi], "c1_H1_threshold": q99,
                       "c1_frac_in_band": stats["frac_in_band"],
                       "verdict": "H0" if h0 else "H1" if h1 else "inconclusive",
                       "c5_inside": c5_in, "c5_above_median": c5_above}
    args.out.write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
