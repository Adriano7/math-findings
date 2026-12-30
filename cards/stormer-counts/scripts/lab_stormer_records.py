#!/usr/bin/env python3
"""Largest smooth twins against Poisson order statistics of the S_pair tail (measurement).

For the blind test MDs/30-insights/observations/stormer-records-order-statistics.md (predictions in
4a9eae2, written before this script). Inputs, all in MDs/40-agents/lab/stormer-records-order-statistics/:
- najman-oddsort.txt.gz: odd x with x^2 - 1 97-smooth (Luca-Najman, proven complete); n = (x - 1) / 2;
- msvw-all200twins.txt.gz: all 199-smooth twins n (Mulder-Sterner-van Woerden, Zenodo 18234089,
  complete by their Conjecture 7.1);
- chm150-full.json.gz: CHM with base 150 (lower bound, criterion 6 only);
- records_pred.json: the grid Lambda_B(X) and the predicted levels and quantiles.

Every twin is verified by trial division. Writes one JSON with the per-k counts above the levels
X_m, the Lambda values of the top 30 twins, gap statistics and the criteria.

Usage: lab_stormer_records.py OUT.json
"""

import argparse
import gzip
import json
import math
from pathlib import Path

LAB = Path(__file__).resolve().parent.parent / "MDs/40-agents/lab/stormer-records-order-statistics"
PRIMES = [p for p in range(2, 300) if all(p % q for q in range(2, int(p ** 0.5) + 1))]
A002071 = {20: 4839, 21: 6040, 22: 7441, 23: 9179, 24: 11134, 25: 13374, 26: 16167, 27: 19507, 28: 23367,
           29: 27949, 30: 33233, 31: 39283, 32: 46166, 33: 54150, 34: 63428, 35: 74007, 36: 86125}
MAIN = (25, 35, 46)
LEVELS = ("1", "3", "10", "30", "100", "300", "1000")
JS = ("2", "3", "5", "10")


def largest_prime(n):
    """Largest prime factor of n if n is 293-smooth, else None."""
    big = 0
    for p in PRIMES:
        if n % p == 0:
            big = p
            while n % p == 0:
                n //= p
        if n == 1:
            return big
    return None if n > 1 else big


def lam_at(grid, log2x):
    for (x0, a0), (x1, a1) in zip(grid, grid[1:]):
        if x0 <= log2x < x1:
            return math.exp(math.log(a0) + (math.log(a1) - math.log(a0)) * (log2x - x0) / (x1 - x0))
    if log2x >= grid[-1][0]:
        return grid[-1][1]
    return None


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("out", type=Path)
    args = ap.parse_args()
    pred = json.loads((LAB / "records_pred.json").read_text())
    msvw = [int(v) for v in gzip.open(LAB / "msvw-all200twins.txt.gz", "rt").read().split()]
    najman = sorted((int(v) - 1) // 2 for v in gzip.open(LAB / "najman-oddsort.txt.gz", "rt").read().split())
    chm = [int(v) for v in json.load(gzip.open(LAB / "chm150-full.json.gz", "rt"))["twins"]]

    # verification: P+(n (n + 1)) for every twin
    pmax = {}
    for n in msvw:
        a, b = largest_prime(n), largest_prime(n + 1)
        assert a is not None and b is not None and max(a, b) <= 199, n
        pmax[n] = max(a, b)
    assert len(set(msvw)) == len(msvw)
    for n in najman:
        a, b = largest_prime(n), largest_prime(n + 1)
        assert a is not None and b is not None and max(a, b) <= 97, n
    out = {"inputs": {"msvw": len(msvw), "najman": len(najman), "chm150": len(chm)}}
    sub97 = sorted(n for n in msvw if pmax[n] <= 97)
    out["najman_equals_msvw_97"] = sub97 == najman
    out["a002071_check"] = {}
    sieve = json.loads((LAB.parent / "stormer-counts/stormer_pred.sieve.json").read_text())
    out["sieve_below_1e10_check"] = {}
    for k in range(25, 47):
        mine = sum(1 for n in msvw if n < 10 ** 10 and pmax[n] <= PRIMES[k - 1])
        out["sieve_below_1e10_check"][str(k)] = [mine, sieve[str(k)]]
    for k, v in A002071.items():
        mine = sum(1 for n in msvw if pmax[n] <= PRIMES[k - 1])
        out["a002071_check"][str(k)] = [mine, v]

    per_k = []
    for row in pred["per_k"]:
        k, B = row["k"], row["B"]
        lst = najman if k == 25 else sorted(n for n in msvw if pmax[n] <= B)
        top = sorted(lst, reverse=True)
        grid = row["grid"]
        lev = row["levels_log2"]
        counts = {m: sum(1 for n in top if math.log2(n) > lev[m]) for m in LEVELS}
        lam_top = [lam_at(grid, math.log2(n)) for n in top[:30]]
        gaps = [lam_top[0]] + [b - a for a, b in zip(lam_top, lam_top[1:])]
        mean = sum(gaps) / len(gaps)
        sd = math.sqrt(sum((g - mean) ** 2 for g in gaps) / (len(gaps) - 1))
        oq = row["order_quantiles_log2"]
        order = {j: {"log2": math.log2(top[int(j) - 1]), "q05_q50_q95": oq[j]} for j in ("1",) + JS + ("30",)}
        per_k.append({"k": k, "B": B, "count": len(lst), "counts_above_levels": counts,
                      "ratio_above_levels": {m: counts[m] / float(m) for m in LEVELS},
                      "top30_log2": [round(math.log2(n), 3) for n in top[:30]], "top30_lambda": lam_top,
                      "gap_cv_30": sd / mean, "order": order, "largest": str(top[0])})
    out["per_k"] = per_k

    main_rows = [r for r in per_k if r["k"] in MAIN]
    c1 = [(r["k"], m, r["ratio_above_levels"][m]) for r in main_rows for m in ("100", "300", "1000")]
    s3 = sum(r["counts_above_levels"]["3"] for r in main_rows)
    s1 = sum(r["counts_above_levels"]["1"] for r in main_rows)
    c3_in = c3_above = 0
    for r in main_rows:
        for j in JS:
            v = r["order"][j]["log2"]
            q05, q50, q95 = r["order"][j]["q05_q50_q95"]
            c3_in += q05 <= v <= q95
            c3_above += v > q50
    cv = pred["gap_cv_30"]
    c4 = [(r["k"], r["gap_cv_30"]) for r in main_rows]
    new = [r for r in per_k if 38 <= r["k"] <= 46]
    c5 = [(r["k"], r["order"]["1"]["log2"], r["order"]["1"]["q05_q50_q95"]) for r in new]
    chm_set = set(chm)
    missing = [n for n in msvw if pmax[n] <= 149 and n not in chm_set]
    out["criteria"] = {
        "c1_ratios": c1, "c1_pass": sum(0.8 <= x <= 1.2 for _, _, x in c1) >= 8,
        "c2_S3": s3, "c2_S1": s1, "c2_pass_H0": 4 <= s3 <= 15, "c2_rejects_H0": s3 >= 16,
        "c3_inside": c3_in, "c3_above_median": c3_above, "c3_pass": c3_in >= 9 and 3 <= c3_above <= 9,
        "c4_cv": c4, "c4_pass": all(cv["q025"] <= x <= cv["q975"] for _, x in c4),
        "c5_new_records": c5, "c5_below_median": sum(v < q[1] for _, v, q in c5),
        "c6_missing_chm150": len(missing), "c6_missing_above_2^50": sum(1 for n in missing if n > 2 ** 50),
        "c6_missing_log2_hist": {str(b): sum(1 for n in missing if b <= math.log2(n) < b + 5) for b in range(0, 100, 5)},
    }
    out["criteria"]["c6_pass"] = out["criteria"]["c6_missing_above_2^50"] > len(missing) / 2
    args.out.write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
