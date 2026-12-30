#!/usr/bin/env python3
"""Order-statistics predictions for the largest B-smooth twins (no new data).

For the blind test MDs/30-insights/observations/stormer-records-order-statistics.md. Model as in
scripts/stormer_predict.py: twins above 10^10 form a Poisson process with intensity
d_HT(x)^2 * S_pair(x). Lambda_B(X) is the expected number of twins above X. Under this model the
values Lambda_B(x_(j)) of the j-th largest twin are the arrival times of a unit-rate Poisson process,
so Lambda_B(x_(j)) ~ Gamma(j, 1) and the gaps between them are independent Exp(1).

Writes for B = p_k, k = 25..46:
- the grid log2 X -> Lambda_B(X) (step 1/8 bit), so the measurement only interpolates;
- the levels X_m with Lambda_B(X_m) = m for m = 1, 3, 10, 30, 100, 300, 1000;
- 5% / 50% / 95% quantiles of log2 x_(j) for j = 1, 2, 3, 5, 10, 30;
- Lambda_B of the known records (OEIS A002072 b-file, k <= 37), used only to calibrate the competing
  hypothesis "the far tail is heavier than the model".
Also a Monte Carlo band for the coefficient of variation of the first 30 Exp(1) gaps.

Usage: stormer_records_predict.py OUT.json
"""

import argparse
import json
import math
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np
from scipy.stats import gamma

import twin_smooth_crypto as T
from lab_closure_single import primes_upto
from twin_smooth_pair_saddle import s_pair

K_MIN, K_MAX = 25, 46
STEP = 1 / 8
LOG2_START = 10 * math.log2(10)
LEVELS = (1, 3, 10, 30, 100, 300, 1000)
JS = (1, 2, 3, 5, 10, 30)
PRIMES = [int(p) for p in primes_upto(300)]
A002072 = Path(__file__).resolve().parent.parent / "MDs/40-agents/lab/stormer-records-order-statistics/b002072.txt"


def grid(k):
    B = PRIMES[k - 1]
    lo = LOG2_START
    rows = []
    while True:
        l0, l1 = lo * math.log(2), (lo + STEP) * math.log(2)
        lm, dx = (l0 + l1) / 2, math.exp(l1) - math.exp(l0)
        lam = math.exp(2 * T.ln_density_ht(lm, B)) * dx * s_pair(lm, B)[2]
        rows.append((lo, lam))
        lo += STEP
        if lam < 1e-9 and lo > 60:
            break
    above = []
    acc = 0.0
    for lo, lam in reversed(rows):
        acc += lam
        above.append((lo, acc))
    above.reverse()
    print(f"k={k} B={B} done", file=sys.stderr)
    return k, B, above


def log2_at(above, target):
    """log2 X with Lambda(X) = target; ln Lambda interpolated linearly between grid points."""
    for (x0, a0), (x1, a1) in zip(above, above[1:]):
        if a0 >= target > a1:
            return x0 + (x1 - x0) * (math.log(a0) - math.log(target)) / (math.log(a0) - math.log(a1))
    return None


def lam_at(above, log2x):
    for (x0, a0), (x1, a1) in zip(above, above[1:]):
        if x0 <= log2x < x1:
            return math.exp(math.log(a0) + (math.log(a1) - math.log(a0)) * (log2x - x0) / (x1 - x0))
    return None


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("out", type=Path)
    args = ap.parse_args()
    records = {int(a): int(b) for a, b in (line.split() for line in A002072.read_text().splitlines()
                                             if line.strip() and not line.startswith("#"))}
    with Pool(8) as pool:
        grids = pool.map(grid, range(K_MIN, K_MAX + 1))
    out = {"step_bits": STEP, "per_k": []}
    for k, B, above in grids:
        row = {"k": k, "B": B, "total_above_1e10": above[0][1],
               "levels_log2": {str(m): log2_at(above, m) for m in LEVELS},
               "order_quantiles_log2": {str(j): [log2_at(above, gamma.ppf(1 - q, j)) for q in (0.05, 0.5, 0.95)]
                                        for j in JS}}
        if k in records:
            L = records[k]
            row["record"] = {"log2": math.log2(L), "lambda": lam_at(above, math.log2(L))}
        row["grid"] = [[round(x, 4), a] for x, a in above]
        out["per_k"].append(row)
    rng = np.random.default_rng(20261010)
    e = rng.exponential(size=(200_000, 30))
    cv = e.std(axis=1, ddof=1) / e.mean(axis=1)
    out["gap_cv_30"] = {"q025": float(np.quantile(cv, 0.025)), "q50": float(np.quantile(cv, 0.5)),
                        "q975": float(np.quantile(cv, 0.975))}
    args.out.write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
