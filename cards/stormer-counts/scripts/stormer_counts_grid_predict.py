#!/usr/bin/env python3
"""Pair-model predictions on a grid for the number of B-smooth twins, B = 211..541 (no data).

For MDs/30-insights/observations/stormer-counts-grid-predictions.md. Same model and the same pass over
the primes as scripts/stormer_tail_grid_predict.py (masses, Tail) and scripts/stormer_increments_predict.py:
twins with x < 10^10 are exact (sieve, stormer-counts/stormer_pred.sieve.json, k <= 100), above 10^10
the count is the integral of G(t, t) e^-t of the pair model on a grid, without the saddle point.
B is fixed, so there is no window bias (see stormer_tail_grid_predict.py).

Per k = kmin..kmax (B = p_k):
- N_grid = exact below 10^10 + Lambda_B(10^10), and N_pair (saddle point) from stormer_pred.json;
- tail levels log2 X_m with Lambda_B(X_m) = m, m = 1, 3, 10, 30, 100, 300, 1000;
- 5 / 50 / 95 % quantiles of log2 x_(j), j = 1 (largest twin L(B)), 2, 3, 5, 10, 30;
- Lambda_B at 2^60, 2^70, ..., and the grid log2 X -> Lambda_B(X) (step 1/8 bit).
Rows k = 25..46 are the control: N_grid must equal stormer-increments/inc_pred_<delta>.json (same model,
top 110 bits there). N_grid_whole_cells reads off at 10^10 the way inc_pred does (whole cells from
round(ln 10^10 / delta)) and must match it up to the mass above 2^110; N_grid takes only the part of the
boundary cell above 10^10, which moves N by up to about one cell (0.02-0.1 %).

Run at two grid widths; the spread is the uncertainty of the computation.

--sieve (added 2026-10-13) takes the exact counts below 10^10 from another file, e.g. sieve_k180.json of
scripts/stormer_sieve_counts.py for k up to 180; the default file and output are unchanged.

Usage: stormer_counts_grid_predict.py OUT.json [--delta 0.01] [--kmin 25 --kmax 100] [--top-bits 190] [--sieve FILE]
"""

import argparse
import json
import math
import sys
import time
from pathlib import Path

from scipy.stats import gamma

from lab_twin_smooth_ht import PRIMES
from stormer_tail_grid_predict import JS, LEVELS, LOG2_START, STEP, Tail, masses

LAB = Path(__file__).resolve().parent.parent / "MDs/40-agents/lab"
FIXED_BITS = range(60, 181, 10)


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("out", type=Path)
    ap.add_argument("--delta", type=float, default=0.01)
    ap.add_argument("--kmin", type=int, default=25)
    ap.add_argument("--kmax", type=int, default=100)
    ap.add_argument("--top-bits", type=float, default=190.0)
    ap.add_argument("--sieve", type=Path, default=LAB / "stormer-counts/stormer_pred.sieve.json")
    args = ap.parse_args()
    sieve = json.loads(args.sieve.read_text())
    spair = {r["k"]: r for r in json.loads((LAB / "stormer-counts/stormer_pred.json").read_text())}
    inc_path = LAB / f"stormer-increments/inc_pred_{args.delta}.json"
    inc = {r["k"]: r["N_grid"] for r in json.loads(inc_path.read_text())["rows"]} if inc_path.exists() else {}
    t0 = time.time()
    m = masses(args.delta, args.top_bits, args.kmin, args.kmax)
    t_grid = time.time() - t0
    rows = []
    for k, (q, mass) in m.items():
        tl = Tail(mass, args.delta)
        above = tl.lam(LOG2_START)
        n_grid = sieve[str(k)] + above
        # inc_pred sums whole cells from round(ln 10^10 / delta), so it differs from Tail.lam by part of one cell
        whole_cells = sieve[str(k)] + float(mass[int(round(LOG2_START * math.log(2) / args.delta)):].sum())
        sp = spair.get(k)
        grid, b = [], LOG2_START
        while b < args.top_bits - 1:
            grid.append([round(b, 4), tl.lam(b)])
            b += STEP
        rows.append({
            "k": k, "B": q, "exact_below_1e10": sieve[str(k)], "above_1e10": above, "N_grid": n_grid,
            "N_pair_saddle": sp["N_pair"] if sp else None,
            "grid_over_pair": n_grid / sp["N_pair"] if sp else None,
            "control_inc_pred_N_grid": inc.get(k), "N_grid_whole_cells": whole_cells,
            "levels_log2": {str(v): tl.level(v) for v in LEVELS},
            "order_quantiles_log2": {str(j): [tl.level(gamma.ppf(1 - p, j)) for p in (0.05, 0.5, 0.95)] for j in JS},
            "L_saddle_log2_q05_q50_q95": [sp["L_log2_q05"], sp["L_log2_q50"], sp["L_log2_q95"]] if sp else None,
            "lambda_fixed": {str(T): tl.lam(T) for T in FIXED_BITS if T < args.top_bits - 1},
            "mass_above_top_minus_10_bits": tl.lam(args.top_bits - 10),
            "grid": grid,
        })
    out = {"delta": args.delta, "top_bits": args.top_bits, "step_bits": STEP, "kmin": args.kmin, "kmax": args.kmax,
           "rows": rows, "seconds_grid": round(t_grid, 1)}
    args.out.write_text(json.dumps(out, indent=1))
    print(json.dumps({"seconds_grid": out["seconds_grid"]}), file=sys.stderr)


if __name__ == "__main__":
    main()
