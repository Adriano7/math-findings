#!/usr/bin/env python3
"""Pair-model predictions for N(p_k) - N(p_(k-1)) and the size of the new pairs (no data).

For the blind test MDs/30-insights/observations/stormer-increments.md. N(B) counts pairs x, x + 1 both
B-smooth. Pairs with x < 10^10 are exact (sieve, stormer_pred.sieve.json, the same numbers as in
stormer-counts). Above 10^10 the count is the integral of G(t, t) e^-t of the pair model on a grid
(scripts/twin_smooth_pair_grid.py, no saddle point), split into bins of log2 x. The grid is built once,
prime by prime, and read off at every B = p_k, so the increment of p_k is the difference of two
readings of the same grid. Run at two grid widths; the spread is the uncertainty of the computation.

Bins of log2 x: [33.2, 40), [40, 50), ..., [90, 100), [100, top). The bin below 10^10 is exact.
Output per k: model counts per bin for B = p_k and for the increment, mean log2 x of the increment
and of all pairs above 10^10, and S_pair from stormer_pred.json for comparison.

Usage: stormer_increments_predict.py OUT.json [--delta 0.02] [--kmin 24 --kmax 46] [--top-bits 110]
"""

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np

from lab_twin_smooth_ht import PRIMES
from twin_smooth_pair_grid import _apply, _apply1, _arr, pair_terms_h, single_terms
from twin_smooth_pair_saddle import tail

LAB = Path(__file__).resolve().parent.parent / "MDs/40-agents/lab/stormer-counts"
EDGES = [10 * math.log2(10)] + list(range(40, 101, 10))


def bin_counts(Gd, delta, top_bits):
    """Integral of the pair density over the log2 bins, Gd = G(t, t) e^-t per unit t on cells i * delta."""
    l2 = math.log(2)
    edges = EDGES + [top_bits]
    out, mean_num = [], 0.0
    for a, b in zip(edges, edges[1:]):
        i0, i1 = int(round(a * l2 / delta)), int(round(b * l2 / delta))
        out.append(float(Gd[i0:i1].sum() * delta))
    i0, i1 = int(round(EDGES[0] * l2 / delta)), int(round(top_bits * l2 / delta))
    cells = np.arange(i0, i1)
    mean_num = float((Gd[i0:i1] * cells * delta / l2).sum() * delta)
    return out, mean_num


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("out")
    ap.add_argument("--delta", type=float, default=0.02)
    ap.add_argument("--kmin", type=int, default=24)
    ap.add_argument("--kmax", type=int, default=46)
    ap.add_argument("--top-bits", type=float, default=110.0)
    args = ap.parse_args()
    d = args.delta
    n = int(args.top_bits * math.log(2) / d) + 3
    sieve = json.loads((LAB / "stormer_pred.sieve.json").read_text())
    spair = {r["k"]: r["N_pair"] for r in json.loads((LAB / "stormer_pred.json").read_text())}
    G = np.zeros((n, n))
    G[0, 0] = 1.0
    G2 = np.empty_like(G)
    readings = {}
    for k, q in enumerate(PRIMES[:args.kmax], start=1):
        da, db, cf = _arr(pair_terms_h(q, 1, n, d), 3)
        _apply(G, G2, da, db, cf)
        G, G2 = G2, G
        if k >= args.kmin:
            Gd = np.diagonal(G).copy() / d ** 2 * math.exp(tail(q))
            bins, mean_num = bin_counts(Gd, d, args.top_bits)
            readings[k] = {"B": q, "exact_below_1e10": sieve[str(k)], "bins": bins,
                           "N_grid": sieve[str(k)] + sum(bins), "mean_num": mean_num}
            print(k, q, round(readings[k]["N_grid"], 1), [round(v, 1) for v in bins], file=sys.stderr, flush=True)
    rows = []
    for k in range(args.kmin + 1, args.kmax + 1):
        a, b = readings[k], readings[k - 1]
        inc_bins = [x - y for x, y in zip(a["bins"], b["bins"])]
        inc_above = sum(inc_bins)
        rows.append({
            "k": k, "B": a["B"], "N_grid": a["N_grid"], "N_pair_saddle": spair.get(k),
            "bins_all": a["bins"], "inc_exact_below_1e10": a["exact_below_1e10"] - b["exact_below_1e10"],
            "inc_bins": inc_bins, "inc_total": a["exact_below_1e10"] - b["exact_below_1e10"] + inc_above,
            "inc_pair_saddle": (spair[k] - spair[k - 1]) if k - 1 in spair and k in spair else None,
            "mean_log2_above_1e10_all": a["mean_num"] / sum(a["bins"]),
            "mean_log2_above_1e10_inc": (a["mean_num"] - b["mean_num"]) / inc_above,
        })
    out = {"delta": d, "top_bits": args.top_bits, "edges_log2": EDGES + [args.top_bits], "rows": rows,
           "readings": {str(k): v for k, v in readings.items()}}
    json.dump(out, open(args.out, "w"), indent=1)


if __name__ == "__main__":
    main()
