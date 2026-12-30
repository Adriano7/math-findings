#!/usr/bin/env python3
"""Yield table for searchers of large smooth twins, read from the pair-model grid file (no new model run).

For each B = p_k, k = 25..100, from counts_pred_0.005.json.gz: N(B); the expected number of B-smooth twins
x, x + 1 with x above 2^64, 2^128 and 2^150 (interpolated in log count on the grid, step 1/8 bit); and the
5%, 50% and 95% quantiles of log2 L(B), the largest twin (order_quantiles_log2, j = 1).

For B = 211..541 also, from lk_data.json: the largest known B-smooth twin, i.e. the largest known twin whose
largest prime is at most B (the maximum of the largest known new twins over all p <= B, and of the
complete 199-smooth list), the expected number of twins above it and the model probability that at least
one exists, 1 - exp(-lambda). These are open predictions: a further search can find such twins or not.

On the 199-smooth list the few dozen largest twins lie 1.2-1.6 times above the model (far-tail
discrepancy, see the card). Every expected count of at most 30 therefore also gets an upper value 1.6 times
the model, with its probability; counts above 30 lie below the far tail and keep the model value.

Usage: stormer_yield_table.py OUT.json [--pred counts_pred_0.005.json.gz] [--known lk_data.json]
"""

import argparse
import gzip
import json
import math
from pathlib import Path

LAB = Path(__file__).resolve().parent.parent / "MDs/40-agents/lab"
THRESHOLDS = (64, 128, 150)
FAR_TAIL = 30
TAIL_FACTOR = 1.6


def above(grid, bits):
    """Expected twins above 2^bits: log-linear interpolation between grid points [log2 X, count above X]."""
    if bits <= grid[0][0]:
        raise ValueError(f"2^{bits} lies below the grid start")
    for (x0, n0), (x1, n1) in zip(grid, grid[1:]):
        if x0 <= bits <= x1:
            if n0 <= 0 or n1 <= 0:
                return n0 + (n1 - n0) * (bits - x0) / (x1 - x0)
            return math.exp(math.log(n0) + (math.log(n1) - math.log(n0)) * (bits - x0) / (x1 - x0))
    return 0.0


def with_band(lam):
    out = {"model": lam, "p_at_least_one": 1 - math.exp(-lam)}
    if lam <= FAR_TAIL:
        out["upper_1_6"] = TAIL_FACTOR * lam
        out["p_at_least_one_upper"] = 1 - math.exp(-TAIL_FACTOR * lam)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("out")
    ap.add_argument("--pred", default=str(LAB / "stormer-counts-grid-predictions/counts_pred_0.005.json.gz"))
    ap.add_argument("--known", default=str(LAB / "stormer-largest-known/lk_data.json"))
    args = ap.parse_args()
    with gzip.open(args.pred, "rt") as f:
        rows = json.load(f)["rows"]
    known = json.loads(Path(args.known).read_text())
    best = max(int(v[0]) for v in known["control"].values())
    largest = {}
    for e in sorted(known["per_k"], key=lambda e: e["k"]):
        best = max(best, int(e["r"]))
        largest[e["k"]] = (best, e["where"] if int(e["r"]) == best else None)
    table = []
    for r in rows:
        q = r["order_quantiles_log2"]["1"]
        row = {"k": r["k"], "B": r["B"], "N_grid": r["N_grid"],
               "above": {str(b): with_band(above(r["grid"], b)) for b in THRESHOLDS},
               "L_log2_q05_q50_q95": q}
        if r["k"] in largest:
            x, where = largest[r["k"]]
            lam = above(r["grid"], math.log2(x))
            row["largest_known"] = {"x": str(x), "log2": math.log2(x), "found_at_this_B": where is not None,
                                    "above": with_band(lam)}
        table.append(row)
    out = {"source": "counts_pred_0.005.json.gz (rows), lk_data.json (per_k, control)",
           "far_tail_rule": f"expected counts <= {FAR_TAIL} also get {TAIL_FACTOR} x model", "rows": table}
    Path(args.out).write_text(json.dumps(out, indent=1))
    for row in table:
        lk = row.get("largest_known")
        print(row["B"], round(row["N_grid"]), " ".join(f"{row['above'][str(b)]['model']:.3g}" for b in THRESHOLDS),
              " ".join(f"{v:.1f}" for v in row["L_log2_q05_q50_q95"]),
              "" if not lk else f"| {lk['log2']:.1f} {lk['above']['model']:.3g} {lk['above']['p_at_least_one']:.3f}")


if __name__ == "__main__":
    main()
