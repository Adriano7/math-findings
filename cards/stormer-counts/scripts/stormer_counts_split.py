#!/usr/bin/env python3
"""Complete lists against the pair model on the part above 10^10, B = 97..199, and the growth ratio c(s) (no new model run).

N(B) in counts_pred_0.005.json.gz is an exact sieve count of the twins with x < 10^10 plus the grid model
for x >= 10^10. The list count for k = 25..46 (records_data.json, per_k[].count) minus the same exact part
gives the list count above 10^10, which is the part the model actually predicts. For each B: list / model
on that part and on the whole N(B), and the share of N(B) that is exact. Also the growth ratio
c(s) = ln N(B) / sqrt(s / ln s), s = k = pi(B), from the lists (k = 25..46) and from the model (k = 25..100).

Usage: stormer_counts_split.py OUT.json [--pred counts_pred_0.005.json.gz] [--lists records_data.json]
"""

import argparse
import gzip
import json
import math
from pathlib import Path

LAB = Path(__file__).resolve().parent.parent / "MDs/40-agents/lab"


def growth(n, s):
    return math.log(n) / math.sqrt(s / math.log(s))


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("out")
    ap.add_argument("--pred", default=str(LAB / "stormer-counts-grid-predictions/counts_pred_0.005.json.gz"))
    ap.add_argument("--lists", default=str(LAB / "stormer-records-order-statistics/records_data.json"))
    args = ap.parse_args()
    with gzip.open(args.pred, "rt") as f:
        rows = {r["k"]: r for r in json.load(f)["rows"]}
    lists = json.loads(Path(args.lists).read_text())
    below_check = lists["sieve_below_1e10_check"]
    out = []
    for e in lists["per_k"]:
        r = rows[e["k"]]
        exact = r["exact_below_1e10"]
        assert below_check[str(e["k"])][0] == below_check[str(e["k"])][1] == exact, e["k"]
        above_list = e["count"] - exact
        out.append({"k": e["k"], "B": e["B"], "list": e["count"], "exact_below_1e10": exact,
                    "list_above_1e10": above_list, "model_above_1e10": r["above_1e10"],
                    "ratio_above_1e10": above_list / r["above_1e10"], "ratio_total": e["count"] / r["N_grid"],
                    "exact_share": exact / r["N_grid"], "c_list": growth(e["count"], e["k"])})
    model_growth = {str(k): growth(r["N_grid"], k) for k, r in sorted(rows.items())}
    Path(args.out).write_text(json.dumps({"rows": out, "c_model": model_growth}, indent=1))
    for o in out:
        print(o["B"], f"{o['ratio_above_1e10']:.4f} {o['ratio_total']:.4f} {o['exact_share']:.3f}")


if __name__ == "__main__":
    main()
