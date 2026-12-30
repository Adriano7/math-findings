#!/usr/bin/env python3
"""Smooth twins sorted by their largest prime, against the grid-model increments (measurement).

For the blind test MDs/30-insights/observations/stormer-increments.md (predictions in 9a4b4cc, written
before this script). Reads the complete list of 199-smooth twins (Mulder-Sterner-van Woerden, Zenodo
18234089, MDs/40-agents/lab/stormer-records-order-statistics/msvw-all200twins.txt.gz) and assigns each
pair x, x + 1 to k with p_k = max(P+(x), P+(x + 1)). Checks: cumulative counts against A002071 (k <= 36)
and the per-k counts in records_data.json; increments below 1e10 against the sieve. Then the criteria.

Usage: lab_stormer_increments.py OUT.json
"""

import argparse
import gzip
import json
import math
from pathlib import Path

LABS = Path(__file__).resolve().parent.parent / "MDs/40-agents/lab"
PRIMES = [p for p in range(2, 200) if all(p % q for q in range(2, int(p ** 0.5) + 1))]
A002071 = {20: 4839, 21: 6040, 22: 7441, 23: 9179, 24: 11134, 25: 13374, 26: 16167, 27: 19507, 28: 23367,
           29: 27949, 30: 33233, 31: 39283, 32: 46166, 33: 54150, 34: 63428, 35: 74007, 36: 86125}
KS = range(26, 47)


def largest_prime(n):
    big = 0
    for p in PRIMES:
        if n % p == 0:
            big = p
            while n % p == 0:
                n //= p
        if n == 1:
            return big
    raise ValueError("not 199-smooth")


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("out")
    args = ap.parse_args()
    pred = json.loads((LABS / "stormer-increments/inc_pred_0.01.json").read_text())
    edges = pred["edges_log2"]
    xs = [int(v) for v in gzip.open(LABS / "stormer-records-order-statistics/msvw-all200twins.txt.gz", "rt").read().split()]
    kof = {p: i + 1 for i, p in enumerate(PRIMES)}
    per_k = {}
    for x in xs:
        k = kof[max(largest_prime(x), largest_prime(x + 1))]
        r = per_k.setdefault(k, {"below_1e10": 0, "bins": [0] * (len(edges) - 1), "sum_log2": 0.0, "n_above": 0})
        if x < 10 ** 10:
            r["below_1e10"] += 1
            continue
        l2 = math.log2(x)
        r["sum_log2"] += l2
        r["n_above"] += 1
        for i in range(len(edges) - 1):
            if edges[i] <= l2 < edges[i + 1]:
                r["bins"][i] += 1
                break
    cum, checks = 0, {"a002071": {}, "records_data": {}, "sieve_below_1e10": {}}
    rec = {r["k"]: r["count"] for r in json.loads((LABS / "stormer-records-order-statistics/records_data.json").read_text())["per_k"]}
    sieve = json.loads((LABS / "stormer-counts/stormer_pred.sieve.json").read_text())
    cum_below = 0
    for k in range(1, 47):
        r = per_k.get(k, {"below_1e10": 0, "n_above": 0})
        cum += r["below_1e10"] + r["n_above"]
        cum_below += r["below_1e10"]
        if k in A002071:
            checks["a002071"][k] = [cum, A002071[k]]
        if k in rec:
            checks["records_data"][k] = [cum, rec[k]]
        checks["sieve_below_1e10"][k] = [cum_below, sieve[str(k)]]
    rows = {r["k"]: r for r in pred["rows"]}
    cells, means = [], []
    for k in KS:
        d, m = per_k[k], rows[k]
        for i in range(3):
            mod = m["inc_bins"][i]
            z = (d["bins"][i] - mod) / math.sqrt(mod + (0.003 * mod) ** 2 + 1)
            cells.append({"k": k, "bin": [edges[i], edges[i + 1]], "data": d["bins"][i], "model": mod, "z": z})
        mean_inc = d["sum_log2"] / d["n_above"]
        # mean over all pairs >= 1e10 for B = p_k, from all k' <= k
        tot = sum(per_k[j]["sum_log2"] for j in per_k if j <= k)
        cnt = sum(per_k[j]["n_above"] for j in per_k if j <= k)
        means.append({"k": k, "data_inc": mean_inc, "data_all": tot / cnt, "model_inc": m["mean_log2_above_1e10_inc"],
                      "model_all": m["mean_log2_above_1e10_all"], "n_inc_above": d["n_above"]})
    z2 = [c["z"] ** 2 for c in cells]
    crit1 = {"share_abs_z_le_2": sum(abs(c["z"]) <= 2 for c in cells) / len(cells), "mean_z2": sum(z2) / len(z2)}
    crit1["pass"] = crit1["share_abs_z_le_2"] >= 0.85 and crit1["mean_z2"] <= 1.5
    crit2 = {"inc_above_all_every_k": all(r["data_inc"] > r["data_all"] for r in means),
             "share_within_0_25_bit": sum(abs(r["data_inc"] - r["model_inc"]) <= 0.25 for r in means) / len(means)}
    crit2["pass"] = crit2["inc_above_all_every_k"] and crit2["share_within_0_25_bit"] >= 0.8
    tail = {}
    for k in KS:
        tail[k] = {"data": sum(per_k[k]["bins"][3:]), "model": sum(rows[k]["inc_bins"][3:])}
    totals = {k: {"data": per_k[k]["below_1e10"] + per_k[k]["n_above"], "model": rows[k]["inc_total"]} for k in KS}
    out = {"checks": checks, "per_k": per_k, "cells": cells, "means": means, "crit1": crit1, "crit2": crit2,
           "tail_ge_2_60": tail, "totals": totals}
    json.dump(out, open(args.out, "w"), indent=1)
    print(json.dumps({"crit1": crit1, "crit2": crit2}, indent=1))


if __name__ == "__main__":
    main()
