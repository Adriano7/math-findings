#!/usr/bin/env python3
"""Large prime factors of far-tail smooth twins against the pair model on a grid (measurement).

For the blind test MDs/30-insights/observations/stormer-tail-large-factors.md (predictions in 824f178,
written before this script). Inputs: the 199-smooth twin list (Zenodo 18234089) and
MDs/40-agents/lab/stormer-tail-large-factors/lf_pred_0.01.json.gz (levels, E[w | t], Var[w | t] per cell
for the twins new at k).

A twin x, x + 1 is new at k when P+(x(x + 1)) = p_k. w = number of prime factors q >= p_k / 10 of x(x + 1),
with multiplicity ("mult") or without ("distinct"). Per region R (levels of p_k):
z_R = sum (w - E[w | t]) / sqrt(sum Var[w | t]), with t = ln x in the grid cell round(t / delta).

Usage: lab_stormer_tail_large_factors.py OUT.json
"""

import argparse
import gzip
import json
import math
from pathlib import Path

import numpy as np

from lab_twin_smooth_ht import PRIMES

LAB = Path(__file__).resolve().parent.parent / "MDs/40-agents/lab"
REGIONS = {"tail30": (30, None), "tail10": (10, None), "band300_30": (300, 30), "band1000_300": (1000, 300)}


def factor(n):
    out = {}
    for q in PRIMES[:46]:
        while n % q == 0:
            n //= q
            out[q] = out.get(q, 0) + 1
        if n == 1:
            break
    assert n == 1
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("out", type=Path)
    args = ap.parse_args()
    pred = json.load(gzip.open(LAB / "stormer-tail-large-factors/lf_pred_0.01.json.gz", "rt"))
    delta = pred["delta"]
    rows = {r["k"]: r for r in pred["per_k"]}
    kof = {p: i + 1 for i, p in enumerate(PRIMES[:46])}
    msvw = [int(v) for v in gzip.open(LAB / "stormer-records-order-statistics/msvw-all200twins.txt.gz", "rt").read().split()]
    acc = {(reg, mode): {"n": 0, "dev": 0.0, "var": 0.0, "w": 0.0, "mu": 0.0} for reg in REGIONS for mode in ("mult", "distinct")}
    ratio = {reg: [] for reg in REGIONS}
    for x in msvw:
        fa, fb = factor(x), factor(x + 1)
        B = max(list(fa) + list(fb))
        k = kof[B]
        if k not in rows:
            continue
        r = rows[k]
        lx = math.log2(x)
        lev = r["levels_log2"]
        idx = int(round(math.log(x) / delta)) - r["cell0"]
        for reg, (a, b) in REGIONS.items():
            if not (lx > lev[str(a)] and (b is None or lx <= lev[str(b)])):
                continue
            pp = max(fa) if fa else 1
            pq = max(fb) if fb else 1
            ratio[reg].append(pp * pq / B ** 2)
            for mode in ("mult", "distinct"):
                w = sum((e if mode == "mult" else 1) for f in (fa, fb) for q, e in f.items() if 10 * q >= B)
                m = r["modes"][mode]
                mu, var = m["mean"][idx], m["var"][idx]
                c = acc[(reg, mode)]
                c["n"] += 1
                c["dev"] += w - mu
                c["var"] += var
                c["w"] += w
                c["mu"] += mu
    stats = {}
    for (reg, mode), c in acc.items():
        n = c["n"]
        stats[f"{mode}_{reg}"] = {"n": n, "mean_w": c["w"] / n, "mean_model": c["mu"] / n, "d": c["dev"] / n,
                                  "se_d": math.sqrt(c["var"]) / n, "z": c["dev"] / math.sqrt(c["var"])}
    t, p = stats["mult_tail30"], stats["mult_band300_30"]
    zdiff = (t["d"] - p["d"]) / math.sqrt(t["se_d"] ** 2 + p["se_d"] ** 2)
    if t["z"] >= 3 and zdiff >= 3:
        verdict = "H_mech"
    elif t["z"] >= 3:
        verdict = "model underestimates large factors everywhere"
    elif t["z"] < 2 and t["z"] > -3:
        verdict = "H0"
    elif t["z"] <= -3:
        verdict = "H_neg"
    else:
        verdict = "inconclusive"
    out = {"stats": stats, "z_diff_tail30_vs_band300_30": zdiff, "verdict": verdict,
           "PplusPplus_over_B2": {reg: {"n": len(v), "median": float(np.median(v)), "q25": float(np.quantile(v, 0.25)),
                                         "q75": float(np.quantile(v, 0.75))} for reg, v in ratio.items()}}
    args.out.write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
