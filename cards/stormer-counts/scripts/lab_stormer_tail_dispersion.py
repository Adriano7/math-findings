#!/usr/bin/env python3
"""Dispersion index of smooth twins in disjoint far-tail cells against the nested Poisson null (measurement).

For the blind test MDs/30-insights/observations/stormer-tail-dispersion.md (predictions in 3e6c99e, written
before this script). Inputs: the 199-smooth twin list (Zenodo 18234089, as in lab_stormer_tail_grid.py),
the levels of stormer-tail-grid/tail_pred_0.005.json and mu, null and power of
stormer-tail-dispersion/disp_pred.json.

A twin n, n + 1 is new at k when its largest prime factor is p_k. Cell (k, b): new at k, log2 n in band b
of the levels of p_k. Every twin is verified by trial division (largest_prime, clean script).

Usage: lab_stormer_tail_dispersion.py OUT.json
"""

import argparse
import gzip
import json
import math
from pathlib import Path

import numpy as np

from lab_stormer_records import PRIMES, largest_prime
from lab_stormer_tail_grid import p_upper, quantile
from stormer_tail_dispersion_predict import GROUPS, K_MAX, K_MIN, MS, band_edges, dispersion

LAB = Path(__file__).resolve().parent.parent / "MDs/40-agents/lab"


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("out", type=Path)
    args = ap.parse_args()
    pred = json.loads((LAB / "stormer-tail-grid/tail_pred_0.005.json").read_text())
    disp = json.loads((LAB / "stormer-tail-dispersion/disp_pred.json").read_text())
    mu = np.array(disp["mu"])
    rows = {r["k"]: r for r in pred["per_k"]}
    msvw = [int(v) for v in gzip.open(LAB / "stormer-records-order-statistics/msvw-all200twins.txt.gz", "rt").read().split()]
    assert len(set(msvw)) == len(msvw)
    kof = {p: i + 1 for i, p in enumerate(PRIMES[:46])}
    n = np.zeros_like(mu, dtype=np.int64)
    members = {}
    for x in msvw:
        a, b = largest_prime(x), largest_prime(x + 1)
        assert a is not None and b is not None and max(a, b) <= 199, x
        k = kof[max(a, b)]
        if not K_MIN <= k <= K_MAX:
            continue
        lx = math.log2(x)
        for bi, (lo, hi) in enumerate(band_edges(rows[k])):
            # integer comparison guards the float log2 at a band edge
            if lo < lx <= hi or (hi == math.inf and lx > lo):
                assert x > 2 ** lo
                n[k - K_MIN, bi] += 1
                members.setdefault((k, bi), []).append([str(x), a, b])
                break
    out = {"counts": n.tolist(), "sum_per_band": dict(zip(MS, map(int, n.sum(axis=0)))),
           "mu_sum_per_band": disp["mu_sum_per_band"],
           "ratio_per_band": {m: float(n[:, i].sum() / mu[:, i].sum()) for i, m in enumerate(MS)}}
    stats = {}
    for g, cols in GROUPS.items():
        D, F = dispersion(n[None].astype(float), mu, list(cols))
        null = disp["null"][g]
        stats[g] = {"D": float(D[0]), "F": float(F[0]), "p_upper": p_upper(null, float(D[0])),
                    "null_q025": quantile(null, 0.025), "null_q975": quantile(null, 0.975), "null_q99": disp["null_q99"][g]}
    per_band = {}
    for i, m in enumerate(MS):
        D, F = dispersion(n[None].astype(float), mu, [i])
        per_band[m] = {"D": float(D[0]), "F": float(F[0])}
    out["stats"] = stats
    out["per_band"] = per_band
    big = []
    for i in range(mu.shape[0]):
        for b in range(mu.shape[1]):
            Fb = n[:, b].sum() / mu[:, b].sum()
            r = (n[i, b] - Fb * mu[i, b]) / math.sqrt(Fb * mu[i, b])
            if r > 3:
                k = K_MIN + i
                big.append({"k": k, "band": MS[b], "n": int(n[i, b]), "F_mu": float(Fb * mu[i, b]), "resid": r,
                            "pairs_x_Pplus_x_Pplus_x1": members.get((k, b), []) if b <= 2 else len(members.get((k, b), []))})
    out["cells_resid_above_3"] = big
    t, c = stats["tail"], stats["control"]
    h_corr = t["D"] >= t["null_q99"] and c["D"] < c["null_q99"]
    both = t["D"] >= t["null_q99"] and c["D"] >= c["null_q99"]
    h0 = t["null_q025"] <= t["D"] <= t["null_q975"]
    out["verdict"] = "H_corr" if h_corr else "overdispersed everywhere" if both else "H0" if h0 else "inconclusive"
    if h_corr or both:
        z = (1.281 - 1) / (0.094 * math.sqrt(t["D"]))
        out["p_R_pool_corrected"] = 0.5 * math.erfc(z / math.sqrt(2))
    args.out.write_text(json.dumps(out, indent=1))
    print(json.dumps({k: out[k] for k in ("sum_per_band", "ratio_per_band", "stats", "per_band", "verdict")}, indent=1))
    print("cells resid > 3:", [(b["k"], b["band"], b["n"], round(b["F_mu"], 2)) for b in big])


if __name__ == "__main__":
    main()
