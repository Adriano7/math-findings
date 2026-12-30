#!/usr/bin/env python3
"""Null distribution for the largest known smooth twins, B = 211..541, under the pair model on a grid (no data).

For the blind test MDs/30-insights/observations/stormer-largest-known.md. The far tail of B-smooth twins
for B = 97..199 holds about 1.6 times more twins than the pair model (stormer-tail-grid); the only data
for B > 199 not used so far is newtwins_largest_collect.txt in Zenodo 18234089 (largest known twins
for every B < 550). Under the model, twins new at k (largest prime factor p_k) form independent Poisson
processes with Lambda_k - Lambda_(k-1), so for the largest one, L_k,
  U_k = exp(-(Lambda_k(L_k) - Lambda_(k-1)(L_k)))  is uniform on (0, 1),
and with an F times heavier far tail P(U <= u) = u^F, mean F / (F + 1). Missing twins in a list that is
not complete at the top make L_k smaller and U_k smaller. Statistic: mean U over k.

Two readings of the file are fixed in advance, the data decide which one applies:
- "increment": entry for B is the largest twin with largest prime factor exactly B -> U_k as above;
- "cumulative": entry for B is the largest B-smooth twin -> V_k = exp(-Lambda_k(L_k)); dependent over k,
  null by simulating the maxima of the increments and taking running maxima.
Lambda from MDs/40-agents/lab/stormer-counts-grid-predictions/counts_pred_<delta>.json.gz (log-linear
interpolation of the 1/8-bit grid). Calibration on known data: the same statistics on the complete
199-smooth list (k = 26..46).

Usage: stormer_largest_known_predict.py OUT.json [--delta 0.005] [--sims 200000]
"""

import argparse
import gzip
import json
import math
from pathlib import Path

import numpy as np

from lab_stormer_records import PRIMES, largest_prime

LAB = Path(__file__).resolve().parent.parent / "MDs/40-agents/lab"
SETS = {"all": (47, 100), "searched": (47, 78), "rest": (79, 100), "calibration": (26, 46)}
QS = np.round(np.arange(0.0005, 1.0, 0.0005), 4)


class Lam:
    def __init__(self, grid):
        self.x = np.array([g[0] for g in grid])
        self.a = np.array([g[1] for g in grid])

    def __call__(self, log2x):
        i = int(np.searchsorted(self.x, log2x, side="right")) - 1
        x0, x1, a0, a1 = self.x[i], self.x[i + 1], self.a[i], self.a[i + 1]
        if a1 <= 0:
            return a0 * (x1 - log2x) / (x1 - x0)
        return math.exp(math.log(a0) + (math.log(a1) - math.log(a0)) * (log2x - x0) / (x1 - x0))


def load_lams(delta):
    rows = json.load(gzip.open(LAB / f"stormer-counts-grid-predictions/counts_pred_{delta}.json.gz", "rt"))["rows"]
    return {r["k"]: Lam(r["grid"]) for r in rows}


def u_inc(lams, k, log2x):
    return math.exp(-(lams[k](log2x) - lams[k - 1](log2x)))


def v_cum(lams, k, log2x):
    return math.exp(-lams[k](log2x))


def inc_inverse_tables(lams, ks, xs):
    """For each k: Delta Lambda_k on the grid xs (decreasing in x), for inverse sampling of the maximum."""
    return {k: np.array([lams[k](x) - lams[k - 1](x) for x in xs]) for k in ks}


def simulate_cum(lams, k0, k1, sims, rng, factor=1.0):
    """Mean V over k0..k1 when the entry is the running maximum of independent increment maxima."""
    xs = np.arange(34.0, 185.0, 0.02)
    ks = list(range(26, k1 + 1))
    dl = inc_inverse_tables(lams, ks, xs)
    lk = {k: np.array([lams[k](x) for x in xs]) for k in range(k0, k1 + 1)}
    run = np.full(sims, xs[0])
    acc = np.zeros(sims)
    for k in ks:
        e = rng.exponential(size=sims) / factor
        d = dl[k]
        # largest x with Delta Lambda_k(x) >= e: max of the increment
        idx = np.searchsorted(-d, -e, side="right") - 1
        m = xs[np.clip(idx, 0, len(xs) - 1)]
        run = np.maximum(run, m)
        if k >= k0:
            acc += np.exp(-np.interp(run, xs, lk[k]))
    return acc / (k1 - k0 + 1)


def summary(a):
    return {"mean": float(a.mean()), "sd": float(a.std()),
            "quantiles": [[float(q), float(v)] for q, v in zip(QS, np.quantile(a, QS))]}


def calibration(lams):
    msvw = [int(v) for v in gzip.open(LAB / "stormer-records-order-statistics/msvw-all200twins.txt.gz", "rt").read().split()]
    kof = {p: i + 1 for i, p in enumerate(PRIMES[:46])}
    top_inc, top_cum = {}, {}
    for x in msvw:
        k = kof[max(largest_prime(x), largest_prime(x + 1))]
        top_inc[k] = max(top_inc.get(k, 0), x)
    best = 0
    for k in range(1, 47):
        best = max(best, top_inc.get(k, 0))
        top_cum[k] = best
    k0, k1 = SETS["calibration"]
    u = [u_inc(lams, k, math.log2(top_inc[k])) for k in range(k0, k1 + 1)]
    v = [v_cum(lams, k, math.log2(top_cum[k])) for k in range(k0, k1 + 1)]
    return {"mean_U_increment": float(np.mean(u)), "mean_V_cumulative": float(np.mean(v)),
            "U": [round(a, 4) for a in u], "V": [round(a, 4) for a in v],
            "top_increment_log2": {str(k): math.log2(top_inc[k]) for k in range(k0, k1 + 1)}}


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("out", type=Path)
    ap.add_argument("--delta", type=str, default="0.005")
    ap.add_argument("--sims", type=int, default=200_000)
    ap.add_argument("--seed", type=int, default=20261013)
    args = ap.parse_args()
    lams = load_lams(args.delta)
    rng = np.random.default_rng(args.seed)
    out = {"delta": args.delta, "sets": SETS, "increment": {}, "cumulative": {}}
    for name, (k0, k1) in SETS.items():
        n = k1 - k0 + 1
        res = {}
        for F in (1.0, 1.3, 1.6, 2.0):
            u = rng.uniform(size=(args.sims, n)) ** (1 / F)
            res[str(F)] = u.mean(axis=1)
        q = {p: float(np.quantile(res["1.0"], p)) for p in (0.005, 0.01, 0.025, 0.975, 0.99, 0.995)}
        out["increment"][name] = {"n": n, "null": summary(res["1.0"]), "q": q,
                                  "power_above_q99": {F: float(np.mean(a >= q[0.99])) for F, a in res.items()},
                                  "mean_under_F": {F: float(a.mean()) for F, a in res.items()}}
        sims_c = args.sims // 4
        resc = {str(F): simulate_cum(lams, k0, k1, sims_c, rng, F) for F in (1.0, 1.6)}
        qc = {p: float(np.quantile(resc["1.0"], p)) for p in (0.005, 0.01, 0.025, 0.975, 0.99, 0.995)}
        out["cumulative"][name] = {"n": n, "null": summary(resc["1.0"]), "q": qc,
                                   "power_above_q99": {F: float(np.mean(a >= qc[0.99])) for F, a in resc.items()},
                                   "mean_under_F": {F: float(a.mean()) for F, a in resc.items()}}
    out["calibration_known_list"] = calibration(lams)
    args.out.write_text(json.dumps(out, indent=1))
    brief = {m: {name: {"q025_975_99": [round(v["q"][0.025], 4), round(v["q"][0.975], 4), round(v["q"][0.99], 4)],
                        "mean_F": {F: round(x, 3) for F, x in v["mean_under_F"].items()},
                        "power": {F: round(x, 3) for F, x in v["power_above_q99"].items()}}
                 for name, v in out[m].items()} for m in ("increment", "cumulative")}
    print(json.dumps(brief, indent=1))
    c = out["calibration_known_list"]
    print("calibration", round(c["mean_U_increment"], 4), round(c["mean_V_cumulative"], 4))


if __name__ == "__main__":
    main()
