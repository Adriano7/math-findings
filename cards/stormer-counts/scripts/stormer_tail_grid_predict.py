#!/usr/bin/env python3
"""Far tail of the largest B-smooth twins under the pair model on a grid (no data).

For the blind test MDs/30-insights/observations/stormer-tail-grid.md. Same question as
stormer-records-order-statistics (scripts/stormer_records_predict.py), but twins above 10^10 form a
Poisson process with intensity G(t, t) e^-t of the pair model on a grid (scripts/twin_smooth_pair_grid.py,
the same pass over the primes as scripts/stormer_increments_predict.py), not d_HT(x)^2 * S_pair(x).
B is fixed, so a count is a plain integral over ln x. The window bias that --local-y removes in the
cells mode of twin_smooth_pair_grid.py comes from averaging G / g^2 at a threshold y = n^t; it does not
arise here.

Writes for B = p_k, k = 25..46:
- the grid log2 X -> Lambda_B(X) (step 1/8 bit), Lambda_B at 2^60, 2^65, 2^70;
- levels X_m with Lambda_B(X_m) = m, m = 1, 3, 10, 30, 100, 300, 1000;
- 5 / 50 / 95 % quantiles of log2 x_(j), j = 1, 2, 3, 5, 10, 30 (Lambda(x_(j)) ~ Gamma(j, 1));
- Lambda_grid at the old S_pair levels and thresholds (records_pred.json): the size of the model change.
Null distributions of the test statistics come from a nested Poisson simulation. A twin smooth for
p_(k-1) is smooth for p_k, so the counts for different k share points: the increment of every k is an
independent Poisson process with intensity Lambda_k - Lambda_(k-1), and N_k is the sum of increments up
to k. The same simulation with all intensities times F gives the power against a heavier tail.

--check: Lambda_199(2^60) - Lambda_97(2^60) at delta = 0.01 and top 110 bits must equal the model tail
>= 2^60 summed over k = 26..46 in MDs/40-agents/lab/stormer-increments/inc_pred_0.01.json. That is an
earlier output of the same model (4523.x), not a published value.

Usage: stormer_tail_grid_predict.py OUT.json [--delta 0.005] [--top-bits 120] [--sims 200000]
       stormer_tail_grid_predict.py --check
"""

import argparse
import json
import math
import sys
import time
from pathlib import Path

import numpy as np
from scipy.stats import gamma, poisson

from lab_twin_smooth_ht import PRIMES
from twin_smooth_pair_grid import _apply, _arr, pair_terms_h
from twin_smooth_pair_saddle import tail

LAB = Path(__file__).resolve().parent.parent / "MDs/40-agents/lab"
LN2 = math.log(2)
K_MIN, K_MAX = 25, 46
LOG2_START = 10 * math.log2(10)
STEP = 1 / 8
LEVELS = (1, 3, 10, 30, 100, 300, 1000)
TEST_MS = (3, 10, 30)
FIXED = (60, 65, 70)
JS = (1, 2, 3, 5, 10, 30)
MIN_LAMBDA_FIXED = 3.0
QS = np.round(np.arange(0.0005, 1.0, 0.0005), 4)


def masses(delta, top_bits, kmin, kmax):
    """Model twins per grid cell of t = ln x for every B = p_k, k = kmin..kmax (cells i * delta)."""
    n = int(top_bits * LN2 / delta) + 3
    top = int(round(top_bits * LN2 / delta))
    G = np.zeros((n, n))
    G[0, 0] = 1.0
    G2 = np.empty_like(G)
    out = {}
    for k, q in enumerate(PRIMES[:kmax], start=1):
        da, db, cf = _arr(pair_terms_h(q, 1, n, delta), 3)
        _apply(G, G2, da, db, cf)
        G, G2 = G2, G
        if k >= kmin:
            out[k] = (q, (np.diagonal(G)[:top] / delta * math.exp(tail(q))).copy())
            print(f"k={k} B={q}", file=sys.stderr, flush=True)
    return out


class Tail:
    """Lambda(X) = expected twins above X; cell i holds t in [(i - 1/2) delta, (i + 1/2) delta)."""

    def __init__(self, mass, delta):
        self.delta = delta
        self.A = np.concatenate([np.cumsum(mass[::-1])[::-1], [0.0]])

    def lam(self, log2x):
        x = log2x * LN2 / self.delta + 0.5
        i = int(math.floor(x))
        f = x - i
        a0, a1 = self.A[i], self.A[i + 1]
        if a1 <= 0:
            return a0 * (1 - f)
        return math.exp((1 - f) * math.log(a0) + f * math.log(a1))

    def level(self, target):
        """log2 X with Lambda(X) = target."""
        i = int(np.searchsorted(-self.A, -target, side="right")) - 1
        a0, a1 = self.A[i], self.A[i + 1]
        f = (math.log(a0) - math.log(target)) / (math.log(a0) - math.log(a1))
        return ((i + f) - 0.5) * self.delta / LN2


def old_lam(grid, log2x):
    for (x0, a0), (x1, a1) in zip(grid, grid[1:]):
        if x0 <= log2x < x1:
            return math.exp(math.log(a0) + (math.log(a1) - math.log(a0)) * (log2x - x0) / (x1 - x0))
    return None


def simulate(tails, levels, lam_fixed, sims, seed, factor=1.0, chunk=10_000):
    """Nested Poisson simulation of the test statistics; returns dict stat -> array over runs."""
    ks = sorted(tails)
    thr = sorted({levels[k][m] for k in ks for m in TEST_MS} | set(map(float, FIXED)))
    idx = {v: j for j, v in enumerate(thr)}
    prev = np.zeros(len(thr))
    inc = []
    neg = 0.0
    for k in ks:
        cur = np.array([tails[k].lam(v) for v in thr])
        d = cur - prev
        mu = d - np.concatenate([d[1:], [0.0]])
        neg = min(neg, float(mu.min()))
        inc.append(np.clip(mu, 0, None) * factor)
        prev = cur
    inc = np.array(inc)
    band = {m: (poisson.ppf(0.025, m), poisson.ppf(0.975, m)) for m in TEST_MS}
    fixed_ks = {T: [k for k in ks if lam_fixed[k][T] >= MIN_LAMBDA_FIXED] for T in FIXED}
    rng = np.random.default_rng(seed)
    res = {key: [] for key in ["R_all", "R_pool", "frac_in_band"] + [f"R_{m}" for m in TEST_MS] + [f"R_fixed_{T}" for T in FIXED]}
    for s0 in range(0, sims, chunk):
        c = rng.poisson(inc, size=(min(chunk, sims - s0),) + inc.shape)
        N = np.cumsum(np.cumsum(c[:, :, ::-1], axis=2)[:, :, ::-1], axis=1)
        ratios = {m: np.stack([N[:, i, idx[levels[k][m]]] / m for i, k in enumerate(ks)], axis=1) for m in TEST_MS}
        inside = sum((ratios[m] * m >= band[m][0]) & (ratios[m] * m <= band[m][1]) for m in TEST_MS)
        res["R_all"].append(np.mean(np.concatenate([ratios[m] for m in TEST_MS], axis=1), axis=1))
        res["R_pool"].append(sum(ratios[m].sum(axis=1) * m for m in TEST_MS) / (len(ks) * sum(TEST_MS)))
        res["frac_in_band"].append(inside.sum(axis=1) / (len(ks) * len(TEST_MS)))
        for m in TEST_MS:
            res[f"R_{m}"].append(ratios[m].mean(axis=1))
        for T in FIXED:
            cols = [N[:, ks.index(k), idx[float(T)]] / lam_fixed[k][T] for k in fixed_ks[T]]
            res[f"R_fixed_{T}"].append(np.mean(np.stack(cols, axis=1), axis=1))
    return {key: np.concatenate(v) for key, v in res.items()}, neg, fixed_ks, band


def summary(a):
    return {"mean": float(a.mean()), "sd": float(a.std()),
            "quantiles": [[float(q), float(v)] for q, v in zip(QS, np.quantile(a, QS))]}


def check():
    m = masses(0.01, 110.0, K_MIN, K_MAX)
    i0 = int(round(60 * LN2 / 0.01))
    mine = float(m[46][1][i0:].sum() - m[25][1][i0:].sum())
    inc = json.loads((LAB / "stormer-increments/inc_pred_0.01.json").read_text())
    ref = sum(sum(r["inc_bins"][3:]) for r in inc["rows"] if r["k"] >= 26)
    ok = abs(mine - ref) < 1e-6 * ref
    print(f"Lambda_199(2^60) - Lambda_97(2^60) = {mine:.4f}, stormer-increments: {ref:.4f}, {'OK' if ok else 'MISMATCH'}")
    sys.exit(0 if ok else 1)


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("out", nargs="?", type=Path)
    ap.add_argument("--delta", type=float, default=0.005)
    ap.add_argument("--top-bits", type=float, default=120.0)
    ap.add_argument("--sims", type=int, default=200_000)
    ap.add_argument("--seed", type=int, default=20261012)
    ap.add_argument("--check", action="store_true")
    args = ap.parse_args()
    if args.check:
        check()
    t0 = time.time()
    tails = {k: Tail(mass, args.delta) for k, (q, mass) in masses(args.delta, args.top_bits, K_MIN, K_MAX).items()}
    t_grid = time.time() - t0
    old = {r["k"]: r for r in json.loads((LAB / "stormer-records-order-statistics/records_pred.json").read_text())["per_k"]}
    levels, lam_fixed, per_k = {}, {}, []
    for k, tl in tails.items():
        B = PRIMES[k - 1]
        levels[k] = {m: tl.level(m) for m in LEVELS}
        lam_fixed[k] = {T: tl.lam(T) for T in FIXED}
        o = old[k]
        grid, b = [], LOG2_START
        while b < args.top_bits - 1:
            grid.append([round(b, 4), tl.lam(b)])
            b += STEP
        per_k.append({
            "k": k, "B": B, "total_above_1e10": tl.lam(LOG2_START),
            "levels_log2": {str(m): v for m, v in levels[k].items()},
            "lambda_fixed": {str(T): v for T, v in lam_fixed[k].items()},
            "order_quantiles_log2": {str(j): [tl.level(gamma.ppf(1 - q, j)) for q in (0.05, 0.5, 0.95)] for j in JS},
            "vs_saddle": {
                "lambda_grid_at_old_levels": {str(m): tl.lam(o["levels_log2"][str(m)]) for m in TEST_MS},
                "lambda_ratio_fixed": {str(T): tl.lam(T) / old_lam(o["grid"], T) for T in FIXED},
                "level_shift_bits": {str(m): levels[k][m] - o["levels_log2"][str(m)] for m in TEST_MS},
            },
            "grid": grid,
        })
    t1 = time.time()
    null, neg, fixed_ks, band = simulate(tails, levels, lam_fixed, args.sims, args.seed)
    power = {}
    q99 = float(np.quantile(null["R_all"], 0.99))
    for F in (1.2, 1.3, 1.4):
        alt, _, _, _ = simulate(tails, levels, lam_fixed, args.sims // 4, args.seed + int(F * 10), factor=F)
        r = alt["R_all"]
        power[str(F)] = {"R_all_mean": float(r.mean()), "R_all_sd": float(r.std()),
                         "P_H1_verdict": float(np.mean((r >= 1.2) & (r >= q99))),
                         "P_H0_interval": float(np.mean((r >= np.quantile(null["R_all"], 0.025)) & (r <= np.quantile(null["R_all"], 0.975)))),
                         "R_pool_mean": float(alt["R_pool"].mean()),
                         "P_R_pool_above_null_q99": float(np.mean(alt["R_pool"] >= np.quantile(null["R_pool"], 0.99)))}
    out = {
        "delta": args.delta, "top_bits": args.top_bits, "step_bits": STEP, "test_ms": TEST_MS, "fixed_bits": FIXED,
        "per_k": per_k,
        "null": {key: summary(v) for key, v in null.items()},
        "null_min_increment_mass": neg,
        "fixed_ks": {str(T): v for T, v in fixed_ks.items()},
        "poisson_band_95": {str(m): list(map(float, v)) for m, v in band.items()},
        "power": power, "sims": args.sims, "seed": args.seed,
        "seconds": {"grid": round(t_grid, 1), "simulation": round(time.time() - t1, 1)},
    }
    args.out.write_text(json.dumps(out, indent=1))
    print(json.dumps(out["seconds"]), file=sys.stderr)


if __name__ == "__main__":
    main()
