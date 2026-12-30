#!/usr/bin/env python3
"""Null distribution of the dispersion index of smooth twins in the far tail (no data).

For the blind test MDs/30-insights/observations/stormer-tail-dispersion.md. The far-tail excess in
stormer-tail-grid (1.21 / 1.38 / 1.64 at m = 30 / 10 / 3) grows towards the end of the distribution,
which fits an underestimated variance (clustered twins) as well as a shifted mean. This script fixes,
before any count is looked at, the null distribution of a dispersion index that separates the two.

Cells are disjoint, so under the nested Poisson model of stormer-tail-grid they are independent:
cell (k, b) = twins new at k (smooth for p_k, not for p_(k-1)), k = 26..46, with log2 x in band b of the
levels of B = p_k: b0 = (X_3, inf), b1 = (X_10, X_3], b2 = (X_30, X_10], b3 = (X_100, X_30],
b4 = (X_300, X_100], b5 = (X_1000, X_300]. Expected count
  mu(k, b) = [Lambda_k(lo) - Lambda_k(hi)] - [Lambda_(k-1)(lo) - Lambda_(k-1)(hi)],
with Lambda read off the grids of MDs/40-agents/lab/stormer-tail-grid/tail_pred_0.005.json (step 1/8 bit,
log-linear interpolation; the levels X_m are the ones in that file).

Dispersion index of a group of cells (tail = b0..b2, mid = b3, control = b4..b5):
  F_b = sum_k n / sum_k mu (one per band),  D = sum (n - F_b mu)^2 / (F_b mu) / (cells - bands).
F_b absorbs an excess in each band (also the profile 1.6 / 1.4 / 1.2 of stormer-tail-grid), so a shifted
mean leaves D near 1 and clustering raises it.
Null: independent Poisson(mu). Power: compound Poisson, each event a cluster of 1 or 2 twins, with the
share of doubles set so that Var / E = 1.5 or 2 (same mean), Poisson with the tail mean times 1.4, and
Poisson with the excess profile of stormer-tail-grid per band (1.64, 1.27, 1.13 for b0, b1, b2, from the
cumulative ratios 1.64 / 1.38 / 1.21 at m = 3 / 10 / 30).

Usage: stormer_tail_dispersion_predict.py OUT.json [--sims 200000]
"""

import argparse
import json
import math
from pathlib import Path

import numpy as np

LAB = Path(__file__).resolve().parent.parent / "MDs/40-agents/lab"
K_MIN, K_MAX = 26, 46
MS = ("3", "10", "30", "100", "300", "1000")
GROUPS = {"tail": (0, 1, 2), "mid": (3,), "control": (4, 5)}
QS = np.round(np.arange(0.0005, 1.0, 0.0005), 4)


def lam(grid, log2x):
    """Lambda at log2 x by log-linear interpolation of the grid [[log2 X, Lambda], ...]."""
    xs = [g[0] for g in grid]
    i = int(np.searchsorted(xs, log2x, side="right")) - 1
    (x0, a0), (x1, a1) = grid[i], grid[i + 1]
    if a1 <= 0:
        return a0 * (x1 - log2x) / (x1 - x0)
    return math.exp(math.log(a0) + (math.log(a1) - math.log(a0)) * (log2x - x0) / (x1 - x0))


def band_edges(row):
    lv = [row["levels_log2"][m] for m in MS]
    return [(lv[0], math.inf)] + [(lv[i + 1], lv[i]) for i in range(len(lv) - 1)]


def expected(pred):
    rows = {r["k"]: r for r in pred["per_k"]}
    mu = np.zeros((K_MAX - K_MIN + 1, len(MS)))
    for i, k in enumerate(range(K_MIN, K_MAX + 1)):
        for b, (lo, hi) in enumerate(band_edges(rows[k])):
            def mass(r):
                top = 0.0 if hi == math.inf else lam(r["grid"], hi)
                return lam(r["grid"], lo) - top
            mu[i, b] = mass(rows[k]) - mass(rows[k - 1])
    return mu


def dispersion(n, mu, cols):
    """D for the cells in columns cols, one F per band; n has shape (..., K, bands)."""
    nn = n[..., cols]
    m = mu[:, cols]
    F = nn.sum(axis=-2) / m.sum(axis=0)
    Fm = np.maximum(F[..., None, :] * m, 1e-300)
    D = ((nn - Fm) ** 2 / Fm).sum(axis=(-2, -1)) / (m.size - len(cols))
    return D, nn.sum(axis=(-2, -1)) / m.sum()


def simulate(mu, sims, rng, double_share=0.0, tail_factor=1.0, band_factors=None, chunk=20_000):
    out = {g: [] for g in GROUPS}
    out.update({f"F_{g}": [] for g in GROUPS})
    lam_ = mu.copy()
    lam_[:, list(GROUPS["tail"])] *= tail_factor
    if band_factors:
        lam_[:, :len(band_factors)] *= np.array(band_factors)
    for s0 in range(0, sims, chunk):
        size = (min(chunk, sims - s0),) + mu.shape
        if double_share > 0:
            ev = rng.poisson(lam_ / (1 + double_share), size=size)
            n = ev + rng.binomial(ev, double_share)
        else:
            n = rng.poisson(lam_, size=size)
        for g, cols in GROUPS.items():
            D, F = dispersion(n, mu, list(cols))
            out[g].append(D)
            out[f"F_{g}"].append(F)
    return {key: np.concatenate(v) for key, v in out.items()}


def summary(a):
    return {"mean": float(a.mean()), "sd": float(a.std()),
            "quantiles": [[float(q), float(v)] for q, v in zip(QS, np.quantile(a, QS))]}


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("out", type=Path)
    ap.add_argument("--sims", type=int, default=200_000)
    ap.add_argument("--seed", type=int, default=20261013)
    args = ap.parse_args()
    pred = json.loads((LAB / "stormer-tail-grid/tail_pred_0.005.json").read_text())
    mu = expected(pred)
    rng = np.random.default_rng(args.seed)
    null = simulate(mu, args.sims, rng)
    q99 = {g: float(np.quantile(null[g], 0.99)) for g in GROUPS}
    q975 = {g: float(np.quantile(null[g], 0.975)) for g in GROUPS}
    power = {}
    for name, kw in {"var_over_mean_1.5": {"double_share": 1 / 3}, "var_over_mean_2": {"double_share": 1.0},
                     "tail_mean_x1.4": {"tail_factor": 1.4},
                     "tail_profile": {"band_factors": (1.64, 1.27, 1.13)}}.items():
        alt = simulate(mu, args.sims // 4, rng, **kw)
        power[name] = {g: {"D_mean": float(alt[g].mean()), "P_above_null_q99": float(np.mean(alt[g] >= q99[g])),
                           "P_above_null_q975": float(np.mean(alt[g] >= q975[g]))} for g in GROUPS}
    out = {"k_range": [K_MIN, K_MAX], "bands_m": MS, "groups": GROUPS,
           "mu": mu.tolist(), "mu_min": float(mu.min()),
           "mu_sum_per_band": dict(zip(MS, map(float, mu.sum(axis=0)))),
           "null": {key: summary(v) for key, v in null.items()},
           "null_q99": q99, "null_q975": q975, "power": power, "sims": args.sims, "seed": args.seed}
    args.out.write_text(json.dumps(out, indent=1))
    print(json.dumps({"mu_sum_per_band": out["mu_sum_per_band"], "mu_min": out["mu_min"], "q99": q99,
                      "q025_975": {g: [float(np.quantile(null[g], 0.025)), q975[g]] for g in GROUPS},
                      "power": power}, indent=1))


if __name__ == "__main__":
    main()
