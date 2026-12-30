#!/usr/bin/env python3
"""Square part of x(x + 1) in the far tail of smooth twins under the pair model on a grid (no data).

For the blind test MDs/30-insights/observations/stormer-tail-pell.md. Every smooth twin x, x + 1 gives
(2x + 1)^2 - D v^2 = 1 with D the squarefree part of x(x + 1). The measure is
M = ln D / ln(2x + 1): small M means much of x(x + 1) sits in squares. Question: do the twins in the far
tail, where the data have about 1.28 times more twins than the model (stormer-tail-grid), have a
smaller M than the model expects at their size?

Model: the pass of scripts/stormer_tail_grid_predict.py with a tilt. Every exponent vector gets the
extra weight e^(s ln D), so each prime power q^j in x or x + 1 carries e^(s [j odd] ln q). Three grids
are carried exactly: G (s = 0), G1 = dG/ds and G2 = d^2G/ds^2 at s = 0, so on the diagonal
G1 / G = E[ln D | ln x = t] and G2 / G - (G1 / G)^2 = Var[ln D | t] of the model. Primes above B only
carry exponent 0, so the tail factor exp(tail(B)) scales all three alike.

Per k = 25..46 (B = p_k): levels X_m as in stormer-tail-grid, mu_k(t) = E[M | t] and sd_k(t), the
model mean of M above X_30 ("tail"), between X_300 and X_30 ("control") and above X_10. The null
distribution of the test statistics comes from a nested Poisson simulation as in stormer-tail-grid:
the increment of every k is an independent Poisson process with its own mass, mean and variance of
ln D per cell (differences of the three grids), and M of a simulated twin is Gaussian with that mean
and variance (an approximation; the means do not depend on it, the shares below mu do).

--check: (1) the tagged prime terms equal pair_terms_h(q, 1) of twin_smooth_pair_grid.py; (2) G1 and
G2 against central finite differences of the tilted grid (B = 29, delta 0.05, x up to 2^40);
(3) the levels at delta 0.01 equal tail_pred_0.01.json of stormer-tail-grid.

--regions LO,HI,DEEP (default 300,30,10) moves the three regions: "control" between X_LO and X_HI,
"tail" above X_HI, "tail10" above X_DEEP. The default reproduces pell_pred_*.json of stormer-tail-pell
(all fields but the timings). Other values serve stormer-tail-pell-calibration, where the control band
is the measured one and the other two regions only shape the simulation.

Usage: stormer_tail_pell_predict.py OUT.json [--delta 0.01] [--top-bits 120] [--sims 50000] [--regions 300,30,10]
       stormer_tail_pell_predict.py --check
"""

import argparse
import json
import math
import sys
import time
from pathlib import Path

import numpy as np
from numba import njit

from lab_twin_smooth_ht import PRIMES
from stormer_tail_grid_predict import LN2, Tail
from twin_smooth_pair_grid import _apply, pair_terms_h
from twin_smooth_pair_saddle import tail

LAB = Path(__file__).resolve().parent.parent / "MDs/40-agents/lab"
K_MIN, K_MAX = 25, 46
LEVELS = (3, 10, 30, 300)
QS = np.round(np.arange(0.0005, 1.0, 0.0005), 4)
STATS = ("d_tail", "d_ctrl", "d_diff", "d_tail10", "f_tail", "f_ctrl", "f_diff")


def tagged_terms(q, n, delta):
    """pair_terms_h(q, 1) with the exponent j of q in x or x + 1 attached to every term."""
    lq = math.log(q)
    r = lambda k: int(round(k * lq / delta))
    base = q ** 1 / (q - 1) * q ** -0
    terms = [(r(0), r(0), base * (q - 2) / (q - 1), 0)]
    j = 1
    while r(j) < n:
        w = base * q ** (-j / 2)
        terms += [(r(j), r(0), w, j), (r(0), r(j), w, j)]
        j += 1
    assert [t[:3] for t in terms] == pair_terms_h(q, 1, n, delta), q
    return terms


def _arrays(terms, lq, power):
    """(da, db, coef * (ln q [j odd])^power), terms with a zero coefficient dropped."""
    sel = [t for t in terms if power == 0 or t[3] % 2]
    return (np.array([t[0] for t in sel], dtype=np.int64), np.array([t[1] for t in sel], dtype=np.int64),
            np.array([t[2] * ((lq if t[3] % 2 else 0.0) ** power) for t in sel], dtype=np.float64))


def moments(delta, top_bits, kmin, kmax):
    """Per k: masses m0, m1, m2 per cell (twins, sum of ln D, sum of ln^2 D), cells i * delta, up to top."""
    n = int(top_bits * LN2 / delta) + 3
    top = int(round(top_bits * LN2 / delta))
    G, G1, G2 = np.zeros((n, n)), np.zeros((n, n)), np.zeros((n, n))
    G[0, 0] = 1.0
    T, U, V = np.empty_like(G), np.empty_like(G), np.empty_like(G)
    out = {}
    for k, q in enumerate(PRIMES[:kmax], start=1):
        terms = tagged_terms(q, n, delta)
        lq = math.log(q)
        a0, a1, a2 = (_arrays(terms, lq, p) for p in (0, 1, 2))
        _apply(G2, T, *a0)
        _apply(G1, U, *a1)
        T += 2 * U
        _apply(G, U, *a2)
        T += U
        _apply(G1, U, *a0)
        _apply(G, V, *a1)
        U += V
        _apply(G, V, *a0)
        G, V = V, G
        G1, U = U, G1
        G2, T = T, G2
        if k >= kmin:
            f = math.exp(tail(q)) / delta
            out[k] = (q, *(np.diagonal(A)[:top] * f for A in (G, G1, G2)))
            print(f"k={k} B={q}", file=sys.stderr, flush=True)
    return out


def tilted_diag(delta, top_bits, kmax, s):
    n = int(top_bits * LN2 / delta) + 3
    G = np.zeros((n, n))
    G[0, 0] = 1.0
    out = np.empty_like(G)
    for q in PRIMES[:kmax]:
        lq = math.log(q)
        terms = tagged_terms(q, n, delta)
        da, db, cf = _arrays(terms, lq, 0)
        cf = cf * np.array([math.exp(s * lq) if t[3] % 2 else 1.0 for t in terms])
        _apply(G, out, da, db, cf)
        G, out = out, G
    return np.diagonal(G).copy()


def check():
    d, top, kmax, s = 0.05, 40.0, 10, 1e-4
    m = moments(d, top, kmax, kmax)[kmax]
    n_top = int(round(top * LN2 / d))
    tp, t0, tm = (tilted_diag(d, top, kmax, v)[:n_top] for v in (s, 0.0, -s))
    f = math.exp(tail(PRIMES[kmax - 1])) / d
    sel = t0 > 1e-12 * t0.max()
    e1 = np.max(np.abs(((tp - tm) / (2 * s))[sel] * f / m[2][sel] - 1))
    e2 = np.max(np.abs(((tp - 2 * t0 + tm) / s ** 2)[sel] * f / m[3][sel] - 1))
    e0 = np.max(np.abs(t0[sel] * f / m[1][sel] - 1))
    ok12 = e0 < 1e-12 and e1 < 1e-4 and e2 < 1e-3
    print(f"G vs untilted: {e0:.2e}, G1 vs finite difference: {e1:.2e}, G2: {e2:.2e}, {'OK' if ok12 else 'MISMATCH'}")
    ref = {r["k"]: r["levels_log2"] for r in json.loads((LAB / "stormer-tail-grid/tail_pred_0.01.json").read_text())["per_k"]}
    mo = moments(0.01, 120.0, K_MIN, K_MAX)
    err = max(abs(Tail(mo[k][1], 0.01).level(m_) - ref[k][str(m_)]) for k in mo for m_ in LEVELS)
    ok3 = err < 1e-9
    print(f"levels vs tail_pred_0.01.json: max |diff| = {err:.2e} bits, {'OK' if ok3 else 'MISMATCH'}")
    sys.exit(0 if ok12 and ok3 else 1)


@njit(cache=True)
def _simulate(sims, seed, inc_lo, inc_cum, inc_tot, inc_a, inc_sd, mu, cut_ctrl, cut_tail, cut_t10, out):
    """Nested Poisson simulation. inc_*: per increment cells from inc_lo[i] up (cumulative probabilities,
    total mass, mean and sd of M per cell); mu[k, cell]; cut_* = first cell of each region for k."""
    np.random.seed(seed)
    nk = mu.shape[0]
    ncell = inc_a.shape[1]
    for s in range(sims):
        acc = np.zeros((nk, 8))
        for i in range(nk):
            npts = np.random.poisson(inc_tot[i])
            for _ in range(npts):
                u = np.random.random() * inc_cum[i, ncell - 1]
                c = np.searchsorted(inc_cum[i], u, side="right")
                if c >= ncell:
                    c = ncell - 1
                m = inc_a[i, c] + inc_sd[i, c] * np.random.standard_normal()
                for k in range(i, nk):
                    if c < cut_ctrl[k]:
                        continue
                    dm = m - mu[k, c]
                    low = 1.0 if dm < 0 else 0.0
                    if c >= cut_tail[k]:
                        acc[k, 0] += dm
                        acc[k, 1] += 1
                        acc[k, 2] += low
                        if c >= cut_t10[k]:
                            acc[k, 6] += dm
                            acc[k, 7] += 1
                    else:
                        acc[k, 3] += dm
                        acc[k, 4] += 1
                        acc[k, 5] += low
        tot = acc.sum(axis=0)
        dt = tot[0] / max(tot[1], 1)
        dc = tot[3] / max(tot[4], 1)
        ft = tot[2] / max(tot[1], 1)
        fc = tot[5] / max(tot[4], 1)
        out[s, 0], out[s, 1], out[s, 2] = dt, dc, dt - dc
        out[s, 3] = tot[6] / max(tot[7], 1)
        out[s, 4], out[s, 5], out[s, 6] = ft, fc, ft - fc


def summary(a):
    return {"mean": float(a.mean()), "sd": float(a.std()),
            "quantiles": [[float(q), float(v)] for q, v in zip(QS, np.quantile(a, QS))]}


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("out", nargs="?", type=Path)
    ap.add_argument("--delta", type=float, default=0.01)
    ap.add_argument("--top-bits", type=float, default=120.0)
    ap.add_argument("--sims", type=int, default=50_000)
    ap.add_argument("--seed", type=int, default=20261012)
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--regions", default="300,30,10")
    args = ap.parse_args()
    if args.check:
        check()
    r_lo, r_hi, r_deep = (int(v) for v in args.regions.split(","))
    levels = LEVELS + tuple(m for m in (r_lo, r_hi, r_deep) if m not in LEVELS)
    d = args.delta
    t0 = time.time()
    mo = moments(d, args.top_bits, K_MIN, K_MAX)
    t_grid = time.time() - t0
    ks = sorted(mo)
    ncell = len(mo[ks[0]][1])
    den = np.arange(ncell) * d + LN2
    per_k, mu, sd = [], np.zeros((len(ks), ncell)), np.zeros((len(ks), ncell))
    cuts = {m: np.zeros(len(ks), dtype=np.int64) for m in (r_lo, r_hi, r_deep)}
    for ik, k in enumerate(ks):
        B, m0, m1, m2 = mo[k]
        tl = Tail(m0, d)
        lev = {m: tl.level(m) for m in levels}
        ok = m0 > 0
        mu[ik, ok] = m1[ok] / m0[ok] / den[ok]
        sd[ik, ok] = np.sqrt(np.clip(m2[ok] / m0[ok] - (m1[ok] / m0[ok]) ** 2, 0, None)) / den[ok]
        for m in cuts:
            cuts[m][ik] = int(math.ceil(lev[m] * LN2 / d))  # first cell whose center lies above the level

        def region(a, b):
            w = m0[a:b]
            return {"mass": float(w.sum()), "mean_M": float((m1[a:b] / den[a:b]).sum() / w.sum()),
                    "sd_M_per_twin": float(np.sqrt((m2[a:b] / den[a:b] ** 2).sum() / w.sum()
                                                   - ((m1[a:b] / den[a:b]).sum() / w.sum()) ** 2))}
        per_k.append({"k": k, "B": B, "levels_log2": {str(m): v for m, v in lev.items()},
                      f"tail_above_X{r_hi}": region(cuts[r_hi][ik], ncell),
                      f"control_X{r_lo}_X{r_hi}": region(cuts[r_lo][ik], cuts[r_hi][ik]),
                      f"tail_above_X{r_deep}": region(cuts[r_deep][ik], ncell),
                      "mu_grid": [[round(b, 3), float(mu[ik, int(round(b * LN2 / d))]), float(sd[ik, int(round(b * LN2 / d))])]
                                  for b in np.arange(34.0, args.top_bits - 1, 1.0)]})
    # increments: the k = 25 population, then the twins new at each p_k
    inc_cum = np.zeros((len(ks), ncell))
    inc_tot = np.zeros(len(ks))
    inc_a = np.zeros((len(ks), ncell))
    inc_sd = np.zeros((len(ks), ncell))
    neg = 0.0
    prev = None
    for ik, k in enumerate(ks):
        cur = mo[k][1:]
        dm = [c - p for c, p in zip(cur, prev)] if prev is not None else list(cur)
        prev = cur
        lo = cuts[r_lo][ik]
        w = np.where(np.arange(ncell) >= lo, dm[0], 0.0)
        neg = min(neg, float(w.min()))
        w = np.clip(w, 0, None)
        okc = w > 1e-300
        inc_a[ik, okc] = dm[1][okc] / w[okc] / den[okc]
        inc_sd[ik, okc] = np.sqrt(np.clip(dm[2][okc] / w[okc] - (dm[1][okc] / w[okc]) ** 2, 0, None)) / den[okc]
        inc_cum[ik] = np.cumsum(w)
        inc_tot[ik] = w.sum()
    t1 = time.time()
    res = np.zeros((args.sims, len(STATS)))
    _simulate(args.sims, args.seed, cuts[r_lo], inc_cum, inc_tot, inc_a, inc_sd, mu, cuts[r_lo], cuts[r_hi], cuts[r_deep], res)
    out = {"delta": d, "top_bits": args.top_bits, "measure": "M = ln D / ln(2x + 1), D squarefree part of x(x + 1)",
           "per_k": per_k, "null": {s: summary(res[:, j]) for j, s in enumerate(STATS)},
           "null_min_increment_mass": neg, "sims": args.sims, "seed": args.seed,
           **({"regions": [r_lo, r_hi, r_deep]} if (r_lo, r_hi, r_deep) != (300, 30, 10) else {}),
           "seconds": {"grid": round(t_grid, 1), "simulation": round(time.time() - t1, 1)}}
    args.out.write_text(json.dumps(out, indent=1))
    print(json.dumps(out["seconds"]), file=sys.stderr)


if __name__ == "__main__":
    main()
