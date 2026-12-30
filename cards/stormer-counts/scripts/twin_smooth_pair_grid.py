#!/usr/bin/env python3
"""The pair model for n, n + 1 computed on a grid, without the saddle-point approximation (no data).

Replaces the estimator of scripts/twin_smooth_pair_dp.py, twin_smooth_pair_dp_predict.py and
twin_smooth_pair_dp_large_y.py (T-019 in MDs/00-system/2026-10-09-infra-todo.md). Those smooth the grid
with mean(G) / mean(g)^2 over +-w cells. G grows roughly like g^2, so that ratio is biased upwards by
about exp((2 beta^2 - alpha^2) Var), 0.2-0.3 % at delta = 0.01, w = 10. Here S is either the mean of
G / g^2 over the cells, or a ratio of integrals, which is what the measurements do:

  pairs in [x0, x1)          = int G(t, t) e^-t dt     (pair density per unit n is G(t, t) / x^2)
  independent pairs (d^2 dx) = int g(t)^2 e^-t dt
  S over [x0, x1)            = ratio of the two, like S = sum C / sum (A B / N) in the lab scripts.

g and G are the same weighted counts of exponent vectors as in scripts/twin_smooth_pair_dp.py, with
each prime power k ln p rounded to the grid separately. Here every vector also carries the exact weight
e^(-S(v) / 2), S(v) = sum v_p ln p. Then G e^-t and g^2 e^-t come out of the grid with the true t, not
the rounded one. Rounding still moves each number by a few cells, so counts over a decade change by
about 0.3-0.5 % between grid widths (B = 150, 10^6-10^10, delta 0.0025-0.02). The same shift sits in g and
in G, so S, their ratio, changes by under 0.05 %. Run counts at two grid widths and report the spread.

Modes:
  fixed   fixed y, quarter decades: S per cell (as in twin-smooth-pair-saddle)
  rel     y = x^t at the mean ln n of a quarter decade: S as a mean of G / g^2 (as in smooth-pairs-grid-model)
  counts  fixed B, model counts of B-smooth twins per decade (as in twin-smooth-complete-lists)
  cells   like rel, for many quarter decades and t at once, with other local factors (--variant):
          h<N>  pairs n, n + N: for q^e || N the factor F_q of scripts/pair_h_smooth_predict.py,
                coefficients (x1 x2)^k for k < e, then (x1 x2)^e (lambda0' + lambda1' (A1 + A2));
                h1 is the plain pair model (same numbers as rel)
          pm1   p - 1 = 2m and p + 1 = 2(m + 1) both smooth for a prime p: factors Lambda0, Lambda1 for the
                pair and mu0, mu1 for the single number of scripts/pm1_joint_smooth_predict.py,
                S_prime = 2 G'(t, t) / g'(t)^2 at ln m = ln p - ln 2, y = p^t
          One pass over the primes in increasing order, the diagonal is read off at each y on the way.
          The cell update is a numba kernel, so a full set of 20 cells takes about a minute.
          By default every cell averages G / g^2 over +-w grid cells in ln x at one y. At u = 1/t = 2
          S is close to linear in the window width, so that mean is biased (about -0.0002 to -0.0003
          at t = 0.5, w = 10, delta = 0.01). --local-y reads each of the 2w + 1 grid cells at its own
          threshold y = n^t, as in the data, so the window keeps u fixed; the old mode is unchanged.

Usage:
  twin_smooth_pair_grid.py fixed OUT.json --ys 80,300,3000,30000 --lo 8 --hi 10 [--delta 0.01]
  twin_smooth_pair_grid.py rel OUT.json --lo 10 --ts 0.35,0.4,0.45,0.5 [--delta 0.01 --w 10]
  twin_smooth_pair_grid.py counts OUT.json --bs 150,200 --dec-lo 6 --dec-hi 28 [--delta 0.02]
  twin_smooth_pair_grid.py cells OUT.json --variant h6 --los 9,9.25,9.5,9.75 --ts 0.25,0.3,0.35,0.4,0.5 [--local-y]
"""

import argparse
import json
import math
import sys

import numpy as np
from numba import njit, prange

from lab_twin_smooth_ht import PRIMES
from twin_smooth_pair_saddle import s_pair, tail



def single_dp(primes, n, delta):
    g = np.zeros(n)
    g[0] = 1.0
    for p in primes:
        lp = math.log(p)
        add = np.zeros(n)
        k = 1
        while (r := int(round(k * lp / delta))) < n:
            add[r:] += g[:n - r] * p ** (-k / 2)
            k += 1
        g = g + add
    return g


def pair_dp(primes, n, delta):
    G = np.zeros((n, n))
    G[0, 0] = 1.0
    for p in primes:
        lp = math.log(p)
        lam0 = p * (p - 2) / (p - 1) ** 2
        lam1 = p / (p - 1)
        add = np.zeros((n, n))
        k = 1
        while (r := int(round(k * lp / delta))) < n:
            wk = p ** (-k / 2)
            add[r:, :] += G[:n - r, :] * wk
            add[:, r:] += G[:, :n - r] * wk
            k += 1
        G = lam0 * G + lam1 * add
    return G


def densities(y, t_max, delta):
    """g(t) e^(-t/2) and G(t, t) e^-t as densities per unit t, on cells t_i = i * delta."""
    ps = [p for p in PRIMES if p <= y]
    n = int(t_max / delta) + 2
    g = single_dp(ps, n, delta) / delta
    G = pair_dp(ps, n, delta) * math.exp(tail(y))
    return g, np.diagonal(G).copy() / delta ** 2


def integrals(g, Gd, l0, l1, delta):
    """int G(t, t) e^-t dt and int g(t)^2 e^-t dt over [l0, l1) in t = ln n (weights already in g, Gd)."""
    i0, i1 = int(round(l0 / delta)), int(round(l1 / delta))
    return float(Gd[i0:i1].sum() * delta), float((g[i0:i1] ** 2).sum() * delta)


def mean_ln(e0, e1):
    a, b = 10 ** e0, 10 ** e1
    return (b * math.log(b) - b - a * math.log(a) + a) / (b - a)


def fixed(args):
    out = {"delta": args.delta, "y": {}}
    l10 = math.log(10)
    edges = np.arange(args.lo, args.hi + 1e-9, 0.25)
    for y in (int(v) for v in args.ys.split(",")):
        g, Gd = densities(y, args.hi * l10 + 0.5, args.delta)
        rows = []
        for e0 in edges[:-1]:
            pairs, indep = integrals(g, Gd, e0 * l10, (e0 + 0.25) * l10, args.delta)
            lnx = mean_ln(e0, e0 + 0.25)
            rows.append({"lo": float(e0), "S_grid": pairs / indep, "S_pair": s_pair(lnx, y)[2]})
        out["y"][str(y)] = rows
        print(y, rows, file=sys.stderr, flush=True)
        json.dump(out, open(args.out, "w"), indent=1)


def rel(args):
    lnx = mean_ln(args.lo, args.lo + 0.25)
    out = {"lo": args.lo, "mean_ln_n": lnx, "delta": args.delta, "w": args.w, "t": {}}
    for t in (float(v) for v in args.ts.split(",")):
        y = math.exp(t * lnx)
        g, Gd = densities(y, lnx + 1.0, args.delta)
        i = int(round(lnx / args.delta))
        ks = range(i - args.w, i + args.w + 1)
        s = float(np.mean([Gd[k] / g[k] ** 2 for k in ks]))
        out["t"][str(t)] = {"y": y, "S_grid": s, "S_pair": s_pair(lnx, y)[2]}
        print(t, out["t"][str(t)], file=sys.stderr, flush=True)
        json.dump(out, open(args.out, "w"), indent=1)


def counts(args):
    out = {"delta": args.delta, "per_B": {}}
    l10 = math.log(10)
    for B in (int(v) for v in args.bs.split(",")):
        g, Gd = densities(B, (args.dec_hi + 1) * l10 + 0.5, args.delta)
        per_dec = {}
        for dec in range(args.dec_lo, args.dec_hi + 1):
            pairs, indep = integrals(g, Gd, dec * l10, (dec + 1) * l10, args.delta)
            per_dec[dec] = {"model": pairs, "indep": indep}
        out["per_B"][str(B)] = per_dec
        print(B, {d: round(v["model"], 1) for d, v in per_dec.items()}, file=sys.stderr, flush=True)
        json.dump(out, open(args.out, "w"), indent=1)


@njit(parallel=True, cache=True)
def _apply(G, out, da, db, coef):
    """out[i, j] = sum_t coef[t] G[i - da[t], j - db[t]] (terms outside the array are zero)."""
    n = G.shape[0]
    for i in prange(n):
        for j in range(n):
            v = 0.0
            for t in range(coef.shape[0]):
                a, b = i - da[t], j - db[t]
                if a >= 0 and b >= 0:
                    v += coef[t] * G[a, b]
            out[i, j] = v


@njit(cache=True)
def _apply1(g, out, da, coef):
    n = g.shape[0]
    for i in range(n):
        v = 0.0
        for t in range(coef.shape[0]):
            a = i - da[t]
            if a >= 0:
                v += coef[t] * g[a]
        out[i] = v


def vq(h, q):
    e = 0
    while h % q == 0:
        h //= q
        e += 1
    return e


def pair_terms_h(q, h, n, delta):
    """Shift pairs and weights of F_q(x1, x2) q^-(k1+k2)/2 for pairs n, n + h, as in pair_dp for h = 1."""
    lq = math.log(q)
    r = lambda k: int(round(k * lq / delta))
    e = vq(h, q)
    terms = [(r(k), r(k), q ** (k + 1) / (q - 1) * q ** -k) for k in range(e)]
    if r(e) >= n:
        return terms
    base = q ** (e + 1) / (q - 1) * q ** -e
    terms.append((r(e), r(e), base * (q - 2) / (q - 1)))
    j = 1
    while r(e + j) < n:
        w = base * q ** (-j / 2)
        terms += [(r(e + j), r(e), w), (r(e), r(e + j), w)]
        j += 1
    return terms


def pair_terms_pm1(q, n, delta):
    lq = math.log(q)
    l0, l1 = (0.0, 4.0) if q == 2 else (q * q * (q - 3) / (q - 1) ** 3, q * q / (q - 1) ** 2)
    terms = [(0, 0, l0)]
    k = 1
    while (r := int(round(k * lq / delta))) < n:
        w = l1 * q ** (-k / 2)
        terms += [(r, 0, w), (0, r, w)]
        k += 1
    return terms


def single_terms(q, n, delta, m0=1.0, m1=1.0):
    lq = math.log(q)
    terms = [(0, m0)]
    k = 1
    while (r := int(round(k * lq / delta))) < n:
        terms.append((r, m1 * q ** (-k / 2)))
        k += 1
    return terms


def _arr(terms, cols):
    return tuple(np.array([t[c] for t in terms], dtype=np.int64 if c < cols - 1 else np.float64)
                 for c in range(cols))


def cell_list(los, ts, variant):
    cells = []
    for lo in los:
        lnp = mean_ln(lo, lo + 0.25)
        lnx = lnp - math.log(2) if variant == "pm1" else lnp
        for t in ts:
            cells.append({"lo": lo, "t": t, "lnx": lnx, "y": math.exp(t * lnp)})
    return cells


def _local_reads(cells, delta, w):
    """One read per grid cell k of every cell, at y = exp(t ln n) for that k (ln n = k delta + ln n - ln x)."""
    reads = []
    for c in cells:
        k0 = int(round(c["lnx"] / delta))
        shift = math.log(c["y"]) / c["t"] - c["lnx"]
        for k in range(k0 - w, k0 + w + 1):
            reads.append((math.exp(c["t"] * (k * delta + shift)), c, k))
    reads.sort(key=lambda r: r[0])
    return reads


def run_cells(cells, variant, delta, w, local_y=False):
    """S for every cell from one pass over the primes; cells are dicts with lnx and y, filled in place."""
    h = None if variant == "pm1" else int(variant[1:])
    n = int(max(c["lnx"] for c in cells) / delta) + w + 3
    allp = np.array(PRIMES, dtype=np.float64)
    if variant == "pm1":
        lp0 = np.where(allp > 3, np.log(np.maximum(allp * allp * (allp - 3), 1) / (allp - 1) ** 3), 0.0)
        ls0 = np.where(allp > 2, np.log(allp * (allp - 2) / (allp - 1) ** 2), 0.0)
    else:
        e = np.array([vq(h, int(q)) for q in allp[:20]] + [0] * (len(allp) - 20))
        lp0 = np.where(e > 0, np.log(allp / (allp - 1)),
                       np.where(allp > 2, np.log(allp * (allp - 2) / (allp - 1) ** 2), 0.0))
        ls0 = np.zeros_like(allp)
    # suffix sums: tail over primes q > y
    tp = np.concatenate([np.cumsum(lp0[::-1])[::-1], [0.0]])
    ts_ = np.concatenate([np.cumsum(ls0[::-1])[::-1], [0.0]])
    G = np.zeros((n, n))
    G[0, 0] = 1.0
    G2 = np.empty_like(G)
    g = np.zeros(n)
    g[0] = 1.0
    gc = g.copy()
    tmp = np.empty(n)
    pending = sorted(cells, key=lambda c: c["y"])
    idx = 0
    reads = _local_reads(cells, delta, w) if local_y else []
    acc = {}
    ridx = 0
    if local_y:
        idx = len(pending)
    for i, q in enumerate(PRIMES):
        while ridx < len(reads) and reads[ridx][0] < q:
            _, c, k = reads[ridx]
            Gt = math.exp(tp[i])
            a = acc.setdefault(id(c), (c, {}))[1]
            if variant == "pm1":
                gt = math.exp(ts_[i])
                a.setdefault("S_grid", []).append(2 * G[k, k] * Gt / (gc[k] * gt) ** 2)
                a.setdefault("T_grid", []).append(gc[k] * gt / g[k])
                a.setdefault("S_cond_grid", []).append(G[k, k] * Gt / g[k] ** 2)
            else:
                a.setdefault("S_grid", []).append(G[k, k] * Gt / g[k] ** 2)
            ridx += 1
        while idx < len(pending) and pending[idx]["y"] < q:
            c = pending[idx]
            k0 = int(round(c["lnx"] / delta))
            ks = range(k0 - w, k0 + w + 1)
            Gt = math.exp(tp[i])
            if variant == "pm1":
                gt = math.exp(ts_[i])
                c["S_grid"] = float(np.mean([2 * G[k, k] * Gt / (gc[k] * gt) ** 2 for k in ks]))
                c["T_grid"] = float(np.mean([gc[k] * gt / g[k] for k in ks]))
                c["S_cond_grid"] = float(np.mean([G[k, k] * Gt / g[k] ** 2 for k in ks]))
            else:
                c["S_grid"] = float(np.mean([G[k, k] * Gt / g[k] ** 2 for k in ks]))
            idx += 1
        if idx == len(pending) and ridx == len(reads):
            break
        if variant == "pm1":
            da, db, cf = _arr(pair_terms_pm1(q, n, delta), 3)
            m0, m1 = (2.0, 2.0) if q == 2 else (q * (q - 2) / (q - 1) ** 2, q / (q - 1))
            sa, sc = _arr(single_terms(q, n, delta, m0, m1), 2)
            _apply1(gc, tmp, sa, sc)
            gc, tmp = tmp, gc
        else:
            da, db, cf = _arr(pair_terms_h(q, h, n, delta), 3)
        _apply(G, G2, da, db, cf)
        G, G2 = G2, G
        sa, sc = _arr(single_terms(q, n, delta), 2)
        out1 = np.empty(n)
        _apply1(g, out1, sa, sc)
        g = out1
    assert idx == len(pending) and ridx == len(reads), "y beyond the prime table"
    for c, a in acc.values():
        for key, vals in a.items():
            c[key] = float(np.mean(vals))
    return cells


def cells(args):
    los = [float(v) for v in args.los.split(",")]
    ts = [float(v) for v in args.ts.split(",")]
    cl = run_cells(cell_list(los, ts, args.variant), args.variant, args.delta, args.w, args.local_y)
    out = {"variant": args.variant, "delta": args.delta, "w": args.w, "cells": cl}
    if args.local_y:
        out["local_y"] = True
    json.dump(out, open(args.out, "w"), indent=1)
    for c in cl:
        print(c["lo"], c["t"], round(c["S_grid"], 5), file=sys.stderr)


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("mode", choices=("fixed", "rel", "counts", "cells"))
    ap.add_argument("out")
    ap.add_argument("--delta", type=float)
    ap.add_argument("--ys", default="80,300,3000,30000")
    ap.add_argument("--lo", type=float, default=8.0)
    ap.add_argument("--hi", type=float, default=10.0)
    ap.add_argument("--ts", default="0.35,0.4,0.45,0.5")
    ap.add_argument("--w", type=int, default=10)
    ap.add_argument("--bs", default="150,200")
    ap.add_argument("--dec-lo", type=int, default=6)
    ap.add_argument("--dec-hi", type=int, default=28)
    ap.add_argument("--variant", default="h1")
    ap.add_argument("--los", default="9,9.25,9.5,9.75")
    ap.add_argument("--local-y", action="store_true")
    args = ap.parse_args()
    if args.delta is None:
        args.delta = 0.02 if args.mode == "counts" else 0.01
    {"fixed": fixed, "rel": rel, "counts": counts, "cells": cells}[args.mode](args)


if __name__ == "__main__":
    main()
