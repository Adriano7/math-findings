#!/usr/bin/env python3
"""Number of large prime factors of x(x + 1) for smooth twins under the pair model on a grid (no data).

For the blind test MDs/30-insights/observations/stormer-tail-large-factors.md. The pair model treats the
exponents of every prime q <= B as independent (local factors per q). In the far tail (x ~ 2^60-2^90,
u = ln x / ln B ~ 12-14) both numbers need many factors close to B. Question: do the tail twins carry
more prime factors q >= B/10 than the model expects at their size?

Weight of a twin: w = number of prime factors q >= B/10 of x(x + 1), with multiplicity ("mult") or
without ("distinct"). The pass of scripts/stormer_tail_pell_predict.py with a tilt e^(s w): every prime
power q^j in x or x + 1 carries e^(s w(q, j)). Three grids are carried exactly: G, G1 = dG/ds, G2 at s = 0,
so on the diagonal G1 / G = E[w | t] and G2 / G - (G1 / G)^2 = Var[w | t].

"Large" depends on B: q >= B/10. For B = 97..199 only q = 11, 13, 17, 19 change status, so the k split into
5 groups with the same status of every prime; each group is one pass (from the first prime), read off at
its k and at k - 1, so the increment of k (twins with largest prime factor p_k) has the weights of B = p_k.

Per k = 26..46: levels X_m (from G, the same as stormer-tail-grid at the same delta) and, for the twins new
at k, per cell the mass, E[w] and Var[w]; region means of w for the bands > X_10, > X_30, X_300-X_30,
X_1000-X_300. The measurement conditions on the observed sizes: z = sum (w - E[w | t]) / sqrt(sum Var[w | t]).

--check: (1) G1, G2 against central finite differences of the tilted grid (B = 29, delta 0.05, 2^40);
(2) levels at delta 0.01 equal tail_pred_0.01.json of stormer-tail-grid; (3) E[w] of all twins with
x < 10^6 for B = 31 against a direct count over the sieve list of 31-smooth twins (labcore), reported,
not gated: the model is not exact at small x.

Usage: stormer_tail_large_factors_predict.py OUT.json [--delta 0.01] [--top-bits 120]
       stormer_tail_large_factors_predict.py --check
"""

import argparse
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

from lab_twin_smooth_ht import PRIMES
from stormer_tail_grid_predict import LN2, Tail
from stormer_tail_pell_predict import tagged_terms
from twin_smooth_pair_grid import _apply
from twin_smooth_pair_saddle import tail

LAB = Path(__file__).resolve().parent.parent / "MDs/40-agents/lab"
K_MIN, K_MAX = 26, 46
LEVELS = (3, 10, 30, 100, 300, 1000)
REGIONS = {"tail10": (10, None), "tail30": (30, None), "band300_30": (300, 30), "band1000_300": (1000, 300)}
MODES = ("mult", "distinct")


def is_large(q, B):
    return 10 * q >= B


def weight(q, j, B, mode):
    if j == 0 or not is_large(q, B):
        return 0.0
    return float(j) if mode == "mult" else 1.0


def _arrays(terms, q, B, mode, power):
    sel = [t for t in terms if power == 0 or weight(q, t[3], B, mode) != 0]
    return (np.array([t[0] for t in sel], dtype=np.int64), np.array([t[1] for t in sel], dtype=np.int64),
            np.array([t[2] * weight(q, t[3], B, mode) ** power for t in sel], dtype=np.float64))


def moments(delta, top_bits, B, kread, mode):
    """One pass with the large-prime status of B; per k in kread: masses m0, m1, m2 per cell."""
    n = int(top_bits * LN2 / delta) + 3
    top = int(round(top_bits * LN2 / delta))
    G, G1, G2 = np.zeros((n, n)), np.zeros((n, n)), np.zeros((n, n))
    G[0, 0] = 1.0
    T, U, V = np.empty_like(G), np.empty_like(G), np.empty_like(G)
    out = {}
    for k, q in enumerate(PRIMES[:max(kread)], start=1):
        terms = tagged_terms(q, n, delta)
        a0, a1, a2 = (_arrays(terms, q, B, mode, p) for p in (0, 1, 2))
        _apply(G2, T, *a0)
        if a1[2].size:
            _apply(G1, U, *a1)
            T += 2 * U
            _apply(G, U, *a2)
            T += U
        _apply(G1, U, *a0)
        if a1[2].size:
            _apply(G, V, *a1)
            U += V
        _apply(G, V, *a0)
        G, V = V, G
        G1, U = U, G1
        G2, T = T, G2
        if k in kread:
            f = math.exp(tail(q)) / delta
            out[k] = tuple(np.diagonal(A)[:top] * f for A in (G, G1, G2))
    return out


def groups(kmin, kmax):
    g = {}
    for k in range(kmin, kmax + 1):
        B = PRIMES[k - 1]
        g.setdefault(tuple(is_large(q, B) for q in PRIMES[:kmax]), []).append(k)
    return list(g.values())


def tilted_diag(delta, top_bits, kmax, s, B, mode):
    n = int(top_bits * LN2 / delta) + 3
    G = np.zeros((n, n))
    G[0, 0] = 1.0
    out = np.empty_like(G)
    for q in PRIMES[:kmax]:
        terms = tagged_terms(q, n, delta)
        da, db, cf = _arrays(terms, q, B, mode, 0)
        cf = cf * np.array([math.exp(s * weight(q, t[3], B, mode)) for t in terms])
        _apply(G, out, da, db, cf)
        G, out = out, G
    return np.diagonal(G).copy()


def check():
    ok = True
    d, top, kmax, s = 0.05, 40.0, 10, 1e-4
    B = PRIMES[kmax - 1]
    for mode in MODES:
        m = moments(d, top, B, [kmax], mode)[kmax]
        n_top = int(round(top * LN2 / d))
        tp, t0, tm = (tilted_diag(d, top, kmax, v, B, mode)[:n_top] for v in (s, 0.0, -s))
        f = math.exp(tail(B)) / d
        sel = t0 > 1e-12 * t0.max()
        e0 = np.max(np.abs(t0[sel] * f / m[0][sel] - 1))
        e1 = np.max(np.abs(((tp - tm) / (2 * s))[sel] * f / m[1][sel] - 1))
        e2 = np.max(np.abs(((tp - 2 * t0 + tm) / s ** 2)[sel] * f / m[2][sel] - 1))
        good = e0 < 1e-12 and e1 < 1e-4 and e2 < 1e-3
        ok &= good
        print(f"{mode}: G {e0:.2e}, G1 vs finite difference {e1:.2e}, G2 {e2:.2e}, {'OK' if good else 'MISMATCH'}")
    ref = {r["k"]: r["levels_log2"] for r in json.loads((LAB / "stormer-tail-grid/tail_pred_0.01.json").read_text())["per_k"]}
    mo = moments(0.01, 120.0, PRIMES[45], list(range(25, 47)), "mult")
    err = max(abs(Tail(mo[k][0], 0.01).level(m_) - ref[k][str(m_)]) for k in mo for m_ in (3, 10, 30, 100, 300, 1000))
    ok &= err < 1e-9
    print(f"levels vs tail_pred_0.01.json: max |diff| = {err:.2e} bits, {'OK' if err < 1e-9 else 'MISMATCH'}")
    # direct count for B = 31, x < 10^6 (reported, not gated)
    from labcore import largest_prime_factor, primes_upto
    N = 10 ** 6 + 2
    lpf = np.concatenate(([0], largest_prime_factor(1, N, primes_upto(1001))))
    B = 31
    xs = [x for x in range(1, N - 1) if lpf[x] <= B and lpf[x + 1] <= B]
    for mode in MODES:
        def w(x):
            tot = 0
            for v in (x, x + 1):
                for q in PRIMES[:11]:
                    if v % q == 0 and is_large(q, B):
                        j = 0
                        while v % q == 0:
                            v //= q
                            j += 1
                        tot += j if mode == "mult" else 1
            return tot
        data = float(np.mean([w(x) for x in xs]))
        mo = moments(0.01, math.log2(N), B, [11], mode)[11]
        hi = int(round(math.log(10 ** 6) / 0.01))
        lo = int(round(math.log(10 ** 4) / 0.01))
        model = float(mo[1][lo:hi].sum() / mo[0][lo:hi].sum())
        data_w = float(np.mean([w(x) for x in xs if x >= 10 ** 4]))
        print(f"B = 31, {mode}: E[w] for 10^4 <= x < 10^6: data {data_w:.4f} ({sum(1 for x in xs if x >= 10 ** 4)} twins), model {model:.4f}; all x < 10^6 data {data:.4f}")
    sys.exit(0 if ok else 1)


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("out", nargs="?", type=Path)
    ap.add_argument("--delta", type=float, default=0.01)
    ap.add_argument("--top-bits", type=float, default=120.0)
    ap.add_argument("--check", action="store_true")
    args = ap.parse_args()
    if args.check:
        check()
    d = args.delta
    t0 = time.time()
    res = {mode: {} for mode in MODES}
    for mode in MODES:
        for ks in groups(K_MIN, K_MAX):
            B = PRIMES[ks[0] - 1]
            mo = moments(d, args.top_bits, B, sorted(set(ks) | {ks[0] - 1}), mode)
            for k in ks:
                res[mode][k] = (mo[k], mo[k - 1])
            print(f"{mode} group k={ks[0]}-{ks[-1]} done, {time.time() - t0:.0f} s", file=sys.stderr, flush=True)
    per_k = []
    ncell = len(res["mult"][K_MIN][0][0])
    for k in range(K_MIN, K_MAX + 1):
        B = PRIMES[k - 1]
        cur, _ = res["mult"][k]
        tl = Tail(cur[0], d)
        lev = {m: tl.level(m) for m in LEVELS}
        cut = {m: int(math.ceil(lev[m] * LN2 / d)) for m in LEVELS}
        lo = cut[1000] - 20
        row = {"k": k, "B": B, "large_from": min(q for q in PRIMES if is_large(q, B)),
               "levels_log2": {str(m): v for m, v in lev.items()}, "cell0": lo, "modes": {}}
        for mode in MODES:
            c, p = res[mode][k]
            dm = [a - b for a, b in zip(c, p)]
            m0 = np.clip(dm[0], 0, None)
            ok = m0 > 1e-300
            mean = np.zeros(ncell)
            var = np.zeros(ncell)
            mean[ok] = dm[1][ok] / m0[ok]
            var[ok] = np.clip(dm[2][ok] / m0[ok] - mean[ok] ** 2, 0, None)
            regions = {}
            for name, (a, b) in REGIONS.items():
                i0, i1 = cut[a], (cut[b] if b else ncell)
                w = m0[i0:i1]
                regions[name] = {"mass": float(w.sum()), "mean_w": float((w * mean[i0:i1]).sum() / w.sum()),
                                 "sd_w_per_twin": float(math.sqrt((w * (var[i0:i1] + mean[i0:i1] ** 2)).sum() / w.sum()
                                                                  - ((w * mean[i0:i1]).sum() / w.sum()) ** 2))}
            row["modes"][mode] = {"regions": regions, "min_increment_mass": float(dm[0].min()),
                                  "mean": mean[lo:].tolist(), "var": var[lo:].tolist(), "mass": m0[lo:].tolist()}
        per_k.append(row)
    out = {"delta": d, "top_bits": args.top_bits, "levels": LEVELS, "regions": REGIONS, "per_k": per_k,
           "seconds": round(time.time() - t0, 1)}
    args.out.write_text(json.dumps(out))
    print(json.dumps({"seconds": out["seconds"]}), file=sys.stderr)


if __name__ == "__main__":
    main()
