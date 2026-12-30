#!/usr/bin/env python3
"""Predictions for the Størmer blind test (MDs/30-insights/observations/stormer-counts.md).

For B = p_k, the k-th prime, k = 25..100, it predicts
  N(B)  the number of x >= 1 with x and x + 1 both B-smooth (Størmer: finite)
  L(B)  the largest such x
without looking at published values. N(B) = exact count of x < 10^10 (sieve, part of this script)
plus the integral of the pair saddle-point model above 10^10. For L(B) the twins above 10^10 are
treated as a Poisson process with intensity d_HT(x)^2 * S_pair(x): P(L < X) = exp(-Lambda(X)),
Lambda(X) = expected number of twins above X. Also writes the independence (d_HT^2) and rho(u)^2
versions of N(B) for comparison.

Usage: stormer_predict.py OUT.json [--skip-sieve SIEVE.json]
"""

import argparse
import json
import math
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np

import twin_smooth_crypto as T
from lab_closure_single import largest_prime_log, primes_upto
from twin_smooth_pair_saddle import s_pair

K_MIN, K_MAX = 25, 100
N0 = 10 ** 10
SEG = 4_000_000
STEPS = 6
SMALL = [int(p) for p in primes_upto(600)]
_RHO = []


def rho_table():
    if not _RHO:
        _RHO.append(T.dickman_table())
    return _RHO[0]


def sieve_work(args):
    a, b, primes = args
    x = largest_prime_log(a, b + 1, primes)
    pmax = np.rint(np.exp(np.maximum(x[:-1], x[1:]))).astype(np.int64)
    pmax = pmax[pmax <= SMALL[K_MAX - 1]]
    idx = np.searchsorted(np.array(SMALL), pmax)
    return np.bincount(idx, minlength=K_MAX)


def exact_counts(workers):
    """Number of x in [1, N0) with x, x + 1 both p_k-smooth, for k = 1..K_MAX."""
    primes = primes_upto(int(math.isqrt(N0 + 1)) + 1)
    jobs = [(a, min(a + SEG, N0), primes) for a in range(2, N0, SEG)]
    hist = np.zeros(K_MAX, dtype=np.int64)
    with Pool(workers) as pool:
        for i, h in enumerate(pool.imap_unordered(sieve_work, jobs), 1):
            hist += h
            print(f"\rsieve {i}/{len(jobs)}", end="", file=sys.stderr)
    print(file=sys.stderr)
    cum = np.cumsum(hist) + 1  # x = 1 (the pair 1, 2) counts for every k
    return {k: int(cum[k - 1]) for k in range(1, K_MAX + 1)}


def tail(k):
    B = SMALL[k - 1]
    rho = rho_table()
    rows = []
    dec = 10
    while True:
        lam_p = lam_i = lam_r = 0.0
        for j in range(STEPS):
            l0 = (dec + j / STEPS) * math.log(10)
            l1 = (dec + (j + 1) / STEPS) * math.log(10)
            lm, dx = (l0 + l1) / 2, math.exp(l1) - math.exp(l0)
            d2 = math.exp(2 * T.ln_density_ht(lm, B)) * dx
            lam_p += d2 * s_pair(lm, B)[2]
            lam_i += d2
            i = int(round(lm / math.log(B) / T.H))
            lam_r += (rho[i] ** 2 if i < len(rho) else 0.0) * dx
        rows.append((dec, lam_p, lam_i, lam_r))
        if dec > 20 and lam_p < 1e-6 and lam_r < 1e-6:
            break
        dec += 1
    # Lambda(X) at decade boundaries, from the top down
    lam_above = {}
    acc = 0.0
    for dec, lp, _, _ in reversed(rows):
        acc += lp
        lam_above[dec] = acc

    def log2_quantile(q):
        """X with P(L < X) = q, i.e. Lambda(X) = -ln q; ln Lambda is interpolated linearly inside a decade."""
        target = -math.log(q)
        if lam_above[10] < target:
            return None  # the quantile lies below 10^10
        for d in sorted(lam_above):
            hi, lo = lam_above[d], lam_above.get(d + 1, 0.0)
            if hi >= target > lo:
                frac = 1.0 if lo <= 0 else (math.log(hi) - math.log(target)) / (math.log(hi) - math.log(lo))
                return (d + frac) * math.log2(10)
        return None

    return {"k": k, "B": B,
            "tail_pair": sum(r[1] for r in rows), "tail_indep": sum(r[2] for r in rows), "tail_rho2": sum(r[3] for r in rows),
            "L_log2_q05": log2_quantile(0.05), "L_log2_q50": log2_quantile(0.5), "L_log2_q95": log2_quantile(0.95)}


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("out", type=Path)
    ap.add_argument("--skip-sieve", type=Path)
    ap.add_argument("--workers", type=int, default=8)
    args = ap.parse_args()
    if args.skip_sieve:
        exact = {int(k): v for k, v in json.loads(args.skip_sieve.read_text()).items()}
    else:
        exact = exact_counts(args.workers)
        args.out.with_suffix(".sieve.json").write_text(json.dumps(exact, indent=1))
    with Pool(args.workers) as pool:
        tails = list(pool.imap(tail, range(K_MIN, K_MAX + 1)))
    out = []
    for t in tails:
        e = exact[t["k"]]
        out.append({**t, "exact_below_1e10": e, "N_pair": e + t["tail_pair"], "N_indep": e + t["tail_indep"],
                    "N_rho2": e + t["tail_rho2"]})
    args.out.write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
