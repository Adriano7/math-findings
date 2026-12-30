#!/usr/bin/env python3
"""Single-number response functions for the closure blind test (MDs/30-insights/observations/small-primes-closure.md).

For all n in [10^9, 10^10) and every prime q <= 10^5 it measures the response
  R_q(k) = E[ln P+(n) | v_q(n) = k] - E[ln P+(n)],
with ln P+(n) centred within each sieve segment (about 4 * 10^6 numbers), so the growth of ln P+
with ln n does not leak into R. It looks at one number at a time and never at pairs n, n + h.

From R it predicts Cov(ln P+(n), ln P+(n + h)) for h = 1, 2, 4, 6, unconditionally and pooled within
classes of n mod 2, 6, 30, under one assumption: the responses of different primes add up and the
rests of n and n + h are independent ("additive model"). For q not dividing h the exact pair
distribution of (v_q(n), v_q(n + h)) gives the term -R_q(0)^2; for q | h it is computed by summing
over n mod q^K. Primes above 10^5 use the linear term -lambda^2 ln^2 q / (q - 1)^2.

Writes the response table and the predictions as JSON. Deterministic, no model involved.
"""

import argparse
import json
import math
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np

LO_EXP, HI_EXP = 9, 10
GROUPS = 4  # quarter decades
SEG = 4_000_000
Q_MAX = 10 ** 5
SHIFTS = (1, 2, 4, 6)
SUBMODS = (1, 2, 6, 30)
LAMBDA = 0.6243299885


def primes_upto(limit):
    s = np.ones(limit + 1, dtype=bool)
    s[:2] = False
    for i in range(2, int(limit ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = False
    return np.flatnonzero(s)


def largest_prime_log(a, b, primes):
    """ln P+(m) for every m in [a, b)."""
    size = b - a
    rem = np.arange(a, b, dtype=np.int64)
    l1 = np.zeros(size)
    for q in primes:
        q = int(q)
        if q * q >= b:
            break
        lq = math.log(q)
        pk = q
        while pk < b:
            s = slice((-a) % pk, size, pk)
            rem[s] //= q
            l1[s] = lq
            pk *= q
    big = rem > 1
    l1[big] = np.log(rem[big].astype(np.float64))
    return l1


def group_of(a):
    return min(int((math.log10(a) - LO_EXP) * GROUPS), GROUPS - 1)


def kmax(q):
    return int(math.log(10 ** HI_EXP) / math.log(q)) + 1


def work(args):
    a, b, primes, resp_primes = args
    x = largest_prime_log(a, b, primes)
    x -= x.mean()
    size = b - a
    # T[q][k] = sum of centred x over n with q^k | n, N[q][k] = their count (k >= 1).
    T, N = [], []
    for q in resp_primes:
        q = int(q)
        t_row, n_row = [], []
        # Fixed row length, so rows from different segments line up.
        for k in range(1, kmax(q) + 1):
            pk = q ** k
            s = x[(-a) % pk::pk]
            t_row.append(float(s.sum()))
            n_row.append(len(s))
        T.append(t_row)
        N.append(n_row)
    return group_of(a), size, T, N


def response_table(T, N, total):
    """R[q_index][k] for k = 0..len, from cumulative sums over q^k | n."""
    out = []
    for t_row, n_row in zip(T, N):
        t = [0.0] + t_row + [0.0]
        c = [total] + n_row + [0]
        r = []
        for k in range(len(t) - 1):
            cnt = c[k] - c[k + 1]
            r.append((t[k] - t[k + 1]) / cnt if cnt else 0.0)
        out.append(r)
    return out


def pair_cov_q(q, h, R, conditional, K=None):
    """Cov(R(v_q(n)), R(v_q(n + h))) over n mod q^K, optionally pooled within classes of n mod q."""
    if h % q and not conditional:
        return -R[0] ** 2
    if h % q and conditional:
        return 0.0
    K = K or (20 if q == 2 else 12)
    mod = q ** K
    n = np.arange(mod, dtype=np.int64) + mod

    def val(arr):
        v = np.zeros(len(arr), dtype=np.int64)
        y = arr.copy()
        while True:
            m = y % q == 0
            if not m.any():
                return v
            v += m
            y = np.where(m, y // q, y)

    Rarr = np.array(R + [R[-1]] * 64)
    ra, rb = Rarr[np.minimum(val(n), len(Rarr) - 1)], Rarr[np.minimum(val(n + h), len(Rarr) - 1)]
    if not conditional:
        return float((ra * rb).mean() - ra.mean() * rb.mean())
    s = 0.0
    for r in range(q):
        m = n % q == r
        s += float((ra[m] * rb[m]).mean() - ra[m].mean() * rb[m].mean()) / q
    return s


def predictions(R_by_q, resp_primes):
    tail = [int(q) for q in primes_upto(10 ** 7) if q > Q_MAX]
    tail_term = -LAMBDA ** 2 * sum(math.log(q) ** 2 / (q - 1) ** 2 for q in tail)
    out = {}
    for h in SHIFTS:
        row = {}
        for m in SUBMODS:
            s = tail_term
            for q, R in zip(resp_primes, R_by_q):
                s += pair_cov_q(int(q), h, R, m % int(q) == 0)
            row[str(m)] = s
        out[str(h)] = row
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    lo, hi = 10 ** LO_EXP, 10 ** HI_EXP
    primes = primes_upto(int(math.isqrt(hi)) + 1)
    resp_primes = primes[primes <= Q_MAX]
    jobs = [(a, min(a + SEG, hi), primes, resp_primes) for a in range(lo, hi, SEG)]
    acc = [{"count": 0, "T": None, "N": None, "seg": 0} for _ in range(GROUPS)]
    with Pool(args.workers) as pool:
        for i, (g, size, T, N) in enumerate(pool.imap_unordered(work, jobs), 1):
            d = acc[g]
            d["count"] += size
            d["seg"] += 1
            if d["T"] is None:
                d["T"], d["N"] = T, N
            else:
                for j in range(len(T)):
                    for k in range(len(T[j])):
                        d["T"][j][k] += T[j][k]
                        d["N"][j][k] += N[j][k]
            print(f"\r{i}/{len(jobs)} segments", end="", file=sys.stderr)
    print(file=sys.stderr)
    out = {"range": [lo, hi], "q_max": Q_MAX, "groups": []}
    pooled_T = pooled_N = None
    total = 0
    for g, d in enumerate(acc):
        R = response_table(d["T"], d["N"], d["count"])
        out["groups"].append({
            "lo": LO_EXP + g / GROUPS, "hi": LO_EXP + (g + 1) / GROUPS, "count": d["count"], "segments": d["seg"],
            "R_small": {str(int(q)): [round(v, 5) for v in R[j][:8]] for j, q in enumerate(resp_primes[:10])},
            "pred": predictions(R, resp_primes),
        })
        total += d["count"]
        if pooled_T is None:
            pooled_T = [list(r) for r in d["T"]]
            pooled_N = [list(r) for r in d["N"]]
        else:
            for j in range(len(pooled_T)):
                for k in range(len(pooled_T[j])):
                    pooled_T[j][k] += d["T"][j][k]
                    pooled_N[j][k] += d["N"][j][k]
    # Pooled prediction: covariances pooled within segments average over groups by count.
    pooled = {}
    for h in SHIFTS:
        pooled[str(h)] = {str(m): sum(gr["pred"][str(h)][str(m)] * gr["count"] for gr in out["groups"]) / total
                          for m in SUBMODS}
    out["pred_pooled"] = pooled
    args.out.write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
