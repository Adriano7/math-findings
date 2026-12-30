#!/usr/bin/env python3
"""Scan |sin n| for all n <= N: records of min |sin n| and Flint-Hills partial sums (measurement).

For the blind test MDs/30-insights/observations/pi-sin-records.md (predictions from
scripts/pi_sin_records_predict.py). This script existed and was tried up to n = 10^6 before the
predictions were committed; the entry says so in "Co już widzieliśmy przed commitem". sin n is evaluated as sin r with
r = n - m pi, m = round(n / pi), and pi split into three doubles (Cody-Waite): PI1 and PI2 have 26
significant bits, so m * PI1 and m * PI2 are exact for m < 2^27 and r keeps an absolute error near
1e-25 instead of the 1e-6 a plain sin(n) would have at n = 1e10. For m >= 2^27 the split is redone
with 21-bit parts (m < 2^32), which gives an absolute error of order 1e-20 instead of 1e-25. The
assert in main() therefore limits N to about 1.35e10; beyond that a fourth piece of pi or double-double
arithmetic is needed. Checked against mpmath at the convergent numerators and at random n.

Per block of n (parallel): the running minimum of |sin n| with its position, the Flint-Hills sum
sum 1 / (n^3 sin^2 n) per block. Records are rebuilt from the
block minima in order. Decade sums come from the block sums (math.fsum) or a direct scan below one
block (decade 1 includes n = 1), and partial sums are math.fsum of decade sums. A running double sum
near 30.3 drops every term below ulp(30.3) / 2 = 1.8e-15 and part of the larger ones (about 1e-10 lost
by n = 1e10); decade sums taken as differences of such sums inherit that loss.

Usage: lab_pi_sin_records.py OUT.json [--nmax 1e10] [--block 1e7]
"""

import argparse
import json
import math
import time

import mpmath as mp
import numpy as np
from numba import njit, prange

mp.mp.dps = 50


def split_pi(bits):
    """pi as three doubles: two with `bits` significant bits, the rest in the third."""
    parts, rest = [], mp.pi
    for _ in range(2):
        e = int(mp.floor(mp.log(rest, 2)))
        scale = mp.mpf(2) ** (e - bits + 1)
        hi = mp.floor(rest / scale) * scale
        parts.append(float(hi))
        rest -= hi
    parts.append(float(rest))
    return np.array(parts)


PI_A = split_pi(26)
PI_B = split_pi(21)


@njit(cache=True)
def reduced(n, pa, pb):
    m = math.floor(n / math.pi + 0.5)
    p = pa if m < 2.0 ** 27 else pb
    return ((n - m * p[0]) - m * p[1]) - m * p[2]


@njit(parallel=True, cache=True)
def scan_blocks(nblocks, size, pa, pb):
    """Block b covers n in [b * size + 1, (b + 1) * size]: its minimum, argmin and Flint-Hills sum."""
    bmin = np.empty(nblocks)
    barg = np.empty(nblocks, dtype=np.int64)
    bsum = np.empty(nblocks)
    for b in prange(nblocks):
        best, arg, s = 2.0, 0, 0.0
        for n in range(b * size + 1, (b + 1) * size + 1):
            x = float(n)
            v = abs(math.sin(reduced(x, pa, pb)))
            if v < best:
                best, arg = v, n
            s += 1.0 / (x * x * x * v * v)
        bmin[b], barg[b], bsum[b] = best, arg, s
    return bmin, barg, bsum


@njit(cache=True)
def scan_range(lo, hi, best, pa, pb):
    """Sequential scan of n in [lo, hi]: records below `best`, the partial sum and the top terms."""
    rec_n, rec_v = [0], [0.0]
    s = 0.0
    for n in range(lo, hi + 1):
        x = float(n)
        v = abs(math.sin(reduced(x, pa, pb)))
        if v < best:
            best = v
            rec_n.append(n)
            rec_v.append(v)
        s += 1.0 / (x * x * x * v * v)
    return rec_n[1:], rec_v[1:], s


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("out")
    ap.add_argument("--nmax", type=float, default=1e10)
    ap.add_argument("--block", type=float, default=1e7)
    args = ap.parse_args()
    nmax, size = int(args.nmax), int(args.block)
    t0 = time.time()
    checks = []
    rng = np.random.default_rng(1)
    for n in [355, 103993, 104348, 5419351, 80143857, 6167950454] + [int(v) for v in rng.integers(1, nmax, 20)]:
        if n > nmax:
            continue
        exact = float(abs(mp.sin(n)))
        got = abs(math.sin(reduced(float(n), PI_A, PI_B)))
        checks.append({"n": n, "mpmath": exact, "scan": got, "rel_err": abs(got - exact) / exact})
    # the 21-bit split of pi keeps m * PI exact only for m < 2^32, i.e. n < 1.35e10
    assert nmax < 2 ** 32 * 3.14, "nmax too large for the pi split"
    nblocks = nmax // size
    assert nblocks * size == nmax, "nmax must be a multiple of the block size"
    bmin, barg, bsum = scan_blocks(nblocks, size, PI_A, PI_B)
    records, best = [], 2.0
    for b in range(nblocks):
        if bmin[b] < best:
            rn, rv, _ = scan_range(b * size + 1, (b + 1) * size, best, PI_A, PI_B)
            records += [{"n": int(a), "abs_sin": float(v)} for a, v in zip(rn, rv)]
            best = records[-1]["abs_sin"]
    # decade sums from the block sums directly, not as differences of running sums near 30.3
    decade_sums = {}
    for j in range(1, 20):
        lo, hi = 10 ** (j - 1), 10 ** j
        if hi > nmax:
            break
        if lo % size == 0:
            decade_sums[str(j)] = math.fsum(bsum[lo // size:hi // size])
        else:
            decade_sums[str(j)] = float(scan_range(1 if j == 1 else lo + 1, hi, 2.0, PI_A, PI_B)[2])
    # partial sums S(10^j) as exact sums of the decade sums: a running double sum near 30.3 drops
    # the small terms (about 1e-10 lost by n = 1e10)
    partial = {str(10 ** j): math.fsum(decade_sums[str(i)] for i in range(1, j + 1)) for j in range(1, len(decade_sums) + 1)}
    out = {"decade_sums": decade_sums, "nmax": nmax, "block": size, "pi_split_26": PI_A.tolist(), "pi_split_21": PI_B.tolist(),
           "checks": checks, "records": records, "partial_sums": partial, "total": partial[str(nmax)] if str(nmax) in partial else math.fsum(bsum),
           "block_sums": bsum.tolist(), "block_min": bmin.tolist(), "block_argmin": barg.tolist(),
           "seconds": time.time() - t0}
    json.dump(out, open(args.out, "w"))
    print(json.dumps({k: out[k] for k in ("records", "partial_sums", "total", "seconds")}, indent=1))


if __name__ == "__main__":
    main()
