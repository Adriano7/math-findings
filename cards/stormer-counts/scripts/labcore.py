#!/usr/bin/env python3
"""Shared compiled kernels for the numerical lab (scripts/lab_*.py), see MDs/00-system/2026-10-10-lab-speedup.md.

Segmented sieves and shifted-product sums in numba. New lab scripts build on this module; the
older per-task scripts stay as they are and serve as numpy reference implementations for --check.

  lam_mu_segment          Liouville lambda and Moebius mu, int8
  multiplicative_segment  completely multiplicative f with given prime signs (optionally 0 off
                          squarefree n), the compiled counterpart of lab_liouville_windows2.f_segment
  factor_segment          top-3 prime factor logs (with multiplicity) and Omega, as
                          lab_prime_predecessors.factor_segment
  largest_prime_factor    exact P+(n) as int64
  pack_bits, shift_dots, shift_dots_masked
                          sum_i f(i) f(i + h) for h = 1..h_max from packed sign bits, 64 numbers
                          per machine word
  run_segments            Pool over segments, kernels compiled before the fork

Sieve design: the per-prime loop runs in compiled code, and the found prime powers are multiplied
into `prod` instead of dividing a remainder, because multiplication is much cheaper than division.
n has a prime factor above sqrt(b) exactly when prod < n. Segments are processed in blocks of
BLOCK numbers (2^18 measured best on an i7-8700K: the arrays sit in L3, and smaller blocks pay the
per-prime start-up cost too often at large n).

Run with the project venv: .venv/bin/python scripts/labcore.py --check   (and --bench)
"""

import argparse
import math
import os
import sys
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np
from numba import njit

BLOCK = 1 << 18


def primes_upto(limit):
    s = np.ones(limit + 1, dtype=bool)
    s[:2] = False
    for i in range(2, int(limit ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = False
    return np.flatnonzero(s).astype(np.int64)


def sieve_primes(b, extra=0):
    """Primes needed to sieve any segment ending below b + extra."""
    return primes_upto(math.isqrt(b + extra) + 1)


# ---------------------------------------------------------------- lambda and mu

# flags per number: bit 0 = parity of Omega, bit 1 = parity of omega, bit 2 = not squarefree
@njit(cache=True)
def _lam_mu_block(lo, hi, primes, prod, flags):
    size = hi - lo
    for i in range(size):
        prod[i] = 1
        flags[i] = 0
    for q in primes:
        if q * q >= hi:
            break
        i = (-lo) % q
        while i < size:
            prod[i] *= q
            flags[i] ^= 3
            i += q
        pk = q * q
        while pk < hi:
            i = (-lo) % pk
            while i < size:
                prod[i] *= q
                flags[i] ^= 1
                flags[i] |= 4
                i += pk
            pk *= q
    for i in range(size):
        if prod[i] != lo + i:
            flags[i] ^= 3


@njit(cache=True)
def _lam_mu(a, b, primes, block, lam, mu):
    prod = np.empty(block, dtype=np.int64)
    flags = np.empty(block, dtype=np.uint8)
    for lo in range(a, b, block):
        hi = min(lo + block, b)
        _lam_mu_block(lo, hi, primes, prod, flags)
        for i in range(hi - lo):
            f = flags[i]
            lam[lo - a + i] = 1 - 2 * (f & 1)
            mu[lo - a + i] = 0 if f & 4 else 1 - 2 * ((f >> 1) & 1)


def lam_mu_segment(a, b, primes, block=BLOCK):
    """lambda and mu (int8) for every n in [a, b), a >= 1."""
    lam = np.empty(b - a, dtype=np.int8)
    mu = np.empty(b - a, dtype=np.int8)
    _lam_mu(a, b, np.asarray(primes, dtype=np.int64), block, lam, mu)
    return lam, mu


# ---------------------------------------------------------------- completely multiplicative f

@njit(cache=True)
def _mult(a, b, primes, signs, squarefree_only, block, f, cof):
    prod = np.empty(block, dtype=np.int64)
    fb = np.empty(block, dtype=np.int8)          # block-local, so the per-prime passes stay in cache
    for lo in range(a, b, block):
        hi = min(lo + block, b)
        size = hi - lo
        for i in range(size):
            prod[i] = 1
            fb[i] = 1
        for j in range(len(primes)):
            q = primes[j]
            if q * q >= hi:
                break
            e = signs[j]
            pk = q
            k = 1
            while pk < hi:
                i = (-lo) % pk
                while i < size:
                    prod[i] *= q
                    if k == 2 and squarefree_only:
                        fb[i] = 0
                    else:
                        fb[i] *= e
                    i += pk
                pk *= q
                k += 1
        base = lo - a
        for i in range(size):
            n = lo + i
            f[base + i] = fb[i]
            cof[base + i] = n // prod[i] if prod[i] != n else 1


def multiplicative_segment(a, b, primes, sign_of, squarefree_only=False, block=BLOCK):
    """f(n) (int8) for n in [a, b): completely multiplicative with f(p) = sign_of(p) in {-1, +1}.

    sign_of maps an int64 array of primes to int8 signs. With squarefree_only, f = 0 off squarefree n
    (mu for sign -1). The large prime cofactors are signed in numpy, so any sign_of works unchanged.
    """
    primes = np.asarray(primes, dtype=np.int64)
    f = np.empty(b - a, dtype=np.int8)
    cof = np.empty(b - a, dtype=np.int64)
    _mult(a, b, primes, np.asarray(sign_of(primes), dtype=np.int8), squarefree_only, block, f, cof)
    big = cof > 1
    f[big] *= np.asarray(sign_of(cof[big]), dtype=np.int8)
    return f


# ---------------------------------------------------------------- prime factors

@njit(cache=True)
def _factors(a, b, primes, block, i1, i2, i3, cof, om):
    """Indices (into primes, -1 = none) of the three largest small prime factors with multiplicity,
    the cofactor above sqrt(b) (1 = none) and Omega."""
    prod = np.empty(block, dtype=np.int64)
    b1 = np.empty(block, dtype=np.int32)         # block-local, so the per-prime passes stay in cache
    b2 = np.empty(block, dtype=np.int32)
    b3 = np.empty(block, dtype=np.int32)
    bo = np.empty(block, dtype=np.int16)
    for lo in range(a, b, block):
        hi = min(lo + block, b)
        size = hi - lo
        for i in range(size):
            prod[i] = 1
            b1[i] = -1
            b2[i] = -1
            b3[i] = -1
            bo[i] = 0
        for j in range(len(primes)):
            q = primes[j]
            if q * q >= hi:
                break
            pk = q
            while pk < hi:
                i = (-lo) % pk
                while i < size:
                    # primes come in increasing order, so each new factor is the largest so far
                    prod[i] *= q
                    b3[i] = b2[i]
                    b2[i] = b1[i]
                    b1[i] = j
                    bo[i] += 1
                    i += pk
                pk *= q
        base = lo - a
        for i in range(size):
            n = lo + i
            i1[base + i] = b1[i]
            i2[base + i] = b2[i]
            i3[base + i] = b3[i]
            if prod[i] != n:
                cof[base + i] = n // prod[i]
                om[base + i] = bo[i] + 1
            else:
                cof[base + i] = 1
                om[base + i] = bo[i]


def _raw_factors(a, b, primes, block):
    primes = np.asarray(primes, dtype=np.int64)
    size = b - a
    i1, i2, i3 = (np.empty(size, dtype=np.int32) for _ in range(3))
    cof = np.empty(size, dtype=np.int64)
    om = np.empty(size, dtype=np.int16)
    _factors(a, b, primes, block, i1, i2, i3, cof, om)
    return primes, i1, i2, i3, cof, om


def factor_segment(a, b, primes, block=BLOCK):
    """ln of the top-3 prime factors (with multiplicity, 0 = none) and Omega for n in [a, b).

    Logs of small primes come from math.log and of large cofactors from np.log, as in the numpy
    version, so the floats are bit-identical to lab_prime_predecessors.factor_segment.
    """
    primes, i1, i2, i3, cof, om = _raw_factors(a, b, primes, block)
    table = np.array([0.0] + [math.log(int(q)) for q in primes])
    l1, l2, l3 = table[i1 + 1], table[i2 + 1], table[i3 + 1]
    big = cof > 1
    l3[big] = l2[big]
    l2[big] = l1[big]
    l1[big] = np.log(cof[big].astype(np.float64))
    return l1, l2, l3, om


def largest_prime_factor(a, b, primes, block=BLOCK):
    """P+(n) as int64 for n in [a, b) (P+(1) = 1)."""
    primes, i1, _, _, cof, _ = _raw_factors(a, b, primes, block)
    return np.where(cof > 1, cof, np.concatenate(([1], primes))[i1 + 1])


# ---------------------------------------------------------------- shifted sums on packed bits

@njit(cache=True)
def _pack(x):
    w = np.zeros((len(x) + 63) // 64 + 1, dtype=np.uint64)
    for i in range(len(x)):
        if x[i]:
            w[i >> 6] |= np.uint64(1) << np.uint64(i & 63)
    return w


def pack_bits(mask):
    """Bit i set where mask[i] is true; one spare zero word at the end for the shifted reads."""
    return _pack(np.ascontiguousarray(mask, dtype=np.bool_))


@njit(cache=True)
def _popcount(x):
    x = x - ((x >> np.uint64(1)) & np.uint64(0x5555555555555555))
    x = (x & np.uint64(0x3333333333333333)) + ((x >> np.uint64(2)) & np.uint64(0x3333333333333333))
    x = (x + (x >> np.uint64(4))) & np.uint64(0x0F0F0F0F0F0F0F0F)
    return (x * np.uint64(0x0101010101010101)) >> np.uint64(56)


@njit(cache=True)
def _shifted(w, k, q, r):
    """Word k of w moved down by 64 q + r bits."""
    x = w[k + q] >> r
    if r:
        x |= w[k + q + 1] << (np.uint64(64) - r)
    return x


@njit(cache=True)
def shift_dots(neg, m, h_max):
    """sum_{i < m} f(i) f(i + h), h = 1..h_max, for f = +-1 given as neg = pack_bits(f < 0).

    The product is -1 exactly where the sign bits differ: the sum is m - 2 popcount(neg XOR shifted).
    Needs f on [0, m + h_max).
    """
    out = np.zeros(h_max, dtype=np.int64)
    full, rest = m >> 6, m & 63
    tail = (np.uint64(1) << np.uint64(rest)) - np.uint64(1)
    for h in range(1, h_max + 1):
        q, r = h >> 6, np.uint64(h & 63)
        diff = np.uint64(0)
        for k in range(full + (1 if rest else 0)):
            x = neg[k] ^ _shifted(neg, k, q, r)
            if k == full:
                x &= tail
            diff += _popcount(x)
        out[h - 1] = m - 2 * np.int64(diff)
    return out


@njit(cache=True)
def shift_dots_masked(neg, nz, base, m, h_max):
    """sum_{i < m, base(i)} f(i) f(i + h), h = 1..h_max, for f in {-1, 0, +1}.

    neg = pack_bits(f < 0), nz = pack_bits(f != 0), base = pack_bits of the allowed i (for example
    odd n, or all true). Returns (sums, counts of nonzero terms).
    """
    out = np.zeros(h_max, dtype=np.int64)
    cnt = np.zeros(h_max, dtype=np.int64)
    full, rest = m >> 6, m & 63
    tail = (np.uint64(1) << np.uint64(rest)) - np.uint64(1)
    for h in range(1, h_max + 1):
        q, r = h >> 6, np.uint64(h & 63)
        diff = np.uint64(0)
        valid = np.uint64(0)
        for k in range(full + (1 if rest else 0)):
            v = base[k] & nz[k] & _shifted(nz, k, q, r)
            if k == full:
                v &= tail
            valid += _popcount(v)
            diff += _popcount((neg[k] ^ _shifted(neg, k, q, r)) & v)
        out[h - 1] = np.int64(valid) - 2 * np.int64(diff)
        cnt[h - 1] = np.int64(valid)
    return out, cnt


# ---------------------------------------------------------------- parallel driver

def warm_up():
    """Compile every kernel once, in the parent, so forked workers do not compile again."""
    p = primes_upto(40)
    lam, _ = lam_mu_segment(1, 1000, p)
    multiplicative_segment(1, 1000, p, lambda x: -np.ones(len(x), dtype=np.int8), True)
    factor_segment(1, 1000, p)
    neg, nz = pack_bits(lam < 0), pack_bits(lam != 0)
    shift_dots(neg, 500, 3)
    shift_dots_masked(neg, nz, nz, 500, 3)


def run_segments(func, jobs, workers=None, progress=True):
    """Results of func(job) for each job in order, over a fork Pool.

    With BLAS-heavy work inside func set OPENBLAS_NUM_THREADS=1, or every worker starts its own threads.
    """
    warm_up()
    workers = workers or os.cpu_count()
    out = []
    with Pool(workers) as pool:
        for i, r in enumerate(pool.imap(func, jobs), 1):
            out.append(r)
            if progress:
                print(f"\r{i}/{len(jobs)} segments", end="", file=sys.stderr)
    if progress:
        print(file=sys.stderr)
    return out


# ---------------------------------------------------------------- check and bench

CHECK_RANGES = [(1, 300_000), (999_000, 1_001_000), (10 ** 9 - 1_000_000, 10 ** 9 + 1_000_000),
                (2 ** 34, 2 ** 34 + 2 ** 21), (10 ** 11, 10 ** 11 + 1_000_000)]
CHECK_SPECS = ["lambda", "lambda2p", "mu", "null:1", "nullsf:2", "mixed:30:3", "flip:3,5",
               "smallrand:100:4", "largerand:100:5"]


def check():
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from lab_liouville_correlations import lam_mu_segment as ref_lam_mu
    from lab_liouville_windows2 import f_segment, prime_signs
    from lab_prime_predecessors import factor_segment as ref_factor
    from lab_closure_single import largest_prime_log

    warm_up()
    bad = []

    def same(name, x, y):
        ok = all(np.array_equal(u, v) for u, v in zip(x, y))
        print(f"  {'ok ' if ok else 'BAD'} {name}")
        if not ok:
            bad.append(name)

    for a, b in CHECK_RANGES:
        print(f"[{a}, {b})")
        p = sieve_primes(b, 10)
        same("lam_mu", lam_mu_segment(a, b, p), ref_lam_mu(a, b, p))
        for spec in CHECK_SPECS if b < 10 ** 10 else CHECK_SPECS[:4]:
            sf = spec.split(":")[0] in ("mu", "nullsf")
            same(f"multiplicative {spec}",
                 [multiplicative_segment(a, b, p, lambda x, s=spec: prime_signs(x, s), sf)],
                 [f_segment(a, b, p, spec)])
        same("factor_segment", factor_segment(a, b, p), ref_factor(a, b, p))
        same("largest_prime_factor (as log)",
             [np.log(largest_prime_factor(a, b, p).astype(np.float64))], [largest_prime_log(a, b, p)])

    rng = np.random.default_rng(7)
    print("shift sums")
    for m, h_max in [(1, 5), (63, 70), (64, 64), (65, 129), (10_000, 300), (99_999, 257)]:
        f = rng.choice(np.array([-1, 1], dtype=np.int8), m + h_max)
        g = rng.choice(np.array([-1, 0, 1], dtype=np.int8), m + h_max)
        odd = (np.arange(m + h_max) % 2) == 1
        ff, gg = f.astype(np.int64), g.astype(np.int64)
        ref = [int(ff[:m] @ ff[h:h + m]) for h in range(1, h_max + 1)]
        same(f"shift_dots m={m} h<={h_max}", [shift_dots(pack_bits(f < 0), m, h_max)], [ref])
        s, c = shift_dots_masked(pack_bits(g < 0), pack_bits(g != 0), pack_bits(odd), m, h_max)
        rs = [int((gg[:m] * odd[:m]) @ gg[h:h + m]) for h in range(1, h_max + 1)]
        nzg = (gg != 0).astype(np.int64)
        rc = [int((nzg[:m] * odd[:m]) @ nzg[h:h + m]) for h in range(1, h_max + 1)]
        same(f"shift_dots_masked m={m} h<={h_max}", [s, c], [rs, rc])
    if bad:
        sys.exit(f"{len(bad)} mismatches: {', '.join(bad)}")
    print("all kernels identical to the numpy reference")


def bench(starts, seg, reps):
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from lab_liouville_correlations import lam_mu_segment as ref_lam_mu
    from lab_liouville_windows2 import f_segment, prime_signs
    from lab_prime_predecessors import factor_segment as ref_factor

    warm_up()

    def best(f):
        ts = []
        for _ in range(reps):
            t = time.perf_counter(); f(); ts.append(time.perf_counter() - t)
        return min(ts)

    print(f"segment {seg:,} numbers, best of {reps}, one thread, seconds (numpy -> numba)")
    for s in starts:
        p = sieve_primes(s + seg, 10)
        rows = [("lam_mu", lambda: ref_lam_mu(s, s + seg, p), lambda: lam_mu_segment(s, s + seg, p)),
                ("multiplicative null:1", lambda: f_segment(s, s + seg, p, "null:1"),
                 lambda: multiplicative_segment(s, s + seg, p, lambda x: prime_signs(x, "null:1"))),
                ("factor_segment", lambda: ref_factor(s, s + seg, p), lambda: factor_segment(s, s + seg, p))]
        for name, old, new in rows:
            to, tn = best(old), best(new)
            print(f"  {s:<10.4g} {name:<22} {to:6.3f} -> {tn:6.3f}  ({to / tn:4.1f}x)")


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--check", action="store_true", help="compare every kernel with the numpy reference")
    ap.add_argument("--bench", action="store_true", help="time the sieves against the numpy reference")
    ap.add_argument("--starts", default="1e9,17179869184,1e11")
    ap.add_argument("--seg", type=int, default=2_000_000)
    ap.add_argument("--reps", type=int, default=3)
    args = ap.parse_args()
    if args.check:
        check()
    if args.bench:
        bench([int(float(s)) for s in args.starts.split(",")], args.seg, args.reps)
    if not (args.check or args.bench):
        ap.print_help()


if __name__ == "__main__":
    main()
