#!/usr/bin/env python3
"""Pair measurement for the pair-saddle blind test (MDs/30-insights/observations/twin-smooth-pair-saddle.md).

The predictions were committed (f8e0b29) before this script existed. For quarter decades of [10^8, 10^10)
and y in {80, 300, 3000, 30000} it counts, per sieve segment of 4 * 10^6 numbers, A = y-smooth n,
B = y-smooth n + 1 and C = both, and reports S = sum C / sum (A * B / N) with SE = S / sqrt(sum C).

Writes a JSON summary to stdout (or --out). Deterministic, no model involved.
"""

import argparse
import json
import math
import sys
from multiprocessing import Pool
from pathlib import Path

from lab_closure_single import largest_prime_log, primes_upto

YS = (80, 300, 3000, 30000)
QUARTERS = [8 + 0.25 * k for k in range(8)]
SEG = 4_000_000


def work(args):
    qi, a, b, primes = args
    x = largest_prime_log(a, b + 1, primes)
    size = b - a
    out = {}
    for y in YS:
        smooth = x <= math.log(y) + 1e-12
        s0, s1 = smooth[:size], smooth[1:size + 1]
        out[y] = (int((s0 & s1).sum()), int(s0.sum()) * int(s1.sum()) / size)
    return qi, out


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--out", type=Path)
    args = ap.parse_args()
    primes = primes_upto(10 ** 5 + 1)
    jobs = []
    for qi, e0 in enumerate(QUARTERS):
        lo, hi = round(10 ** e0), round(10 ** (e0 + 0.25))
        jobs += [(qi, a, min(a + SEG, hi), primes) for a in range(lo, hi, SEG)]
    acc = [{y: [0, 0.0] for y in YS} for _ in QUARTERS]
    with Pool(args.workers) as pool:
        for i, (qi, part) in enumerate(pool.imap_unordered(work, jobs), 1):
            for y, (c, e) in part.items():
                acc[qi][y][0] += c
                acc[qi][y][1] += e
            print(f"\r{i}/{len(jobs)} segments", end="", file=sys.stderr)
    print(file=sys.stderr)
    out = [{"lo": e0, "y": {str(y): {"C": acc[qi][y][0], "E": acc[qi][y][1], "S": acc[qi][y][0] / acc[qi][y][1],
                                     "se": acc[qi][y][0] ** 0.5 / acc[qi][y][1]} for y in YS}}
           for qi, e0 in enumerate(QUARTERS)]
    text = json.dumps(out, indent=1)
    if args.out:
        args.out.write_text(text)
    else:
        print(text)


if __name__ == "__main__":
    main()
