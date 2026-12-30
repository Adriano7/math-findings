#!/usr/bin/env python3
"""Hildebrand-Tenenbaum predictions of the twin-smooth factor S for pairs n, n + h.

Used for the blind test MDs/30-insights/observations/twin-smooth-ht-bound.md. No data: only the
saddle point alpha(x, y) and exact divisibility of pairs.

Among y-smooth numbers near x the HT model makes v_q(n) geometric with ratio q^(-alpha), so
f_q(k) = P(n smooth | v_q(n) = k) / P(n smooth) = q^(k (1 - alpha)) (1 - q^(-alpha)) / (1 - 1/q).
With independent rests, S = prod over q of E[f_q(v_q(n)) f_q(v_q(n + h))], the expectation over
the exact joint law of (v_q(n), v_q(n + h)). For q not dividing h this is 1 - (1 - f_q(0))^2; for
q | h it is summed over n mod q^K. Primes q > y contribute 1 - 1/(q - 1)^2.
"""

import argparse
import json
import math
from pathlib import Path

import numpy as np

from lab_closure_single import primes_upto

TAIL_LIMIT = 10 ** 7
PRIMES = [int(q) for q in primes_upto(TAIL_LIMIT)]


def alpha(lnx, y):
    ps = [p for p in PRIMES if p <= y]
    f = lambda a: sum(math.log(p) / (p ** a - 1) for p in ps) - lnx
    lo, hi = 1e-6, 3.0
    for _ in range(200):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if f(mid) > 0 else (lo, mid)
    return (lo + hi) / 2


def valuation(arr, q):
    v = np.zeros(len(arr), dtype=np.int64)
    y = arr.copy()
    while True:
        m = y % q == 0
        if not m.any():
            return v
        v += m
        y = np.where(m, y // q, y)


def pair_factor(q, h, a):
    if h % q:
        f0 = (1 - q ** -a) / (1 - 1 / q)
        return 1 - (1 - f0) ** 2
    K = 20 if q == 2 else 12
    n = np.arange(q ** K, dtype=np.int64) + q ** K
    fk = lambda v: q ** (v * (1 - a)) * (1 - q ** -a) / (1 - 1 / q)
    return float((fk(valuation(n, q)) * fk(valuation(n + h, q))).mean())


def s_ht(lnx, y, h):
    a = alpha(lnx, y)
    s = 0.0
    for q in PRIMES:
        s += math.log(pair_factor(q, h, a) if q <= y else 1 - 1 / (q - 1) ** 2)
    return a, math.exp(s)


def mean_ln(e0, e1):
    a_, b_ = 10 ** e0, 10 ** e1
    return (b_ * math.log(b_) - b_ - a_ * math.log(a_) + a_) / (b_ - a_)


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--groups", default="6,6.25,6.5,6.75,7,7.25,7.5,7.75,8,10", help="lower log10 bounds of quarter decades")
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    out = []
    for e0 in (float(v) for v in args.groups.split(",")):
        lnx = mean_ln(e0, e0 + 0.25)
        row = {"lo": e0, "hi": e0 + 0.25, "mean_ln_n": lnx, "S_ht": {}}
        for h in (1, 2):
            for y in (100, 1000, 10 ** 4, 10 ** 5):
                a, s = s_ht(lnx, y, h)
                row["S_ht"][f"h{h}_y{y}"] = {"alpha": a, "S": s}
        out.append(row)
    args.out.write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
