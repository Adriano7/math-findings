#!/usr/bin/env python3
"""Tail of the Flint-Hills series above 10^10 from the full model B, against OEIS A400905 (after the fact).

For MDs/30-insights/observations/pi-sin-records.md, section on the sum of the whole series. The model is
set B of scripts/pi_sin_records_predict.py (n = i p_k + j p_(k-1) with 0 <= i < 60, |j| <= 60 and
0 <= i < 400, |j| <= 20), summed per decade (10^(d-1), 10^d] for d = 11 .. 15 with mpmath at 50 digits.
The first version of the entry kept only the convergent numerators above 10^12, which left out about
4e-12. S(10^10) is the scan value from pi_data.json (math.fsum of decade sums). Above 10^15 the largest
terms are at the numerators 6.13e15 and 2.65e18 (a = 99), about 5e-16 and 4e-16, so the sum is
cut at 10^15 with about 1e-15 left out.

Usage: pi_flint_hills_tail.py [OUT.json]
"""

import json
import sys
from pathlib import Path

import mpmath as mp

mp.mp.dps = 50
LAB = Path(__file__).resolve().parent.parent / "MDs/40-agents/lab/pi-sin-records"
A400905 = mp.mpf("30.3145461591433092429931712996")
D_MAX = 15


def convergent_numerators(count):
    p, y = [0, 1], mp.pi
    a = []
    for _ in range(count):
        ak = int(mp.floor(y))
        a.append(ak)
        p.append(ak * p[-1] + p[-2])
        y = 1 / (y - ak)
    return a, p[2:]


def main():
    a, p = convergent_numerators(45)
    cand = set()
    for I, J in ((60, 60), (400, 20)):
        cand |= {i * p[k] + j * p[k - 1] for k in range(1, len(p)) for i in range(I) for j in range(-J, J + 1)}
    cand = sorted(n for n in cand if 10 ** 10 < n <= 10 ** D_MAX)
    decades = {}
    for n in cand:
        d = len(str(n - 1))
        decades[d] = decades.get(d, mp.mpf(0)) + 1 / (mp.mpf(n) ** 3 * mp.sin(n) ** 2)
    s10 = mp.mpf(json.loads((LAB / "pi_data.json").read_text())["partial_sums"]["10000000000"])
    tail = sum(decades.values())
    total = s10 + tail
    out = {
        "S_1e10_scan": float(s10),
        "decades_model_B": {str(d): float(v) for d, v in sorted(decades.items())},
        "tail_1e10_1e15": float(tail),
        "S_1e10_plus_tail": mp.nstr(total, 20),
        "A400905": mp.nstr(A400905, 30),
        "difference": float(total - A400905),
        "candidates": len(cand),
        "cf_pi": a[:40],
    }
    print(json.dumps(out, indent=1))
    if len(sys.argv) > 1:
        Path(sys.argv[1]).write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
