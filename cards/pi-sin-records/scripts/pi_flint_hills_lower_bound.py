#!/usr/bin/env python3
"""A lower bound for the Flint-Hills sum from computed terms only, against OEIS A400905.

Every term 1 / (n^3 sin^2 n) is positive, so the sum over any set of distinct n is a lower bound for the
whole series (if it converges). The bound adds three disjoint parts:

1. S(10^10): the scan value with the rounding of n <= 10^5 removed (S_1e10_scan_rounding_corrected in
   external_compare.json). As a check of the summation above 10^5, the decades (10^5, 10^10] (option
   --check) are summed again here with math.fsum over all terms in chunks of 10^7 (|sin n| from the pi
   split of lab_pi_sin_records.py) and compared with the decade sums of pi_data.json;
2. the set E of pi_sin_records_saturation.py over (10^10, 10^15] (tail_decade_sums in saturation.json);
3. n = i p_k + j p_(k-1) above 10^15 from the same set E (0 <= i < 480, |j| <= 480 and 0 <= i < 3200,
   |j| <= 160), for every convergent with p_(k-1) <= 10^30. For such n, n / pi - (i q_k + j q_(k-1)) =
   i d_k + j d_(k-1) with d_k = p_k / pi - q_k, so ||n / pi|| is a small combination of two known numbers
   and the terms can be screened in double precision. Terms above 1e-26 are recomputed in mpmath at 80
   digits for distinct n (the same n can arise from two neighbouring k).

Usage: pi_flint_hills_lower_bound.py OUT.json [--data pi_data.json] [--external external_compare.json]
       [--saturation saturation.json] [--check 6,7,8,9,10]
"""

import argparse
import json
import math
import time
from pathlib import Path

import mpmath as mp
import numpy as np
from numba import njit, prange

from lab_pi_sin_records import PI_A, PI_B, reduced

LAB = Path(__file__).resolve().parent.parent / "MDs/40-agents/lab/pi-sin-records"
A400905 = "30.3145461591433092429931712996"
GRIDS = [(480, 480), (3200, 160)]
LO, HI = 10 ** 15, 10 ** 30
SCREEN = 1e-26
CHUNK = 10 ** 7


@njit(parallel=True, cache=True)
def chunk_terms(lo, size, pa, pb):
    out = np.empty(size)
    for t in prange(size):
        x = float(lo + t)
        v = math.sin(reduced(x, pa, pb))
        out[t] = 1.0 / (x * x * x * v * v)
    return out


def decade_fsum(d):
    lo, hi = 10 ** (d - 1) + 1, 10 ** d
    parts = []
    for a in range(lo, hi + 1, CHUNK):
        size = min(CHUNK, hi + 1 - a)
        parts.append(math.fsum(chunk_terms(a, size, PI_A, PI_B)))
    return math.fsum(parts)


def convergents(count):
    a, p, q, y = [], [0, 1], [1, 0], mp.pi
    for _ in range(count):
        ak = int(mp.floor(y))
        a.append(ak)
        p.append(ak * p[-1] + p[-2])
        q.append(ak * q[-1] + q[-2])
        y = 1 / (y - ak)
    return p[2:], q[2:]


def far_terms():
    p, q = convergents(80)
    found = {}
    for k in range(1, len(p)):
        if p[k - 1] > HI:
            break
        dk = float(mp.mpf(p[k]) / mp.pi - q[k])
        dkm1 = float(mp.mpf(p[k - 1]) / mp.pi - q[k - 1])
        for I, J in GRIDS:
            i = np.arange(I, dtype=np.float64)[:, None]
            j = np.arange(-J, J + 1, dtype=np.float64)[None, :]
            n = i * float(p[k]) + j * float(p[k - 1])
            x = np.abs(i * dk + j * dkm1)
            with np.errstate(divide="ignore"):
                est = 1.0 / (n ** 3 * np.sin(np.pi * x) ** 2)
            keep = (n > LO * (1 - 1e-12)) & (n <= HI * (1 + 1e-12)) & (est > SCREEN)
            for ii, jj in zip(*np.nonzero(keep)):
                nn = int(ii) * p[k] + (int(jj) - J) * p[k - 1]
                if LO < nn <= HI:
                    found[nn] = (k, int(ii), int(jj) - J)
    terms = {}
    for nn in found:
        terms[nn] = 1 / (mp.mpf(nn) ** 3 * mp.sin(nn) ** 2)
    return found, terms


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("out")
    ap.add_argument("--data", default=str(LAB / "pi_data.json"))
    ap.add_argument("--external", default=str(LAB / "external_compare.json"))
    ap.add_argument("--saturation", default=str(LAB / "saturation.json"))
    ap.add_argument("--check", default="6,7,8,9,10", help="decades to re-sum with math.fsum (empty: none)")
    args = ap.parse_args()
    t0 = time.time()
    mp.mp.dps = 80
    data = json.loads(Path(args.data).read_text())
    s10 = mp.mpf(json.loads(Path(args.external).read_text())["rounding"]["S_1e10_scan_rounding_corrected"])
    tail_e = json.loads(Path(args.saturation).read_text())["sets"]["E"]["tail_decade_sums"]

    check = {}
    for d in [int(v) for v in args.check.split(",") if v]:
        s = decade_fsum(d)
        check[str(d)] = {"fsum": s, "scan": data["decade_sums"][str(d)], "scan_minus_fsum": data["decade_sums"][str(d)] - s}

    found, terms = far_terms()
    by_decade = {}
    for nn, v in terms.items():
        d = str(len(str(nn - 1)))
        by_decade[d] = by_decade.get(d, mp.mpf(0)) + v
    far = mp.fsum(terms.values())
    top = sorted(terms.items(), key=lambda kv: -kv[1])[:10]

    tail = mp.fsum(mp.mpf(v) for v in tail_e.values())
    bound = s10 + tail + far
    a = mp.mpf(A400905)
    out = {
        "S_1e10_rounding_corrected": mp.nstr(s10, 22),
        "tail_E_1e10_1e15": mp.nstr(tail, 20),
        "far_terms_1e15_1e30": mp.nstr(far, 20),
        "far_by_decade": {d: mp.nstr(v, 6) for d, v in sorted(by_decade.items(), key=lambda kv: int(kv[0]))},
        "far_count": len(terms),
        "far_largest": [{"n": str(nn), "k": found[nn][0], "i": found[nn][1], "j": found[nn][2],
                         "term": mp.nstr(v, 6)} for nn, v in top],
        "lower_bound": mp.nstr(bound, 22),
        "A400905": A400905,
        "lower_bound_minus_A400905": float(bound - a),
        "check_decades_fsum": check,
        "seconds": time.time() - t0,
    }
    Path(args.out).write_text(json.dumps(out, indent=1))
    print(json.dumps({k: out[k] for k in ("far_terms_1e15_1e30", "far_by_decade", "lower_bound",
                                          "lower_bound_minus_A400905", "check_decades_fsum")}, indent=1))


if __name__ == "__main__":
    main()
