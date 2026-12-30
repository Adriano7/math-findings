#!/usr/bin/env python3
"""Saturation of the near-multiples model for the Flint-Hills decade sums: larger candidate sets against the scan.

Model B of scripts/pi_sin_records_predict.py sums the terms 1 / (n^3 sin^2 n) over n = i p_k + j p_(k-1) with
0 <= i < 60, |j| <= 60 and 0 <= i < 400, |j| <= 20. Here the same construction is repeated with the limits
doubled (C), quadrupled (D) and multiplied by eight (E), and each set is summed per decade
(10^(d-1), 10^d] for n <= 10^10. If the part of a decade outside the model is a background of n that no
small combination reaches, it barely changes from B to E; if B is not saturated, it keeps falling.
Set A of pi_pred.json (0 <= i < 30, |j| <= 30) is included for comparison. For each set the file also gives
the largest N such that the set contains every n <= N (there the model is the series itself) and scan / model
per decade; term_n1 is the term at n = 1, which pi_data.json counts in decade 1 and the model leaves out.

The same sets are summed over the decades (10^10, 10^15] that the tail of pi_flint_hills_tail.py covers
with set B, and S(10^10) plus each tail is compared with OEIS A400905. S(10^10) is the scan value with the
rounding of n <= 10^5 removed (S_1e10_scan_rounding_corrected in external_compare.json).

For n <= 10^10, |sin n| uses the pi split of scripts/lab_pi_sin_records.py (relative error <= 1.01e-10, far
below the remainders compared here; the check against pi_pred.json differs by up to 3e-11 relative in
decade 10, where one term at 6 167 950 454 dominates). For n > 10^10, n - m pi is computed in integer
arithmetic with pi to 45 decimals, so |sin n| is exact to double precision. Decade sums use math.fsum.

Usage: pi_sin_records_saturation.py OUT.json [--data pi_data.json] [--pred pi_pred.json]
       [--external external_compare.json]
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
NMAX = 10 ** 10
D_MAX = 15
A400905 = "30.3145461591433092429931712996"
# (I, J) pairs per set: n = i p_k + j p_(k-1), 0 <= i < I, |j| <= J. B is the published model.
SETS = {
    "A": [(30, 30)],
    "B": [(60, 60), (400, 20)],
    "C": [(120, 120), (800, 40)],
    "D": [(240, 240), (1600, 80)],
    "E": [(480, 480), (3200, 160)],
}


def convergent_numerators(count):
    p, y = [0, 1], mp.pi
    for _ in range(count):
        ak = int(mp.floor(y))
        p.append(ak * p[-1] + p[-2])
        y = 1 / (y - ak)
    return p[2:]


def candidates(p, grids, lo, hi):
    parts = []
    for k in range(1, len(p)):
        if p[k - 1] > hi:
            break
        for I, J in grids:
            i = np.arange(I, dtype=np.int64)[:, None]
            j = np.arange(-J, J + 1, dtype=np.int64)[None, :]
            n = (i * p[k] + j * p[k - 1]).ravel()
            parts.append(n[(n > lo) & (n <= hi)])
    return np.unique(np.concatenate(parts))


def tail_terms(n):
    """Terms for n > 10^10: n - m pi exact in integers with pi scaled by 10^45 (error below 1e-30)."""
    scale = 10 ** 45
    big_pi = int(mp.floor(mp.pi * scale))
    out = np.empty(n.size)
    for t, v in enumerate(n.tolist()):
        m = (2 * v * scale + big_pi) // (2 * big_pi)
        s = math.sin((v * scale - m * big_pi) / scale)
        out[t] = 1.0 / (float(v) ** 3 * s * s)
    return out


@njit(parallel=True, cache=True)
def terms(n, pa, pb):
    out = np.empty(n.size)
    for t in prange(n.size):
        x = float(n[t])
        v = math.sin(reduced(x, pa, pb))
        out[t] = 1.0 / (x * x * x * v * v)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("out")
    ap.add_argument("--data", default=str(LAB / "pi_data.json"))
    ap.add_argument("--pred", default=str(LAB / "pi_pred.json"))
    ap.add_argument("--external", default=str(LAB / "external_compare.json"))
    args = ap.parse_args()
    mp.mp.dps = 60
    t0 = time.time()
    scan = json.loads(Path(args.data).read_text())["decade_sums"]
    model_b = json.loads(Path(args.pred).read_text())["decade_sums_model"]["B"]
    p = convergent_numerators(40)
    decades = [str(d) for d in range(2, 11)]
    sets = {}
    s10 = mp.mpf(json.loads(Path(args.external).read_text())["rounding"]["S_1e10_scan_rounding_corrected"])
    tail_decades = [str(d) for d in range(11, D_MAX + 1)]
    for name, grids in SETS.items():
        # n = 1 is left out as in pi_pred.json; decade 1 is not compared
        n = candidates(p, grids, 1, NMAX)
        tv = terms(n, PI_A, PI_B)
        dec = np.searchsorted(10 ** np.arange(0, 11, dtype=np.int64), n, side="left")
        sums = {d: math.fsum(tv[dec == int(d)]) for d in decades}
        nt = candidates(p, grids, NMAX, 10 ** D_MAX)
        tt = tail_terms(nt)
        dect = np.searchsorted(10 ** np.arange(0, D_MAX + 1, dtype=np.int64), nt, side="left")
        tail = {d: math.fsum(tt[dect == int(d)]) for d in tail_decades}
        total = s10 + mp.fsum(mp.mpf(v) for v in tail.values())
        gap = np.nonzero(n[:min(n.size, 10 ** 6)] != np.arange(2, min(n.size, 10 ** 6) + 2))[0]
        every_up_to = int(gap[0] + 1) if gap.size else int(n[min(n.size, 10 ** 6) - 1])
        sets[name] = {"grids": grids, "candidates": int(n.size), "covers_every_n_up_to": every_up_to,
                      "scan_over_model": {d: scan[d] / sums[d] for d in decades},
                      "decade_sums": sums,
                      "outside": {d: scan[d] - sums[d] for d in decades},
                      "outside_share": {d: (scan[d] - sums[d]) / scan[d] for d in decades},
                      "tail_candidates": int(nt.size), "tail_decade_sums": tail,
                      "S_1e10_plus_tail": mp.nstr(total, 20),
                      "difference_to_A400905": float(total - mp.mpf(A400905))}
    check_b = {d: abs(sets["B"]["decade_sums"][d] - model_b[d]) / model_b[d] for d in decades}
    out = {"nmax": NMAX, "term_n1": float(1 / mp.sin(1) ** 2), "S_1e10_rounding_corrected": mp.nstr(s10, 20), "A400905": A400905, "sets": sets, "check_B_vs_pi_pred_rel": check_b,
           "outside_E_over_B": {d: sets["E"]["outside"][d] / sets["B"]["outside"][d] if sets["B"]["outside"][d] else None
                                 for d in decades},
           "seconds": time.time() - t0}
    Path(args.out).write_text(json.dumps(out, indent=1))
    for d in decades:
        print(d, " ".join(f"{sets[s]['outside_share'][d]:.3e}" for s in SETS), f"{check_b[d]:.1e}")
    for s in SETS:
        print(s, sets[s]["covers_every_n_up_to"], sets[s]["tail_candidates"], sets[s]["difference_to_A400905"])


if __name__ == "__main__":
    main()
