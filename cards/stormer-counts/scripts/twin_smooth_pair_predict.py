#!/usr/bin/env python3
"""Predictions for the pair-saddle blind test (MDs/30-insights/observations/twin-smooth-pair-saddle.md). No data.

For quarter decades of [10^8, 10^10) and y in {80, 300, 3000, 30000} it writes S_pair (two-dimensional
saddle point, twin_smooth_pair_saddle.py), the earlier S_HT and the expected number of twin pairs
from the HT density (for the expected standard error).
"""

import json
import math
import sys

from lab_twin_smooth_ht import s_ht
from twin_smooth_crypto import ln_density_ht
from twin_smooth_pair_saddle import s_pair

YS = (80, 300, 3000, 30000)
QUARTERS = [8 + 0.25 * k for k in range(8)]


def mean_ln(e0, e1):
    a, b = 10 ** e0, 10 ** e1
    return (b * math.log(b) - b - a * math.log(a) + a) / (b - a)


def main():
    out = []
    for e0 in QUARTERS:
        lnx = mean_ln(e0, e0 + 0.25)
        n = 10 ** (e0 + 0.25) - 10 ** e0
        row = {"lo": e0, "hi": e0 + 0.25, "y": {}}
        for y in YS:
            a, b, sp = s_pair(lnx, y)
            sh = s_ht(lnx, y, 1)[1]
            pairs = n * math.exp(2 * ln_density_ht(lnx, y)) * sp
            row["y"][str(y)] = {"alpha": a, "beta": b, "S_pair": sp, "S_ht": sh, "pairs_expected": pairs,
                                "se_expected": sp / math.sqrt(pairs)}
        out.append(row)
    json.dump(out, open(sys.argv[1], "w"), indent=1)


if __name__ == "__main__":
    main()
