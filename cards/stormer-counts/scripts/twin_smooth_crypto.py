#!/usr/bin/env python3
"""Twin-smooth factors at the parameters of isogeny-cryptography papers (extrapolation, no data).

For each (size of n in bits, smoothness bound B) it prints:
  u          ln n / ln B
  d_HT/rho   Hildebrand-Tenenbaum local density of B-smooth numbers divided by Dickman rho(u)
  S_HT       the twin factor from lab_twin_smooth_ht.py (upper bound on the true S where tested)
  net        (d_HT/rho)^2 * S_HT, the error factor of the plain rho(u)^2 estimate for a pair
Parameters come from arXiv 2509.17699 (Table 1 and the twins listed in sections 1 and 7).
See MDs/30-insights/observations/twin-smooth-crypto-extrapolation.md.
"""

import math

import numpy as np

from lab_twin_smooth_ht import PRIMES, alpha, s_ht

H = 1e-4
U_MAX = 60
CASES = [
    ("provably optimal twin", 64, 100), ("heuristic optimal twin", 75, 113), ("Table 1", 91.14, 200),
    ("twin (9)", 95, 199), ("Table 1", 154.42, 500), ("conjectured optimal", 180, 647), ("twin (1)", 196, 751),
    ("largest found, twin (2)", 213, 997), ("Table 1", 226.66, 1000), ("cryptographic target", 256, 1250),
    ("Table 1", 329.58, 2000), ("Table 1", 767.1, 10000),
]


def dickman_table():
    """rho from u rho(u) = integral over [u - 1, u]; only positive terms, so tiny values stay accurate.

    The window sum is updated incrementally and recomputed exactly every 1000 steps, because a global
    cumulative sum would lose the tiny values to cancellation.
    """
    per = int(round(1 / H))
    n = int(U_MAX / H) + 1
    rho = np.ones(n)
    window = 0.0
    for i in range(per + 1, n):
        if (i - per - 1) % 1000 == 0:
            window = float(np.sum(rho[i - per + 1:i]))
        else:
            window += rho[i - 1] - rho[i - per]
        rho[i] = H * (rho[i - per] / 2 + window) / (i * H - H / 2)
    return rho


def ln_density_ht(lnx, y):
    a = alpha(lnx, y)
    ps = [p for p in PRIMES if p <= y]
    lnzeta = -sum(math.log(1 - p ** -a) for p in ps)
    sig2 = sum(math.log(p) ** 2 * p ** a / (p ** a - 1) ** 2 for p in ps)
    return math.log(a) + a * lnx + lnzeta - math.log(a * math.sqrt(2 * math.pi * sig2)) - lnx


def main():
    rho = dickman_table()
    print("case | bits | B | u | alpha | d_HT/rho | S_HT | net")
    for name, bits, B in CASES:
        lnx = bits * math.log(2)
        u = lnx / math.log(B)
        r = ln_density_ht(lnx, B) - math.log(rho[int(round(u / H))])
        a, s = s_ht(lnx, B, 1)
        print(f"{name} | {bits} | {B} | {u:.1f} | {a:.4f} | {math.exp(r):.2f} | {s:.4f} | {math.exp(2 * r) * s:.3f}")


if __name__ == "__main__":
    main()
