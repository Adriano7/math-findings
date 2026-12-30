#!/usr/bin/env python3
"""Two-dimensional saddle point for twin smooth numbers n, n + 1 (no data).

Single numbers (Hildebrand-Tenenbaum): smooth n near x correspond to exponent vectors v over primes
p <= y with S(v) = sum v_p ln p = ln x. Their counting density g(t) has Laplace transform
zeta(s, y) = prod 1 / (1 - p^-s), and the local density of smooth numbers is g(ln x) / x.

Pairs: a smooth twin is a pair of exponent vectors (v, w) that never share a prime, with
e^S(w) - e^S(v) = 1. Among pairs with a given divisibility pattern the chance that m - n = 1 changes
by a local factor per prime: lambda1 = p / (p - 1) when p divides one of them, lambda0 =
p (p - 2) / (p - 1)^2 when it divides neither (also for every p > y). The weighted pair count G(t1, t2)
has transform Z(s1, s2) = prod_{p <= y} [lambda0 + lambda1 (A(s1) + A(s2))] * prod_{p > y} lambda0,
A(s) = p^-s / (1 - p^-s). Then

  S_pair = G(t, t) / g(t)^2,  t = ln x,

with both G and g from saddle points. Evaluating Z at the single-number saddle alpha instead of
re-optimising gives exactly the earlier S_HT; S_pair adds the shift of the saddle and the Gaussian
determinant. See MDs/30-insights/observations/twin-smooth-pair-saddle.md.
"""

import math

from lab_twin_smooth_ht import PRIMES, alpha

_TAIL = {}


def tail(y):
    """sum over primes y < p <= 10^7 of ln lambda0; the rest is below 1e-7."""
    if y not in _TAIL:
        _TAIL[y] = sum(math.log(p * (p - 2) / (p - 1) ** 2) for p in PRIMES if p > y and p > 2)
    return _TAIL[y]


def single_terms(s, ps):
    """ln zeta, -d/ds ln zeta, d2/ds2 ln zeta at s."""
    lz = g1 = g2 = 0.0
    for p in ps:
        lp = math.log(p)
        r = p ** -s
        lz -= math.log(1 - r)
        g1 += lp * r / (1 - r)
        g2 += lp * lp * r / (1 - r) ** 2
    return lz, g1, g2


def pair_terms(s, ps, y):
    """On the diagonal s1 = s2 = s: ln Z, -d/ds1 ln Z, d2/ds1^2 ln Z and d2/ds1 ds2 ln Z."""
    lz = tail(y)
    g1 = h11 = h12 = 0.0
    for p in ps:
        lp = math.log(p)
        r = p ** -s
        a = r / (1 - r)
        a1 = -lp * r / (1 - r) ** 2
        a2 = lp * lp * r * (1 + r) / (1 - r) ** 3
        lam0 = p * (p - 2) / (p - 1) ** 2
        lam1 = p / (p - 1)
        f = lam0 + 2 * lam1 * a
        lz += math.log(f)
        g1 -= lam1 * a1 / f
        h11 += lam1 * a2 / f - (lam1 * a1 / f) ** 2
        h12 -= (lam1 * a1) ** 2 / f ** 2
    return lz, g1, h11, h12


def s_pair(lnx, y):
    ps = [p for p in PRIMES if p <= y]
    a = alpha(lnx, y)
    lz1, _, sig2 = single_terms(a, ps)
    lo, hi = 1e-4, 3.0
    for _ in range(200):
        mid = (lo + hi) / 2
        if pair_terms(mid, ps, y)[1] > lnx:
            lo = mid
        else:
            hi = mid
    b = (lo + hi) / 2
    lz2, _, h11, h12 = pair_terms(b, ps, y)
    det = h11 * h11 - h12 * h12
    ln_g2 = 2 * a * lnx + 2 * lz1 - math.log(2 * math.pi * sig2)
    ln_G = 2 * b * lnx + lz2 - math.log(2 * math.pi * math.sqrt(det))
    return a, b, math.exp(ln_G - ln_g2)


if __name__ == "__main__":
    for lnx, y in ((20.4, 100), (20.4, 1000), (16.1, 60), (20.7, 60)):
        print(lnx, y, s_pair(lnx, y))
