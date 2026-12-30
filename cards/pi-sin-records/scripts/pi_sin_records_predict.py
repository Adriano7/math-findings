#!/usr/bin/env python3
"""Records of min |sin n| and the Flint-Hills series from the continued fraction of pi (no scan).

For the blind test MDs/30-insights/observations/pi-sin-records.md. |sin n| = sin(pi ||n / pi||), so a new
minimum of |sin n| is a new minimum of ||n / pi||, the distance from n / pi to the nearest integer. By
Lagrange's theorem on best approximations of the second kind, the n where ||n theta|| reaches a new
minimum are exactly the denominators of the convergents of theta. For theta = 1 / pi those are the
numerators p_k of the convergents p_k / q_k of pi. So the prediction is: records of min |sin n| are the
p_k (plus the trivial start n = 1), with no intermediate fractions.

For each convergent (mpmath, 60 digits): p_k, q_k, a_(k+1), |sin p_k| exactly, the estimate
1 / (q_k a_(k+1) + q_(k-1)) for |p_k - q_k pi| (exact with the complete quotient in place of a_(k+1)),
and the Flint-Hills term 1 / (p_k^3 sin^2 p_k) with its estimate a_(k+1)^2 / (pi^2 p_k) up to a factor
(1 + q_(k-1) / (q_k a_(k+1)))^-2.

Decade sums of the series from near-multiples of convergents: the large terms 1 / (n^3 sin^2 n) sit at
n with small ||n / pi||, and those n are small integer combinations n = i p_k + j p_(k-1) (multiples of a
good approximation, and intermediate fractions). The model sums the exact terms over all such n with
0 <= i < I, |j| <= I, per decade (10^(d-1), 10^d]. It is a subset of the series, so the measured decade
sum can only be larger; the prediction is by how much (the background of all other n). Two sets are
summed, to show where the model has saturated: A = {0 <= i < 30, |j| <= 30} and
B = {0 <= i < 60, |j| <= 60} plus {0 <= i < 400, |j| <= 20} (long runs of multiples of 355 reach i ~ 300).

Usage: pi_sin_records_predict.py OUT.json [--nmax 1e12]
"""

import argparse
import json

import mpmath as mp

mp.mp.dps = 60


def convergents(x, count):
    a, p, q = [], [0, 1], [1, 0]
    y = x
    for _ in range(count):
        ak = int(mp.floor(y))
        a.append(ak)
        p.append(ak * p[-1] + p[-2])
        q.append(ak * q[-1] + q[-2])
        y = 1 / (y - ak)
    return a, p[2:], q[2:]


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("out")
    ap.add_argument("--nmax", type=float, default=1e12)
    args = ap.parse_args()
    a, p, q = convergents(mp.pi, 40)
    rows = []
    for k in range(len(p) - 1):
        if p[k] > args.nmax:
            break
        s = abs(mp.sin(p[k]))
        qm1 = q[k - 1] if k > 0 else 0
        est = 1 / mp.mpf(q[k] * a[k + 1] + qm1)
        term = 1 / (mp.mpf(p[k]) ** 3 * s * s)
        rows.append({
            "k": k, "p": p[k], "q": q[k], "a_next": a[k + 1],
            "abs_sin": float(s), "abs_sin_str": mp.nstr(s, 20),
            "estimate_1_over_qa": float(est), "ratio_sin_to_estimate": float(s / est),
            "fh_term": float(term), "fh_term_estimate": float(mp.mpf(a[k + 1]) ** 2 / (mp.pi ** 2 * p[k])),
        })
    records = [1] + [r["p"] for r in rows]
    decades = {}
    def combos(I, J):
        return {i * p[k] + j * p[k - 1] for k in range(1, len(p)) for i in range(I) for j in range(-J, J + 1)}

    for name, cand in (("A", combos(30, 30)), ("B", combos(60, 60) | combos(400, 20))):
        # | {3} is redundant (k = 1, i = 0, j = 1 already gives 3); kept, the script is frozen with the predictions
        cand = {n for n in cand if 0 < n <= args.nmax} | {3}
        sums = {}
        for n in cand:
            d = len(str(n - 1)) if n > 1 else 0
            sums[d] = sums.get(d, 0.0) + float(1 / (mp.mpf(n) ** 3 * mp.sin(n) ** 2))
        decades[name] = {str(d): sums.get(d, 0.0) for d in range(1, len(str(int(args.nmax))))}
    out = {"cf_pi": a[:30], "records_predicted": records, "convergents": rows,
           "decade_sums_model": decades, "decade_note": "key d = sum over n in (10^(d-1), 10^d], outer keys = candidate sets A, B",
           "note": "records of min |sin n| for 1 <= n <= nmax: n = 1 and the numerators p_k"}
    json.dump(out, open(args.out, "w"), indent=1)
    for r in rows:
        print(r["k"], r["p"], r["a_next"], f'{r["abs_sin"]:.3e}', f'{r["fh_term"]:.4g}', f'{r["fh_term_estimate"]:.4g}')


if __name__ == "__main__":
    main()
