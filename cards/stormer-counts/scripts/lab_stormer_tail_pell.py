#!/usr/bin/env python3
"""Square part of x(x + 1) for the largest smooth twins against the pair model on a grid (measurement).

For the blind test MDs/30-insights/observations/stormer-tail-pell.md (predictions in 3b89942, written
before this script). Inputs:
- MDs/40-agents/lab/stormer-records-order-statistics/msvw-all200twins.txt.gz: all 199-smooth twins x
  (Mulder-Sterner-van Woerden, Zenodo 18234089, complete by their Conjecture 7.1);
- MDs/40-agents/lab/stormer-tail-pell/pell_pred_0.01.json: levels X_m, the model mean mu_k of
  M = ln D / ln(2x + 1) per whole bit of log2 x, the null distributions of the statistics.

D is the squarefree part of x(x + 1), checked by D v^2 = x(x + 1) for an integer v. mu_k(x) is
interpolated linearly between whole bits; second differences of mu_k are below 0.001 per bit^2 at
40-100 bits, so the interpolation moves mu by under 0.0002 (null SD of d_diff: 0.0145). Checks: counts
for k = 20..36 against OEIS A002071.

--pred PATH takes another prediction file of scripts/stormer_tail_pell_predict.py; its "regions"
(made with --regions) set the bands. The default reproduces pell_data.json of stormer-tail-pell.
For stormer-tail-pell-calibration (predictions in 41d01c9) the control band X_1000-X_300 is the
measured one: --pred MDs/40-agents/lab/stormer-tail-pell-calibration/cal_pred_0.01.json.

Usage: lab_stormer_tail_pell.py OUT.json [--pred PRED.json]
"""

import argparse
import gzip
import json
import math
from pathlib import Path

from lab_stormer_records import A002071, PRIMES
from lab_stormer_tail_grid import p_upper, quantile

LAB = Path(__file__).resolve().parent.parent / "MDs/40-agents/lab"
H_SAME_MAX = -0.011
STATS = ("d_tail", "d_ctrl", "d_diff", "d_tail10", "f_tail", "f_ctrl", "f_diff")


def factor(n):
    f = {}
    for p in PRIMES:
        while n % p == 0:
            f[p] = f.get(p, 0) + 1
            n //= p
        if n == 1:
            return f
    raise ValueError("not 293-smooth")


def interp(grid, b):
    for (b0, m0, _), (b1, m1, _) in zip(grid, grid[1:]):
        if b0 <= b < b1:
            return m0 + (m1 - m0) * (b - b0) / (b1 - b0)
    raise ValueError(b)


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("out", type=Path)
    ap.add_argument("--pred", type=Path, default=LAB / "stormer-tail-pell/pell_pred_0.01.json")
    args = ap.parse_args()
    pred = json.loads(args.pred.read_text())
    r_lo, r_hi, r_deep = (str(v) for v in pred.get("regions", (300, 30, 10)))
    xs = [int(v) for v in gzip.open(LAB / "stormer-records-order-statistics/msvw-all200twins.txt.gz", "rt").read().split()]
    assert len(set(xs)) == len(xs)
    rows = []
    for x in xs:
        fab = {**factor(x), **factor(x + 1)}
        assert max(fab) <= 199, x
        D = math.prod(p for p, e in fab.items() if e % 2)
        v = math.isqrt(x * (x + 1) // D)
        assert D * v * v == x * (x + 1), x
        rows.append((math.log2(x), max(fab), math.log(D) / math.log(2 * x + 1)))
    out = {"inputs": {"msvw": len(xs)}, "a002071_check": {}}
    if "regions" in pred:
        out["regions"] = pred["regions"]
    for k, v in A002071.items():
        out["a002071_check"][str(k)] = [sum(1 for r in rows if r[1] <= PRIMES[k - 1]), v]
    out["checks_pass"] = all(a == b for a, b in out["a002071_check"].values())

    tot = {key: 0.0 for key in ("dt", "nt", "lt", "dc", "nc", "lc", "d10", "n10")}
    per_k = []
    for r in pred["per_k"]:
        k, B, lev, grid = r["k"], r["B"], r["levels_log2"], r["mu_grid"]
        sel = [(b, m, m - interp(grid, b)) for b, pm, m in rows if pm <= B and b > lev[r_lo]]
        tail = [s for s in sel if s[0] > lev[r_hi]]
        ctrl = [s for s in sel if s[0] <= lev[r_hi]]
        t10 = [s for s in tail if s[0] > lev[r_deep]]
        for name, part, keys in (("tail", tail, ("dt", "nt", "lt")), ("ctrl", ctrl, ("dc", "nc", "lc"))):
            tot[keys[0]] += sum(s[2] for s in part)
            tot[keys[1]] += len(part)
            tot[keys[2]] += sum(s[2] < 0 for s in part)
        tot["d10"] += sum(s[2] for s in t10)
        tot["n10"] += len(t10)
        per_k.append({"k": k, "B": B, "n_tail": len(tail), "n_ctrl": len(ctrl), "n_tail10": len(t10),
                      "mean_M_tail": sum(s[1] for s in tail) / len(tail),
                      "model_M_tail": r[f"tail_above_X{r_hi}"]["mean_M"],
                      "mean_M_ctrl": sum(s[1] for s in ctrl) / len(ctrl),
                      "model_M_ctrl": r[f"control_X{r_lo}_X{r_hi}"]["mean_M"],
                      "d_tail": sum(s[2] for s in tail) / len(tail), "d_ctrl": sum(s[2] for s in ctrl) / len(ctrl)})
    out["per_k"] = per_k
    stats = {"d_tail": tot["dt"] / tot["nt"], "d_ctrl": tot["dc"] / tot["nc"], "d_tail10": tot["d10"] / tot["n10"],
             "f_tail": tot["lt"] / tot["nt"], "f_ctrl": tot["lc"] / tot["nc"]}
    stats["d_diff"] = stats["d_tail"] - stats["d_ctrl"]
    stats["f_diff"] = stats["f_tail"] - stats["f_ctrl"]
    null = pred["null"]
    out["cells"] = {"tail": tot["nt"], "ctrl": tot["nc"], "tail10": tot["n10"]}
    out["stats"] = {key: {"obs": stats[key], "p_upper": p_upper(null[key], stats[key]),
                          "p_lower": 1 - p_upper(null[key], stats[key]),
                          "null_q025": quantile(null[key], 0.025), "null_q975": quantile(null[key], 0.975)}
                    for key in STATS}
    dd = stats["d_diff"]
    lo, hi = quantile(null["d_diff"], 0.025), quantile(null["d_diff"], 0.975)
    q01, q99 = quantile(null["d_diff"], 0.01), quantile(null["d_diff"], 0.99)
    verdict = "H0" if lo <= dd <= hi else "H_Pell" if dd <= q01 else "fewer_squares" if dd >= q99 else "inconclusive"
    cl, ch = quantile(null["d_ctrl"], 0.025), quantile(null["d_ctrl"], 0.975)
    out["criteria"] = {"c1_d_diff": dd, "c1_H0_interval": [lo, hi], "c1_H_Pell_threshold": q01,
                       "c1_fewer_squares_threshold": q99, "verdict": verdict,
                       "c2_d_ctrl": stats["d_ctrl"], "c2_interval": [cl, ch], "c2_pass": cl <= stats["d_ctrl"] <= ch}
    if "regions" in pred:
        # stormer-tail-pell-calibration: the band is the "ctrl" region; H_same threshold fixed in the entry
        db = stats["d_ctrl"]
        verdict = "H0" if cl <= db <= ch else "H_same" if db <= H_SAME_MAX else "inconclusive" if db < cl else "opposite"
        out["calibration"] = {"d_band": db, "H0_interval": [cl, ch], "H_same_max": H_SAME_MAX, "verdict": verdict,
                              "f_band": stats["f_ctrl"], "f_q975": quantile(null["f_ctrl"], 0.975)}
    args.out.write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
