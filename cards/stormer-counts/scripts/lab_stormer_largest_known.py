#!/usr/bin/env python3
"""Largest known smooth twins for B = 211..541 against the pair model on a grid (measurement).

For the blind test MDs/30-insights/observations/stormer-largest-known.md (predictions in c5b5e6f, written
before the data file was downloaded). Input: MDs/40-agents/lab/stormer-largest-known/
newtwins_largest_collect.txt (Zenodo 18234089, Mulder-Sterner-van Woerden, MIT), lines
"-- B ----- r ---- where found --", r and r + 1 the twin. Each entry is factored by trial division;
the reading ("increment": P+(r(r + 1)) = B, "cumulative": P+ <= B, entries non-decreasing in B) follows
the rule fixed in the entry. Control: entries for B = 101..199 against the complete 199-smooth list.

Usage: lab_stormer_largest_known.py OUT.json
"""

import argparse
import gzip
import json
import math
import re
from pathlib import Path

import numpy as np

from lab_twin_smooth_ht import PRIMES
from lab_stormer_tail_grid import p_upper
from stormer_largest_known_predict import SETS, load_lams, u_inc, v_cum

LAB = Path(__file__).resolve().parent.parent / "MDs/40-agents/lab"
SMALL = [p for p in range(2, 1200) if all(p % q for q in range(2, int(p ** 0.5) + 1))]


def pplus(n):
    m = 1
    for p in SMALL:
        if n % p == 0:
            m = p
            while n % p == 0:
                n //= p
        if n == 1:
            break
    return m if n == 1 else None


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("out", type=Path)
    args = ap.parse_args()
    text = (LAB / "stormer-largest-known/newtwins_largest_collect.txt").read_text()
    entries = {}
    for line in text.splitlines():
        m = re.match(r"^--\s+(\d+)\s+-+\s+(\d+)\s+-+\s+(.*?)\s+-+\s*$", line)
        if m:
            B, r = int(m.group(1)), int(m.group(2))
            entries[B] = {"r": r, "where": m.group(3)}
    kof = {p: i + 1 for i, p in enumerate(PRIMES[:200])}
    for B, e in entries.items():
        a, b = pplus(e["r"]), pplus(e["r"] + 1)
        e["Pplus"] = max(a, b) if a and b else None
        e["k"] = kof.get(B)
    ks = [kof[B] for B in sorted(entries) if B in kof and 47 <= kof[B] <= 100]
    inc = all(entries[PRIMES[k - 1]]["Pplus"] == PRIMES[k - 1] for k in ks)
    vals = [entries[PRIMES[k - 1]]["r"] for k in ks]
    cum = all(entries[PRIMES[k - 1]]["Pplus"] <= PRIMES[k - 1] for k in ks) and all(x <= y for x, y in zip(vals, vals[1:]))
    reading = "increment" if inc else "cumulative" if cum else "mixed"

    # control against the complete 199-smooth list
    msvw = [int(v) for v in gzip.open(LAB / "stormer-records-order-statistics/msvw-all200twins.txt.gz", "rt").read().split()]
    top_inc = {}
    for x in msvw:
        p = max(pplus(x), pplus(x + 1))
        top_inc[p] = max(top_inc.get(p, 0), x)
    control = {str(B): [entries[B]["r"], top_inc.get(B)] for B in sorted(entries) if 101 <= B <= 199}
    control_ok = all(a == b for a, b in control.values())

    lams = load_lams("0.005")
    pred = json.loads((LAB / "stormer-largest-known/lk_pred.json").read_text())
    per_k = []
    for k in ks:
        B = PRIMES[k - 1]
        e = entries[B]
        lx = math.log2(e["r"])
        per_k.append({"k": k, "B": B, "r": str(e["r"]), "log2": lx, "Pplus": e["Pplus"], "where": e["where"],
                      "U": u_inc(lams, k, lx) if e["Pplus"] == B else None, "V": v_cum(lams, k, lx),
                      "Lambda_k": lams[k](lx), "DeltaLambda_k": lams[k](lx) - lams[k - 1](lx)})
    stats = {}
    for name, (k0, k1) in SETS.items():
        if name == "calibration":
            continue
        rows = [r for r in per_k if k0 <= r["k"] <= k1]
        for key, m in (("U", "increment"), ("V", "cumulative")):
            v = [r[key] for r in rows if r[key] is not None]
            null = pred[m][name]
            obs = float(np.mean(v))
            stats[f"{key}_{name}"] = {"n": len(v), "mean": obs, "p_upper": p_upper(null["null"], obs),
                                      "q025": null["q"]["0.025"], "q975": null["q"]["0.975"], "q99": null["q"]["0.99"]}
    main_key = "U_all" if reading != "cumulative" else "V_all"
    s = stats[main_key]
    verdict = "H1" if s["mean"] >= s["q99"] else "H0" if s["q025"] <= s["mean"] <= s["q975"] else \
        "H_low" if s["mean"] < s["q025"] else "inconclusive"
    out = {"file_sha256": "51d4f467944358572778384757c131fa927163f9d49c6c71e30cf29894b41ba1",
           "entries": len(entries), "reading": reading, "control_101_199_equal": control_ok, "control": control,
           "per_k": per_k, "stats": stats, "main": main_key, "verdict": verdict,
           "where_counts": {w: sum(1 for r in per_k if r["where"] == w) for w in sorted({r["where"] for r in per_k})}}
    args.out.write_text(json.dumps(out, indent=1))
    print(json.dumps({k: out[k] for k in ("entries", "reading", "control_101_199_equal", "stats", "main", "verdict", "where_counts")}, indent=1))
    print([(r["k"], r["B"], round(r["log2"], 1), round(r["U"], 3) if r["U"] is not None else None, r["where"]) for r in per_k])


if __name__ == "__main__":
    main()
