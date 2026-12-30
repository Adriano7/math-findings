#!/usr/bin/env python3
"""Flint-Hills partial sums from the scan against values published by others, and the rounding of the scan.

Reads the scan to 10^10 (pi_data.json), a scan to 25 000 (pi_data_25000.json), the convergents and model B
(pi_pred.json) and the tail against OEIS A400905 (tail.json), and writes:

- the Haskell wiki reference output for N = 25 000 next to the scan;
- the bigcompute.science checkpoints for N = 10^6 .. 10^10. Each checkpoint there adds the terms at all 19
  convergent numerators up to 10^10, so the terms with N < p_k <= 10^10 (fh_term in pi_pred.json) are
  subtracted before the comparison;
- the rounding of the scan: S(N) summed exactly in mpmath (40 digits) for N <= 10^5 against the scan.
  Above 10^5 the decade sums of the scan agree to 3.3e-18 with a term-by-term math.fsum
  (pi_flint_hills_lower_bound.py --check). S(10^10) is the exact sum to 10^5 plus decades 6-10 added in
  mpmath. Carrying the offset at 10^5 over through the scan's partial sums, as an earlier version did, is
  wrong by 5.6e-16: each partial sum is one double (ulp 3.6e-15 near 30.3);
- the budget of the difference to A400905: scan rounding, and the part of each decade outside model B,
  which the tail above 10^10 leaves out.

Usage: pi_sin_records_external.py OUT.json [--data pi_data.json] [--small pi_data_25000.json]
       [--pred pi_pred.json] [--tail tail.json]   (defaults: the published files next to this card's data)
"""

import argparse
import json
from pathlib import Path

import mpmath as mp

LAB = Path(__file__).resolve().parent.parent / "MDs/40-agents/lab/pi-sin-records"

HASKELL = {"source": "Haskell wiki, Shootout/Partial sums, reference output",
           "url": "https://wiki.haskell.org/Shootout/Partial_sums", "N": 25000, "value": "30.314520404"}
# Values as printed on the page (14 decimals); the page is dated 2026-03-29 and signed "cahlen".
BIGCOMPUTE = {"source": "Flint Hills Series: Partial Sums to 10^10 with Spike Decomposition, bigcompute.science",
              "url": "https://bigcompute.science/experiments/flint-hills-series/", "date": "2026-03-29",
              "code": "https://github.com/cahlen/idontknow/tree/52a9539da98fd88fbb93b876dce73fb243b0f1f8/"
                      "scripts/experiments/flint-hills",
              "accessed": "2026-10-15",
              "values": {"6": "30.31454612095634", "7": "30.31454612095634", "8": "30.31454612095634",
                         "9": "30.31454612261891", "10": "30.31454612296317"}}


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("out")
    ap.add_argument("--data", default=str(LAB / "pi_data.json"))
    ap.add_argument("--small", default=str(LAB / "pi_data_25000.json"))
    ap.add_argument("--pred", default=str(LAB / "pi_pred.json"))
    ap.add_argument("--tail", default=str(LAB / "tail.json"))
    args = ap.parse_args()
    data = json.loads(Path(args.data).read_text())
    small = json.loads(Path(args.small).read_text())
    pred = json.loads(Path(args.pred).read_text())
    tail = json.loads(Path(args.tail).read_text())
    mp.mp.dps = 40

    scan_25000 = small["total"]
    haskell = dict(HASKELL, scan=scan_25000, difference=float(mp.mpf(scan_25000) - mp.mpf(HASKELL["value"])))

    checkpoints = []
    for e, v in BIGCOMPUTE["values"].items():
        n = 10 ** int(e)
        above = [c for c in pred["convergents"] if n < c["p"] <= 10 ** 10]
        corrected = mp.mpf(v) - mp.fsum(mp.mpf(c["fh_term"]) for c in above)
        scan = data["partial_sums"][str(n)]
        checkpoints.append({"N": str(n), "published": v, "convergent_terms_removed": len(above),
                            "corrected": mp.nstr(corrected, 20), "scan": scan,
                            "corrected_minus_scan": float(corrected - mp.mpf(scan))})
    bigcompute = dict(BIGCOMPUTE, checkpoints=checkpoints)

    exact, s = {}, mp.mpf(0)
    for n in range(1, 10 ** 5 + 1):
        s += 1 / (mp.mpf(n) ** 3 * mp.sin(n) ** 2)
        if str(n) in data["partial_sums"]:
            exact[str(n)] = s
    rounding = {"exact_partial_sums": {k: mp.nstr(v, 25) for k, v in exact.items()},
                "scan_minus_exact": {k: float(mp.mpf(data["partial_sums"][k]) - v) for k, v in exact.items()}}
    s10 = exact["100000"] + mp.fsum(mp.mpf(data["decade_sums"][str(d)]) for d in range(6, 11))
    shift = s10 - mp.mpf(data["partial_sums"]["10000000000"])
    rounding["S_1e10_scan_rounding_corrected"] = mp.nstr(s10, 22)

    model_b = pred["decade_sums_model"]["B"]
    outside = {d: data["decade_sums"][d] - model_b[d] for d in ("7", "8", "9", "10")}
    budget = {"difference_to_A400905": tail["difference"], "scan_rounding": float(-shift),
              "rest": float(mp.mpf(tail["difference"]) + shift),
              "outside_model_B_by_decade": outside,
              "note": "rest = the part of decades 11-15 outside model B plus the cut at 10^15 (about 1.4e-15, "
                      "far_terms_1e15_1e30 in lower_bound.json); outside_model_B_by_decade shows how that part shrinks per decade"}
    out = {"haskell": haskell, "bigcompute": bigcompute, "rounding": rounding, "A400905_budget": budget}
    print(json.dumps(out, indent=1))
    Path(args.out).write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
