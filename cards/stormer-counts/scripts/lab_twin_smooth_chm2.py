#!/usr/bin/env python3
"""CHM lists of smooth twins with timing and full output (new version of lab_twin_smooth_chm.py).

For T-015 (MDs/00-system/2026-10-09-infra-todo.md) and the record test in
MDs/30-insights/observations/stormer-records-order-statistics.md. The algorithm is the same as in
scripts/lab_twin_smooth_chm.py (Conrey-Holmstrom-McLaughlin, arXiv 1212.5161): start from
1 .. base - 1, and for two known twins r < s with (s - r) | r (s + 1) add t = r (s + 1) / (s - r).
Repeat until no new twin appears. Completeness is not proven: CHM with base 150 misses 313 of the
74 007 known 149-smooth twins (OEIS A002071), among them the largest.

What is new compared with the old script:
- wall time per pass and in total (`timing` in the output);
- the full sorted list of twins as .json.gz (`--full`), so later tests do not rerun CHM;
- `--summary` writes the per-B summary in the format of the old script, used as the gate
  (reproduce MDs/40-agents/lab/twin-smooth-large-n/chm150.json for base 150);
- `--check` verifies on a small base that every twin found is a smooth twin and that CHM agrees
  with a direct sieve below a bound.
"""

import argparse
import gzip
import json
import sys
import time
from multiprocessing import Pool
from pathlib import Path

BS = (30, 40, 50, 60, 70, 80)


def new_from(args):
    known, fresh = args
    found = set()
    for a in fresh:
        for b in known:
            if a == b:
                continue
            r, s = (a, b) if a < b else (b, a)
            d = s - r
            if r * (s + 1) % d == 0:
                found.add(r * (s + 1) // d)
    return found


def chm(base, workers, log=sys.stderr):
    t0 = time.time()
    known = list(range(1, base))
    fresh = list(known)
    passes = []
    with Pool(workers) as pool:
        while fresh:
            tp = time.time()
            known_sorted = sorted(known)
            chunks = [fresh[i::workers * 4] for i in range(workers * 4)]
            found = set()
            for part in pool.imap_unordered(new_from, [(known_sorted, c) for c in chunks if c]):
                found |= part
            pairs = len(fresh) * len(known_sorted)
            have = set(known)
            fresh = sorted(found - have)
            known += fresh
            passes.append({"pass": len(passes) + 1, "known": len(known), "new": len(fresh),
                           "pair_checks": pairs, "seconds": round(time.time() - tp, 2)})
            print(f"base={base} pass {len(passes)}: {len(known)} twins (+{len(fresh)}), "
                  f"{pairs:.3g} pair checks, {time.time() - tp:.1f} s", file=log, flush=True)
    return sorted(known), passes, time.time() - t0


def smooth_part_free(n, B):
    p = 2
    while p <= B and n > 1:
        while n % p == 0:
            n //= p
        p += 1
    return n


def is_smooth(n, B):
    return smooth_part_free(n, B) == 1


def summary(twins):
    out = {}
    for B in BS:
        sub = [n for n in twins if is_smooth(n, B) and is_smooth(n + 1, B)]
        per = {}
        for n in sub:
            if n >= 2:
                d = len(str(n)) - 1
                per[d] = per.get(d, 0) + 1
        out[str(B)] = {"total": len(sub), "per_decade": {str(d): per[d] for d in sorted(per)},
                       "largest": [str(n) for n in sub[-3:]]}
    return out


def check():
    base, bound = 40, 10**6
    twins, _, _ = chm(base, 2, log=open("/dev/null", "w"))
    bad = [n for n in twins if not (is_smooth(n, base - 1) and is_smooth(n + 1, base - 1))]
    assert not bad, f"not smooth twins: {bad[:5]}"
    for B in (13, 23, 37):
        sieve = [n for n in range(1, bound) if is_smooth(n, B) and is_smooth(n + 1, B)]
        mine = [n for n in twins if n < bound and is_smooth(n, B) and is_smooth(n + 1, B)]
        assert sieve == mine, (B, len(sieve), len(mine))
        print(f"  ok  base {base}, B = {B}: {len(mine)} twins below {bound} match the sieve")
    print("check passed")


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--base", type=int, default=150)
    ap.add_argument("--workers", type=int, default=6)
    ap.add_argument("--out", type=Path, help="JSON with timing and counts")
    ap.add_argument("--full", type=Path, help="full sorted list as .json.gz")
    ap.add_argument("--summary", type=Path, help="per-B summary in the format of the old script")
    ap.add_argument("--check", action="store_true")
    args = ap.parse_args()
    if args.check:
        check()
        return
    twins, passes, total = chm(args.base, args.workers)
    res = {"base": args.base, "base_total": len(twins), "passes": len(passes),
           "workers": args.workers, "timing": {"total_seconds": round(total, 2), "per_pass": passes},
           "largest": [str(n) for n in twins[-10:]], "max_bits": round(twins[-1].bit_length(), 1)}
    text = json.dumps(res, indent=1)
    if args.out:
        args.out.write_text(text)
    else:
        print(text)
    if args.full:
        with gzip.open(args.full, "wt") as f:
            json.dump({"base": args.base, "count": len(twins), "twins": [str(n) for n in twins]}, f)
    if args.summary:
        args.summary.write_text(json.dumps(summary(twins), indent=1))


if __name__ == "__main__":
    main()
