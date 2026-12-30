#!/usr/bin/env python3
"""Verify a published card: file checksums, external files and reproduced results (standard library only).

Run from the card directory:
  python3 scripts/publish_verify.py                  check MANIFEST.sha256 and, where present, the
                                                     external files listed in EXTERNAL.sha256
  python3 scripts/publish_verify.py FILE PATH        compare the canonical hash of FILE (your rerun)
                                                     with the one recorded for PATH in CANONICAL.sha256
  python3 scripts/publish_verify.py --hash FILE      print the canonical hash of FILE

Canonical hash: sha256 of the decompressed content; for JSON the run-time fields (TIME_KEYS) are
dropped and keys sorted first, so a rerun that differs only in timing or in the gzip header matches.
"""

import gzip
import hashlib
import json
import sys
from pathlib import Path

TIME_KEYS = {"seconds", "seconds_grid", "total_seconds", "workers"}


def sha256_bytes(b):
    return hashlib.sha256(b).hexdigest()


def read_plain(path):
    b = Path(path).read_bytes()
    return gzip.decompress(b) if str(path).endswith(".gz") else b


def strip_time(o):
    if isinstance(o, dict):
        return {k: strip_time(v) for k, v in o.items() if k not in TIME_KEYS}
    if isinstance(o, list):
        return [strip_time(v) for v in o]
    return o


def canonical_hash(path):
    b = read_plain(path)
    name = str(path)[:-3] if str(path).endswith(".gz") else str(path)
    if name.endswith(".json"):
        obj = strip_time(json.loads(b))
        b = json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=False).encode()
    return sha256_bytes(b)


def read_sums(path):
    out = {}
    if Path(path).exists():
        for line in Path(path).read_text().splitlines():
            if line.strip():
                h, p = line.split(maxsplit=1)
                out[p.strip()] = h
    return out


def verify_card():
    bad = 0
    sums = read_sums("MANIFEST.sha256")
    if not sums:
        sys.exit("MANIFEST.sha256 not found: run from the card directory")
    for p, h in sums.items():
        if not Path(p).exists():
            print(f"missing   {p}")
            bad += 1
        elif sha256_bytes(Path(p).read_bytes()) != h:
            print(f"CHANGED   {p}")
            bad += 1
    print(f"{len(sums) - bad} of {len(sums)} shipped files match MANIFEST.sha256")
    ext = read_sums("EXTERNAL.sha256")
    present = [p for p in ext if Path(p).exists()]
    for p in present:
        ok = sha256_bytes(read_plain(p)) == ext[p]
        print(f"{'ok' if ok else 'CHANGED':9} {p} (external)")
        bad += not ok
    for p in ext:
        if p not in present:
            print(f"absent    {p} (external, download it, see EXTERNAL.md)")
    return bad


def main():
    args = sys.argv[1:]
    if not args:
        sys.exit(1 if verify_card() else 0)
    if args[0] == "--hash" and len(args) == 2:
        print(canonical_hash(args[1]))
        return
    if len(args) == 2:
        recorded = read_sums("CANONICAL.sha256").get(args[1])
        if recorded is None:
            sys.exit(f"{args[1]} is not in CANONICAL.sha256")
        same = canonical_hash(args[0]) == recorded
        print("same" if same else "DIFFERENT")
        sys.exit(0 if same else 1)
    sys.exit(__doc__)


if __name__ == "__main__":
    main()
