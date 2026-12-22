#!/usr/bin/env python3
"""
Companion driver to reproduce `cert_v1/replay_arb_122_rc4.log` on all 122 small
cases (<= 1,000 leaves) at both 80-bit and 128-bit Arb precision using the
frozen `cert_v1/verify_arb_full.py` verifier.

This convenience script lives outside the frozen `cert_v1/` directory so that
all 146 SHA-256 digests in `cert_v1/SHA256SUMS` remain 100% untouched.
"""
from __future__ import annotations

import json
import os
import sys
import time
from multiprocessing import Pool
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
CERT_DIR = ROOT / "cert_v1"
NODES_DIR = CERT_DIR / "nodes"

sys.path.insert(0, str(CERT_DIR))
import verify_arb_full as VAF  # noqa: E402


def run_small_cases(prec: int, max_leaves: int = 1000, workers: int = 7) -> None:
    cases = []
    for n0 in range(6):
        for n1 in range(8 - n0):
            for m in range(4):
                p = NODES_DIR / f"case_{n0}_{n1}_{m}.json"
                if not p.exists():
                    raise FileNotFoundError(f"Missing certificate file: {p}")
                data = json.loads(p.read_text(encoding="ascii"))
                n_leaves = sum(1 for rec in data["nodes"] if rec and rec[0] == "L")
                if n_leaves <= max_leaves:
                    cases.append((n0, n1, m, str(p), prec))

    t0 = time.time()
    tot = {
        "leaves": 0,
        "rt_leaves": 0,
        "p_leaves": 0,
        "infeas": 0,
        "empty": 0,
        "splits": 0,
        "sub_boxes": 0,
    }
    fails = []
    with Pool(workers) as pool:
        for case, ok, err, cnts, _dt in pool.imap_unordered(VAF.verify_case_file, cases):
            if not ok:
                fails.append((case, err))
            else:
                for k in tot:
                    tot[k] += cnts[k]

    dt = time.time() - t0
    if fails:
        print(f"FAIL {len(fails)}/{len(cases)} small cases at {prec}-bit Arb: {fails}", file=sys.stderr)
        sys.exit(1)
    print(f"PASS {len(cases)}/{len(cases)} small cases (<={max_leaves} leaves) at {prec}-bit Arb in {dt:.1f}s: {tot}")


def main() -> None:
    workers = int(sys.argv[1]) if len(sys.argv) > 1 else 7
    run_small_cases(80, max_leaves=1000, workers=workers)
    run_small_cases(128, max_leaves=1000, workers=workers)


if __name__ == "__main__":
    main()
