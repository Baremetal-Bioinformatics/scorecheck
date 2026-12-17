"""Stratified large-score pilot, one new pair per publication across bands."""

import argparse
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from audit5 import assemble, write
from catalog_scan import ROOT, acquire
from file_qc import check


def plan():
    inv, prior = assemble()
    used = set()
    for lo, hi in [
        (1000000, 1200000),
        (500000, 1000000),
        (100000, 500000),
        (20000, 100000),
    ]:
        rank = 0
        for r in sorted(inv.values(), key=lambda x: (int(x["declared"]), x["id"])):
            if (
                r["id"] in prior
                or r["partition"] not in ("development", "unassigned")
                or r["publication"] in used
                or not lo < int(r["declared"]) <= hi
            ):
                continue
            rank += 1
            used.add(r["publication"])
            yield dict(r, rank=rank, sample=f"above_{lo}")
            if rank == 6:
                break
        if rank != 6:
            raise ValueError("Stratum changed")


def scan(r):
    row = check(r, ROOT)
    return {
        k: row.get(k, "")
        for k in "id publication declared rank sample original_rows GRCh37_rows without_position original_checks GRCh37_checks comparison review weight_changes max_abs_delta binary64_changes sign_changes original_sha256 GRCh37_sha256".split()
    }


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--fetch", action="store_true")
    ap.add_argument("--out", type=Path, default=Path("cache/wave6.csv"))
    args = ap.parse_args()
    jobs = list(plan())
    with ProcessPoolExecutor(max_workers=4) as pool:
        tasks = []
        for start in range(0, len(jobs), 4):
            batch = jobs[start : start + 4]
            if args.fetch:
                acquire(batch, ROOT, timeout=150)
            tasks.extend(pool.submit(scan, r) for r in batch)
        write(args.out, [t.result() for t in tasks])
