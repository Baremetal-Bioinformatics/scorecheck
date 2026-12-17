"""Fixed development sample, with publication diversity and a genome-wide stress case."""

import argparse
import csv
from pathlib import Path

from catalog_scan import INVENTORY, ROOT, acquire
from file_qc import report


def sample():
    with INVENTORY.open() as f:
        pool = sorted(
            (
                r
                for r in csv.DictReader(f)
                if r["partition"] in ("development", "unassigned")
            ),
            key=lambda r: (int(r["declared"]), r["id"]),
        )
    pubs = set()
    for floor, limit in [(1000000, 1), (100000, 4), (10000, 24)]:
        count = 0
        for row in pool:
            if (
                floor < int(row["declared"]) <= floor * 5
                and row["publication"] not in pubs
            ):
                pubs.add(row["publication"])
                count += 1
                yield dict(row, rank=count, sample=f"above_{floor}")
                if count == limit:
                    break
        if count != limit:
            raise ValueError("Sample changed")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--fetch", action="store_true")
    ap.add_argument("--out", type=Path, default=Path("cache/large.csv"))
    args = ap.parse_args()
    plan = list(sample())
    if args.fetch:
        acquire(plan, ROOT)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    report(plan, ROOT, args.out)
