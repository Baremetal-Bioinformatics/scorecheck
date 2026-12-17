"""Complete paired checks through 20k declared rows outside the held-out publication groups."""

import argparse
import csv
from pathlib import Path

from catalog_scan import INVENTORY, ROOT, acquire, cohort
from file_qc import report
from prsqc import digest


def read(path):
    with Path(path).open() as f:
        return list(csv.DictReader(f))


def plan():
    prior = read("results/files.csv") + read("results/large.csv")
    done = {r["id"] for r in prior}
    if len(done) != len(prior):
        raise ValueError("Repeated prior score")
    inventory = read(INVENTORY)
    for r in cohort(inventory, 20000, len(inventory)):
        if r["id"] not in done:
            yield dict(r, sample="through_20000")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--fetch", action="store_true")
    ap.add_argument("--out", type=Path, default=Path("cache/expansion.csv"))
    ap.add_argument("--verify", action="store_true")
    a = ap.parse_args()
    target = Path("results/expansion.csv")
    if a.verify and a.out.resolve() == target.resolve():
        ap.error("Verify against a separate output")
    jobs = list(plan())
    if a.fetch:
        acquire(jobs, ROOT, timeout=18, batch=400)
    a.out.parent.mkdir(exist_ok=True, parents=True)
    report(jobs, ROOT, a.out)
    if a.verify and digest(target) != digest(a.out):
        raise SystemExit("Manifest changed")
