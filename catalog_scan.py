"""Bounded public original/harmonized score acquisition and local structural checks."""

import argparse
import csv
import gzip
import re
import subprocess
from pathlib import Path

from file_qc import KINDS, report
from file_qc import KNOWN_CASES as KNOWN
from observatory import BASE
from prsqc import digest

INVENTORY = Path("results/inventory.csv")
ROOT = Path("cache/catalog") / digest(INVENTORY)[:16]


def cohort(records, ceiling=10000, depth=1):
    counts = {}
    for r in sorted(records, key=lambda r: (int(r["declared"]), r["id"])):
        if (
            r["partition"] not in ("development", "unassigned")
            or int(r["declared"]) > ceiling
        ):
            continue
        i = r["id"]
        if not re.fullmatch("PGS[0-9]{6}", i):
            raise ValueError(i)
        pub = r["publication"]
        rank = counts.get(pub, 0) + 1
        counts[pub] = rank
        if rank <= depth or i in KNOWN:
            yield dict(r, rank=rank)


def url(i, kind):
    suffix = (
        i + ".txt.gz" if kind == "original" else f"Harmonized/{i}_hmPOS_GRCh37.txt.gz"
    )
    return BASE + f"scores/{i}/ScoringFiles/" + suffix


def acquire(plan, root, *, timeout=90, batch=80):
    root.mkdir(parents=True, exist_ok=True)
    jobs = [(r["id"], k) for r in plan for k in KINDS]
    import zlib

    for start in range(0, len(jobs), batch):
        pending = {}
        for i, k in jobs[start : start + batch]:
            p = root / f"{i}.{k}.gz"
            if not p.exists():
                pending[p] = url(i, k)
        if not pending:
            continue
        args = [
            "curl",
            "--parallel",
            "--parallel-max",
            "4",
            "--proto",
            "=https",
            "-fsL",
            "--retry",
            "2",
            "--retry-all-errors",
            "--retry-delay",
            "1",
            "--max-time",
            str(timeout),
            "--max-filesize",
            "50000000",
            "--remove-on-error",
        ]
        for p, u in pending.items():
            Path(str(p) + ".part").unlink(missing_ok=True)
            args += ["-o", str(p) + ".part", u]
        subprocess.run(args, check=False)
        for p in pending:
            tmp = Path(str(p) + ".part")
            if tmp.exists():
                try:
                    with gzip.open(tmp) as f:
                        while f.read(1048576):
                            pass
                except (EOFError, OSError, zlib.error):
                    continue
                tmp.replace(p)
        print(
            start + len(jobs[start : start + batch]),
            "of",
            len(jobs),
            "checked",
            sum(not p.exists() for p in pending),
            "pending in batch",
            flush=True,
        )


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--fetch", action="store_true")
    ap.add_argument("--depth", type=int, default=10)
    ap.add_argument("--ceiling", type=int, default=10000)
    ap.add_argument("--out", type=Path, default=Path("cache/files.csv"))
    ap.add_argument(
        "--verify", type=Path, help="Require byte-identical output to a saved manifest"
    )
    args = ap.parse_args()
    if args.verify and args.verify.resolve() == args.out.resolve():
        ap.error("Choose a separate output path")
    with INVENTORY.open() as f:
        plan = list(cohort(csv.DictReader(f), args.ceiling, args.depth))
    if not plan:
        ap.error("No eligible scores")
    args.out.parent.mkdir(parents=True, exist_ok=True)
    if args.fetch:
        acquire(plan, ROOT)

    report(plan, ROOT, args.out)
    if args.verify:
        if digest(args.out) != digest(args.verify):
            raise SystemExit("File provenance or results differ from snapshot")
        print("All results and both file hashes match the snapshot")


if __name__ == "__main__":
    main()
