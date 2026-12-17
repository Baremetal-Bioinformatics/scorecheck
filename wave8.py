"""Acquire and validate large file pairs, retaining progress by score."""

import argparse
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, ProcessPoolExecutor, as_completed
from tempfile import NamedTemporaryFile
import subprocess
from loci6 import combined
from expansion import read
from catalog_scan import ROOT, url
from audit5 import coverage, write
from fast7 import run
from prsqc import digest
from file_qc import check


def frame():
    inv, reports = combined()
    reports.update((r["id"], r) for r in read("results/wave7.csv"))
    return inv, reports


def plan():
    inv, prior = frame()
    eligible = [
        r
        for i, r in inv.items()
        if i not in prior
        and r["partition"] in ("development", "unassigned")
        and 1500000 <= int(r["declared"]) <= 2500000
    ]
    seen = set()
    total = 0
    ordered = sorted(
        eligible, key=lambda r: (abs(int(r["declared"]) - 2000000), r["id"])
    )
    for depth in range(1, len(ordered) + 1):
        pubs = set()
        for r in ordered:
            if r["id"] in seen or r["publication"] in pubs:
                continue
            pubs.add(r["publication"])
            seen.add(r["id"])
            total += int(r["declared"])
            yield dict(r, rank=len(seen), sample="near_2M")
            if total >= 69000000:
                return
    raise ValueError("Not enough candidates")


def acquire(job, limit=125000000, timeout=250):
    i, k = job
    dest = ROOT / f"{i}.{k}.gz"
    if dest.exists():
        return i
    with NamedTemporaryFile(dir=ROOT, suffix=".gz") as f:
        status = subprocess.run(
            [
                "curl",
                "-fsSL",
                "--proto",
                "=https",
                "--connect-timeout",
                "15",
                "--max-time",
                str(timeout),
                "--max-filesize",
                str(limit),
                "--speed-limit",
                "5000",
                "--speed-time",
                "40",
                "--retry",
                "2",
                "--retry-all-errors",
                url(i, k),
                "-o",
                f.name,
            ]
        )
        if status.returncode:
            return None
        if subprocess.run(["gzip", "-t", f.name]).returncode:
            return None
        dest.hardlink_to(f.name)
    return i


CACHE = Path("cache/v8/pairs")


def paths(r):
    return [ROOT / (r["id"] + "." + k + ".gz") for k in ("original", "GRCh37")]


def compare(r, cache=CACHE):
    result, route = run(r)
    if result != check(r, ROOT):
        raise ValueError("Scanner disagreement " + r["id"])
    if result["comparison"] in ("incomplete", "malformed"):
        raise ValueError("Inspect " + r["id"])
    row = {k: result.get(k, "") for k in read("results/wave7.csv")[0]}
    row["route"] = route
    write(cache / (r["id"] + ".csv"), [row])
    return r["id"], result["comparison"], route


def ready(r, cache=CACHE):
    checkpoint = cache / (r["id"] + ".csv")
    if not checkpoint.exists():
        return False
    (row,) = read(checkpoint)
    return all(
        row[k] == str(r[k]) for k in ("id", "publication", "rank", "sample", "declared")
    ) and all(
        p.exists() and digest(p) == row[k + "_sha256"]
        for p, k in zip(paths(r), ("original", "GRCh37"))
    )


def publish(jobs, version, baseline, cache):
    inv, reports = baseline()
    results = []
    for r in jobs:
        if not ready(r, cache):
            raise ValueError(r["id"])
        (row,) = read(cache / (r["id"] + ".csv"))
        results.append(row)
        reports[r["id"]] = row
    write(Path(f"results/wave{version}.csv"), results)
    write(Path(f"results/coverage{version}.csv"), list(coverage(inv, reports)))


def scan(jobs, wait, version=8, baseline=frame):
    import time

    cache = Path(f"cache/v{version}/pairs")
    cache.mkdir(exist_ok=True, parents=True)
    end = time.monotonic() + wait
    pending = [r for r in jobs if not ready(r, cache)]
    with ProcessPoolExecutor(3) as pool:
        running = []
        while pending or running:
            for f in running[:]:
                if f.done():
                    print(f.result(), flush=True)
                    running.remove(f)
            for r in pending[:]:
                if all(p.exists() for p in paths(r)):
                    running.append(pool.submit(compare, r, cache))
                    pending.remove(r)
            if not running and time.monotonic() >= end:
                break
            if pending or running:
                time.sleep(3)
    if pending:
        raise SystemExit(f"Pending {[r['id'] for r in pending]}")
    publish(jobs, version, baseline, cache)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--fetch", action="store_true")
    parser.add_argument("--wait", type=int, default=0)
    args = parser.parse_args()
    CACHE.mkdir(exist_ok=True, parents=True)
    ROOT.mkdir(exist_ok=True, parents=True)
    jobs = list(plan())
    if args.fetch:
        with ThreadPoolExecutor(4) as pool:
            for f in as_completed(
                [
                    pool.submit(acquire, (r["id"], k))
                    for r in jobs
                    for k in ("original", "GRCh37")
                ]
            ):
                print(f.result(), flush=True)
    scan(jobs, args.wait)
