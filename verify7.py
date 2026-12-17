"""Cross-check pairs and publish cumulative coverage only after reference agreement."""

from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from time import monotonic
from audit5 import write, coverage
from catalog_scan import ROOT
from expansion import read
from fast7 import run
from file_qc import check
from loci6 import combined
from wave7 import plan
from prsqc import digest
import argparse


def timed(jobs, method):
    start = monotonic()
    with ProcessPoolExecutor(4) as pool:
        data = list(pool.map(method, jobs, [ROOT] * len(jobs)))
    print(method.__name__, round(monotonic() - start, 2), flush=True)
    return data


def verify(jobs):
    expected = timed(jobs, check)
    actual = timed(jobs, run)
    keys = list(read("results/wave6.csv")[0])
    result = []
    for r, (x, mode) in zip(expected, actual, strict=True):
        if x != r:
            raise ValueError(x["id"])
        print(x["id"], mode, x["comparison"])
        result.append({k: x.get(k, "") for k in keys})
    return result


def checkpoint(jobs, cache):
    cache.mkdir(parents=True, exist_ok=True)
    saved = {}
    todo = []
    for r in jobs:
        i = r["id"]
        path = cache / (i + ".csv")
        if path.exists():
            (row,) = read(path)
            if all(
                row[k] == str(r[k])
                for k in ("id", "publication", "rank", "sample", "declared")
            ) and all(
                digest(ROOT / f"{i}.{k}.gz") == row[k + "_sha256"]
                for k in ("original", "GRCh37")
            ):
                saved[i] = row
                continue
        if all((ROOT / f"{i}.{k}.gz").exists() for k in ("original", "GRCh37")):
            todo.append(r)
    if todo:
        for row in verify(todo):
            i = row["id"]
            write(cache / (i + ".csv"), [row])
            saved[i] = row
    if len(saved) < len(jobs):
        raise SystemExit(
            f"{len(saved)} pairs verified, retry remaining inputs before publishing"
        )
    return [saved[r["id"]] for r in jobs]


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--resume", action="store_true")
    args = parser.parse_args()
    jobs = list(plan())
    data = checkpoint(jobs, Path("cache/v7/verified")) if args.resume else verify(jobs)
    write(Path("results/wave7.csv"), data)
    inv, reports = combined()
    reports.update({r["id"]: r for r in data})
    write(Path("results/coverage7.csv"), list(coverage(inv, reports)))
