"""Seventh paired wave. Freeze the plan before acquiring any inputs."""

from concurrent.futures import ThreadPoolExecutor, as_completed
import argparse
import wave8
from expansion import read


def frame():
    inv, seen = wave8.frame()
    seen.update((r["id"], r) for r in read("results/wave8.csv"))
    return inv, seen


def plan():
    inv, seen = frame()
    pool = [
        r
        for i, r in inv.items()
        if i not in seen
        and r["partition"] in ("development", "unassigned")
        and 2500000 < int(r["declared"]) <= 5000000
    ]
    pool.sort(key=lambda r: (abs(int(r["declared"]) - 3500000), r["id"]))
    selected = []
    total = 0
    while pool:
        pubs = set()
        for r in pool.copy():
            if r["publication"] in pubs:
                continue
            pubs.add(r["publication"])
            selected.append(dict(r, rank=len(selected) + 1, sample="near_3.5M"))
            pool.remove(r)
            total += int(r["declared"])
            if total >= 150000000:
                return selected
    raise ValueError("insufficient candidates")


def fetch(jobs):
    with ThreadPoolExecutor(6) as pool:
        for attempt in range(3):
            tasks = {
                pool.submit(wave8.acquire, (r["id"], k), 250000000, 600): (r["id"], k)
                for r in jobs
                for k, p in zip(("original", "GRCh37"), wave8.paths(r))
                if not p.exists()
            }
            if not tasks:
                return
            for f in as_completed(tasks):
                print(tasks[f], f.result(), flush=True)
    if any(not p.exists() for r in jobs for p in wave8.paths(r)):
        raise SystemExit("Retry missing files")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--fetch", action="store_true")
    ap.add_argument("--wait", type=int, default=0)
    args = ap.parse_args()
    jobs = plan()
    wave8.ROOT.mkdir(exist_ok=True, parents=True)
    if args.fetch:
        fetch(jobs)
    else:
        wave8.scan(jobs, args.wait, version=9, baseline=frame)
