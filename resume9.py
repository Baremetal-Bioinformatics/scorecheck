"""Retry interrupted public inputs using HTTP range requests and gzip integrity."""

import argparse
import subprocess
import time
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from wave9 import plan
from wave8 import ROOT, url


def resume(job):
    key, kind = job
    dest = ROOT / f"{key}.{kind}.gz"
    partial = Path("cache/v9/downloads") / (dest.name + ".part")
    partial.parent.mkdir(exist_ok=True, parents=True)
    for attempt in range(8):
        if dest.exists():
            return True
        status = subprocess.run(
            [
                "curl",
                "-fsSL",
                "--proto",
                "=https",
                "--connect-timeout",
                "15",
                "--max-time",
                "600",
                "--max-filesize",
                "250000000",
                "--speed-limit",
                "5000",
                "--speed-time",
                "60",
                "--continue-at",
                "-",
                "--output",
                str(partial),
                url(key, kind),
            ]
        )
        if not status.returncode:
            if subprocess.run(["gzip", "-t", str(partial)]).returncode:
                partial.rename(partial.with_suffix(f".invalid{attempt}"))
                continue
            try:
                dest.hardlink_to(partial)
            except FileExistsError:
                pass
            partial.unlink()
            return True
        if status.returncode in (33, 36) and partial.exists():
            partial.rename(partial.with_suffix(f".restart{attempt}"))
        time.sleep(min(2**attempt, 20))
    return False


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("scores", nargs="*")
    args = parser.parse_args()
    jobs = [
        (r["id"], kind)
        for r in plan()
        if not args.scores or r["id"] in args.scores
        for kind in ("original", "GRCh37")
    ]
    ROOT.mkdir(exist_ok=True, parents=True)
    with ThreadPoolExecutor(3) as pool:
        for job, ok in zip(jobs, pool.map(resume, jobs)):
            print(job, ok, flush=True)
            if not ok:
                raise SystemExit("Could not complete " + job[0])
