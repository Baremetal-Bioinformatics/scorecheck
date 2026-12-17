"""Retry missing large files individually with bounded concurrency and gzip checks."""

from concurrent.futures import ThreadPoolExecutor
import gzip
import subprocess
import tempfile
from pathlib import Path
from wave7 import plan
from catalog_scan import ROOT, url


def retrieve(job):
    i, k = job
    dest = ROOT / f"{i}.{k}.gz"
    if dest.exists() or Path(str(dest) + ".part").exists():
        return
    with tempfile.NamedTemporaryFile(dir=ROOT) as f:
        result = subprocess.run(
            [
                "curl",
                "-fsSL",
                "--proto",
                "=https",
                "--max-time",
                "155",
                "--connect-timeout",
                "12",
                "--speed-limit",
                "10000",
                "--speed-time",
                "20",
                "--retry",
                "1",
                "--retry-all-errors",
                "--max-filesize",
                "50000000",
                url(i, k),
                "-o",
                f.name,
            ]
        )
        if result.returncode:
            return
        with gzip.open(f.name) as stream:
            while stream.read(1048576):
                pass
        if not dest.exists():
            dest.hardlink_to(f.name)
        print(dest.name, flush=True)


if __name__ == "__main__":
    ROOT.mkdir(parents=True, exist_ok=True)
    with ThreadPoolExecutor(2) as pool:
        list(
            pool.map(
                retrieve,
                [
                    (r["id"], k)
                    for r in reversed(list(plan()))
                    for k in ("original", "GRCh37")
                ],
            )
        )
