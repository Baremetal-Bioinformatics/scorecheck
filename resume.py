"""Resume the frozen four-trait screen, checkpointing the dashboard as files arrive."""

import os
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from build import bundle, lipid

here = Path(__file__).resolve().parent
base = Path(sys.argv[1]).resolve()
cache = Path(sys.argv[2]).resolve()
cache.mkdir(exist_ok=True, parents=True)
os.chdir(cache)
for pattern in ("*.py", "*.json", "*.tsv", "filter.cpp", "hits/*.tsv"):
    for source in base.glob(pattern):
        dest = cache / source.relative_to(base)
        dest.parent.mkdir(exist_ok=True, parents=True)
        if not dest.exists():
            shutil.copyfile(source, dest)
sys.path.insert(0, str(cache))
from download import exclude, fetch, records  # noqa: E402
from extract import run  # noqa: E402

if not Path("filter").exists():
    subprocess.run(
        ["c++", "-O3", "-std=c++17", "filter.cpp", "-lz", "-o", "filter"], check=True
    )


def process(item):
    t, v = item
    fetch(item)
    run(item)


def checkpoint():
    for cmd in ["analyze.py", "report.py", "test_audit.py"]:
        subprocess.run([sys.executable, cmd], check=True)
    for p in ["results.csv", "Progress.md", "evidence.csv"]:
        if base != cache:
            tmp = base / (p + ".part")
            shutil.copyfile(p, tmp)
            tmp.replace(base / p)
    for p in Path("hits").glob("*.tsv"):
        if not (base / p).exists():
            shutil.copyfile(p, base / p)
    tmp = here / "snapshot.tmp"
    bundle(lipid(cache), tmp)
    tmp.replace(here / "Scorecheck.html")


def pending():
    return sorted(
        [
            x
            for x in records()
            if not exclude(x[1]) and not Path("hits", x[1]["id"] + ".tsv").exists()
        ],
        key=lambda x: x[1]["variants_number"],
    )


if __name__ == "__main__":
    tasks = pending()
    with ThreadPoolExecutor(6) as pool:
        for n, _ in enumerate(pool.map(process, tasks), 1):
            if n % 10 == 0:
                checkpoint()
    checkpoint()
    if pending():
        raise SystemExit(
            f"{len(pending())} files remain. Inspect source availability and integrity."
        )
