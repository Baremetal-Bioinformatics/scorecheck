from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess
from frame11 import plan, LOCK, read
from catalog_scan import url

ROOT = Path("cache/v11")


def jobs():
    selected = list(plan())
    if read(LOCK) != [{k: str(v) for k, v in r.items()} for r in selected]:
        raise ValueError("Selection changed")
    return selected


def fetch(item):
    i, b = item
    path = ROOT / f"{i}.{b}.gz"
    if path.exists():
        return
    tmp = path.with_suffix(".part.gz")
    link = url(i, "GRCh37").replace("GRCh37", f"GRCh{b}")
    if subprocess.call(
        [
            "curl",
            "--proto",
            "=https",
            "-fsSL",
            "--retry-all-errors",
            "--retry",
            "3",
            "--max-time",
            "180",
            "--max-filesize",
            "50000000",
            "-o",
            str(tmp),
            link,
        ]
    ) or subprocess.call(["gzip", "-t", str(tmp)]):
        print("failed", i, b)
        return
    tmp.replace(path)


if __name__ == "__main__":
    ROOT.mkdir(exist_ok=True, parents=True)
    with ThreadPoolExecutor(2) as pool:
        list(pool.map(fetch, [(r["id"], b) for r in jobs() for b in (37, 38)]))
