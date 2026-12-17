"""Download the pinned public development inputs only. New releases need a separate cache."""

import csv
import subprocess
import tomllib
from pathlib import Path
from observatory import BASE
from prsqc import digest


def fetch(url, path, expected):
    if path.exists():
        if digest(path) != expected:
            raise ValueError(f"Unexpected cached input {path}")
        return
    tmp = path.with_suffix(path.suffix + ".part")
    subprocess.run(
        [
            "curl",
            "-fsSL",
            "--retry",
            "4",
            "--retry-all-errors",
            "--proto",
            "=https",
            url,
            "-o",
            str(tmp),
        ],
        check=True,
    )
    if digest(tmp) != expected:
        raise ValueError(
            f"Input changed at {url}. Preserve this release and review separately."
        )
    tmp.replace(path)


def main():
    cache = Path("cache")
    cache.mkdir(exist_ok=True)
    card = tomllib.loads(Path("registry.toml").read_text())["height"]
    for line in Path("results/inputs.sha256").read_text().splitlines():
        sha, name = line.split()
        url = {
            "scores.csv": "metadata/pgs_all_metadata_scores.csv",
            "ids.txt": "pgs_scores_list.txt",
        }[name]
        fetch(BASE + url, cache / name, sha)
    with open("results/inventory.csv") as f:
        for r in csv.DictReader(f):
            i = r["id"]
            if i in card["scores"]:
                fetch(
                    BASE
                    + f"scores/{i}/ScoringFiles/Harmonized/{i}_hmPOS_GRCh37.txt.gz",
                    cache / (i + ".37.gz"),
                    r["file_sha256"],
                )
    with open("results/height.csv") as f:
        sha = next(csv.DictReader(f))["raw_reference_sha256"]
    fetch(card["url"], cache / "height.gz", sha)


if __name__ == "__main__":
    main()
