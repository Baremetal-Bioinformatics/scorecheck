"""Targeted RefSNP placements plus aggregate allele frequencies for LD sensitivity."""

from pathlib import Path
import json
import subprocess
import time
from catalog_scan import ROOT
from expansion import read
from prsqc import rows, digest
from wave8 import frame


BASE = "https://api.ncbi.nlm.nih.gov/variation/v0/refsnp/"
CACHE = Path("cache/v8")
LDL = ("PGS000340", "PGS003403")
DR = "PGS000862"
TIAN = "PGS004912"


def targets():
    reports = frame()[1]
    comparison = [
        r["id"]
        for r in read("results/assembly7.csv")
        if r["group"] == "comparison" and 20 <= int(r["informative"]) <= 50
    ][:2]

    for i in [DR, *LDL, TIAN, *comparison]:
        p = ROOT / f"{i}.GRCh37.gz"
        if digest(p) != reports[i]["GRCh37_sha256"]:
            raise ValueError(i)
        for r in rows(p, {}):
            key = r.get("rsID", "")
            if key.startswith("rs") and key[2:].isdigit():
                yield i, r


def fetch():
    CACHE.mkdir(exist_ok=True, parents=True)
    for key in dict.fromkeys(r["rsID"] for _, r in targets()):
        path = CACHE / (key + ".json")
        if path.exists():
            continue
        time.sleep(1.1)
        tmp = path.with_suffix(".part")
        status = subprocess.run(
            ["curl", "-fsSL", "--max-time", "30", BASE + key[2:], "-o", str(tmp)]
        )
        if not status.returncode:
            json.loads(tmp.read_text())
            tmp.replace(path)
        print(key, status.returncode, flush=True)


if __name__ == "__main__":
    fetch()
