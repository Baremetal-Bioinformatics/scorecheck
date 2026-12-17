"""Retrieve public sequence and dbSNP 155 intervals for the selected source rows."""

from pathlib import Path
import json
import subprocess
import time
import hashlib
from expansion import read

CACHE = Path("cache/v9/reference")
TRACK = "dbSnp155"


def targets():
    return [
        r
        for r in read("results/ref8.csv")
        if r["id"] == "PGS004912"
        and r["allele_check"] in {"non_snv_vs_snv", "incompatible"}
    ]


def regions():
    for r in targets():
        for build, loc in dict.fromkeys(
            [("hg19", r["source"]), ("hg19", r["ncbi37"]), ("hg38", r["ncbi38"])]
        ):
            c, x = loc.split(":")
            yield r, build, "chr" + c, int(x)


def request(build, c, x, kind):
    query = f"genome={build};chrom={c};start={x - 101};end={x + 100}"
    if kind == "track":
        query += ";track=" + TRACK
    url = "https://api.genome.ucsc.edu/getData/" + kind + "?" + query
    path = CACHE / f"{build}.{c}.{x}.{kind}.json"
    if not path.exists():
        time.sleep(0.5)
        raw = subprocess.check_output(
            ["curl", "-fsS", "--max-time", "30", "--retry", "3", url]
        )
        json.loads(raw)
        path.write_bytes(raw)
    obj = json.loads(path.read_bytes())
    if (obj["genome"], obj["chrom"], obj["start"], obj["end"]) != (
        build,
        c,
        x - 101,
        x + 100,
    ):
        raise ValueError(url)
    data = (
        obj["dna"].upper()
        if kind == "sequence"
        else sorted(
            (v["name"], v["chromStart"], v["chromEnd"], v["ref"], v["alts"])
            for v in obj[TRACK]
        )
    )
    return data, hashlib.sha256(
        json.dumps(data, separators=(",", ":")).encode()
    ).hexdigest()


if __name__ == "__main__":
    CACHE.mkdir(exist_ok=True, parents=True)
    for r, b, c, x in regions():
        for k in ("sequence", "track"):
            print(r["rsID"], b, x, k, len(request(b, c, x, k)[0]), flush=True)
