"""Verify the count and missing weight across three versions of PGS019768."""

import csv
import gzip
from pathlib import Path

from audit5 import write
from catalog_scan import url
from intent import pinned

HASHES = {
    "original": "7c2b099b8eb6d82decc7354a68cba2b956bea717c66833cc89a0b42793804c08",
    "GRCh37": "3acc621b9acc9e2b7a90f941abf9f9c4aaac2b90e097929c292c286b29856b27",
    "GRCh38": "7eb6db32e1a7edfc977a9fe532fa260693b7a11e118b8dfd372f46572f4700d4",
}


def compare():
    root = Path("cache/v5")
    root.mkdir(exist_ok=True, parents=True)
    for kind, sha in HASHES.items():
        link = url("PGS019768", kind).replace("GRCh37", kind)
        path = pinned(root / link.split("/")[-1], link, sha)
        with gzip.open(path, "rt") as stream:
            lines = list(stream)
        meta = dict(
            line[1:].strip().split("=", 1)
            for line in lines
            if line.startswith("#") and "=" in line
        )
        records = list(
            csv.DictReader(
                (line for line in lines if not line.startswith("#")), delimiter="\t"
            )
        )
        yield dict(
            id=meta["pgs_id"],
            kind=kind,
            format=meta["format_version"],
            declared=meta["variants_number"],
            observed=len(records),
            missing_weight_rows="|".join(
                str(j) for j, r in enumerate(records, 1) if not r["effect_weight"]
            ),
            sha256=sha,
            url=link,
        )


if __name__ == "__main__":
    write(Path("results/triad.csv"), list(compare()))
