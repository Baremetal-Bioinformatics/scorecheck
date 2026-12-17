"""Source identifier availability in the entire previously audited panel."""

import gzip
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from wave9 import frame
from expansion import read
from audit5 import write
from catalog_scan import ROOT
from prsqc import digest


def panel():
    inv, prior = frame()
    prior.update((r["id"], r) for r in read("results/wave9.csv"))
    return [dict(r, weight=inv[i]["weight"]) for i, r in sorted(prior.items())]


def count(path):
    with gzip.open(path, "rb") as f:
        fields = (
            next(x for x in f if not x.startswith(b"#") and x.strip())
            .rstrip(b"\r\n")
            .split(b"\t")
        )
        if b"rsID" not in fields:
            return 0, 0
        j = fields.index(b"rsID")
        present = numeric = 0
        for line in f:
            if line.startswith(b"#") or not line.strip():
                continue
            key = line.split(b"\t", j + 1)[j].strip().strip(b'"')
            present += bool(key)
            numeric += key.startswith(b"rs") and key[2:].isdigit()
        return present, numeric


def scan(r):
    p = ROOT / (r["id"] + ".original.gz")
    if digest(p) != r["original_sha256"]:
        raise ValueError(p)
    present, numeric = count(p)
    n = int(r["original_rows"])
    group = next(
        label
        for cutoff, label in [
            (19, "1-19"),
            (100, "20-100"),
            (1000, "101-1000"),
            (20000, "1001-20000"),
            (150000, "20001-150000"),
            (float("inf"), ">150000"),
        ]
        if n <= cutoff
    )
    return dict(
        id=r["id"],
        publication=r["publication"],
        weight=r["weight"],
        size=group,
        terms=n,
        present=present,
        numeric=numeric,
    )


def summary(data):
    for key in ("size", "weight", "publication"):
        for group in sorted({r[key] for r in data}):
            sub = [r for r in data if r[key] == group]
            yield dict(
                stratum=key,
                group=group,
                scores=len(sub),
                publications=len({r["publication"] for r in sub}),
                no_id=sum(int(r["present"]) == 0 for r in sub),
                below20=sum(int(r["numeric"]) < 20 for r in sub),
                terms=sum(int(r["terms"]) for r in sub),
            )


if __name__ == "__main__":
    with ProcessPoolExecutor(4) as pool:
        data = list(pool.map(scan, panel()))
    write(Path("results/availability12.csv"), data)
    groups = list(summary(data))
    for path, by_pub in [("coverage", False), ("publications", True)]:
        write(
            Path(f"results/{path}12.csv"),
            [r for r in groups if (r["stratum"] == "publication") == by_pub],
        )
