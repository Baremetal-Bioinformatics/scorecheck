"""Accelerate identical ordered source fields. Delegate everything else to file_qc."""

import csv
import gzip
import hashlib
import tempfile
import time
import zlib
from decimal import Decimal, InvalidOperation
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from catalog_scan import ROOT
from file_qc import check
from prsqc import digest
from spill import Bag
from audit5 import write
from expansion import read
from wave7 import plan


def header(stream, record, hm):
    meta = {}
    for line in stream:
        if line.startswith("#"):
            k, sep, v = line.strip().lstrip("#").partition("=")
            if sep and k in meta and v != meta[k]:
                raise ValueError("conflict")
            if sep:
                meta[k] = v
        elif line.strip():
            break
    else:
        raise ValueError("empty")
    expected = dict(
        pgs_id=record["id"],
        pgp_id=record["publication"],
        variants_number=str(record["declared"]),
    )
    if hm:
        expected["HmPOS_build"] = "GRCh37"
    if any(meta.get(k) != v for k, v in expected.items()):
        raise ValueError("metadata")
    cols = line.rstrip("\n").split("\t")
    if (
        '"' in line
        or len(set(cols)) != len(cols)
        or max(map(len, cols)) > csv.field_size_limit()
    ):
        raise ValueError("schema")
    return cols


def ordered(record, root):
    a, b = [root / (record["id"] + "." + k + ".gz") for k in ("original", "GRCh37")]
    with (
        gzip.open(a, "rt", encoding="utf-8-sig") as left,
        gzip.open(b, "rt", encoding="utf-8-sig") as right,
        tempfile.TemporaryDirectory() as tmp,
    ):
        cols = header(left, record, False)
        full = header(right, record, True)
        if (
            full[: len(cols)] != cols
            or any(k.startswith("hm_") for k in cols)
            or any(not k.startswith("hm_") for k in full[len(cols) :])
        ):
            return
        allele, weight = cols.index("effect_allele"), cols.index("effect_weight")
        chrom, pos = full.index("hm_chr"), full.index("hm_pos")
        seen = Bag(tmp, "rows", chunk=100000)
        mapped = n = 0
        for x, y in zip(left, right, strict=True):
            x = x.removesuffix("\n")
            if '"' in x or '"' in y or x.startswith("#") or not y.startswith(x + "\t"):
                return
            values = y.removesuffix("\n").split("\t")
            if (
                len(values) != len(full)
                or x.count("\t") + 1 != len(cols)
                or max(map(len, values)) > csv.field_size_limit()
            ):
                return
            if not values[allele].strip() or not Decimal(values[weight]).is_finite():
                return
            seen.add(hashlib.sha256(x.encode()).digest())
            n += 1
            if values[chrom] and values[pos].isdigit() and int(values[pos]) > 0:
                mapped += 1
        if not n or n != int(record["declared"]):
            return
        _, duplicates = seen.finish()
    issues = f"repeated_raw_row={duplicates}" if duplicates else "clear"
    return dict(
        id=record["id"],
        publication=record["publication"],
        declared=record["declared"],
        rank=record["rank"],
        sample=record["sample"],
        original_rows=n,
        GRCh37_rows=n,
        without_position=n - mapped,
        original_checks=issues,
        GRCh37_checks=issues,
        comparison="same_raw_fields",
        review="yes" if duplicates else "no",
        original_sha256=digest(a),
        GRCh37_sha256=digest(b),
    )


def run(record, root=ROOT):
    try:
        row = ordered(record, root)
    except (OSError, ValueError, EOFError, zlib.error, InvalidOperation):
        row = None
    return (row, "ordered") if row else (check(record, root), "fallback")


def replay(r):
    row, mode = run(r)
    if {k: str(row.get(k, "")) for k in r} != r:
        raise ValueError(r["id"])
    return mode


def benchmark(reps=1):
    jobs = read("results/wave6.csv") * reps
    t = time.monotonic()
    with ProcessPoolExecutor(4) as pool:
        modes = list(pool.map(replay, jobs))
    print(
        len(jobs),
        sum(int(r["declared"]) for r in jobs),
        modes.count("ordered"),
        time.monotonic() - t,
    )


if __name__ == "__main__":
    import sys

    if sys.argv[1] == "benchmark":
        benchmark(int(sys.argv[2]))
    else:
        jobs = list(plan())
        with ProcessPoolExecutor(4) as pool:
            out = list(pool.map(run, jobs))
        keys = list(read("results/wave6.csv")[0])
        write(Path(sys.argv[1]), [{k: r.get(k, "") for k in keys} for r, m in out])
        print([m for r, m in out])
