"""Compare distinct stable rsIDs with contrasting GRCh37 and GRCh38 mappings."""

import argparse
import gzip
import subprocess
from pathlib import Path
from hashlib import sha256
from concurrent.futures import ThreadPoolExecutor
from expansion import read
from loci6 import combined
from catalog_scan import ROOT, url
from prsqc import digest, rows
from audit5 import write

CACHE = Path("cache/v7")


def panel():
    _, reports = combined()
    pool = read("results/loci6.csv")
    cases = [r["id"] for r in pool if int(r["chromosome"]) + int(r["distant"])]
    seen = {reports[i]["publication"] for i in cases}
    for i in cases:
        yield reports[i], "priority"
    n = 0
    for r in sorted(
        pool, key=lambda x: sha256(("scorecheck-07" + x["id"]).encode()).digest()
    ):
        rec = reports[r["id"]]
        if (
            rec["publication"] not in seen
            and int(r["match"]) >= 20
            and int(rec["declared"]) <= 20000
        ):
            seen.add(rec["publication"])
            yield rec, "comparison"
            n += 1
            if n == 31:
                return
    raise ValueError("Insufficient comparisons")


def alternate(i):
    old = Path("cache/v6") / (i + ".gz")
    if i in ("PGS003403", "PGS000340") and old.exists():
        return old
    return CACHE / (i + ".gz")


def fetch(item):
    r, _ = item
    i = r["id"]
    p = alternate(i)
    if p.exists():
        return
    tmp = p.with_suffix(".part")
    link = url(i, "GRCh37").replace("GRCh37", "GRCh38")
    if subprocess.run(
        [
            "curl",
            "--proto",
            "=https",
            "-fsSL",
            "--retry",
            "2",
            "--retry-all-errors",
            "--max-time",
            "180",
            "--max-filesize",
            "50000000",
            "-o",
            str(tmp),
            link,
        ]
    ).returncode:
        return
    if not tmp.exists():
        return
    with gzip.open(tmp) as f:
        while f.read(1048576):
            pass
    tmp.replace(p)


def call(a, b, c):
    n = a + b + c
    if n < 20:
        return "sparse"
    if 10 * a >= 9 * n:
        return "GRCh37"
    if 10 * b >= 9 * n:
        return "GRCh38"
    return "unresolved"


def vote(r, s):
    if any(
        x.get("hm_source") != "ENSEMBL" or x.get("hm_rsID") != r["rsID"] for x in (r, s)
    ):
        return None
    if (
        not r.get("chr_name")
        or not r.get("chr_position", "").isdigit()
        or int(r["chr_position"]) < 1
    ):
        return None
    if r.get("hm_chr") != s.get("hm_chr") or r.get("hm_chr") not in AUTOSOMES:
        return None
    if not all(x.get("hm_pos", "").isdigit() and int(x["hm_pos"]) > 0 for x in (r, s)):
        return None
    a, b = int(r["hm_pos"]), int(s["hm_pos"])
    if a == b:
        return None
    if r["chr_name"] != r["hm_chr"]:
        return 2
    p = int(r["chr_position"])
    return 0 if p == a else 1 if p == b else 2


AUTOSOMES = {str(x) for x in range(1, 23)}


def infer(left, right):
    seen = {}
    n = 0
    for r, s in zip(left, right, strict=True):
        n += 1
        if any(None in row or None in row.values() for row in (r, s)):
            raise ValueError("Malformed row")
        if {k: v for k, v in r.items() if not k.startswith("hm_")} != {
            k: v for k, v in s.items() if not k.startswith("hm_")
        }:
            raise ValueError("Source mismatch")
        key = r.get("rsID", "")
        if not key.startswith("rs") or not key[2:].isdigit():
            continue
        if key in seen:
            seen[key] = None
        else:
            seen[key] = vote(r, s)
    counts = [list(seen.values()).count(v) for v in range(3)]
    return n, counts


def analyze(item):
    rec, group = item
    i = rec["id"]
    p = ROOT / f"{i}.GRCh37.gz"
    q = alternate(i)
    if digest(p) != rec["GRCh37_sha256"]:
        raise ValueError(i)
    result = dict(
        id=i,
        publication=rec["publication"],
        group=group,
        declared=rec["declared"],
        informative="",
        matches37="",
        matches38="",
        neither="",
        call="missing",
        sha256_38="",
    )
    if not q.exists():
        return result
    result["sha256_38"] = digest(q)
    a, b = {}, {}
    try:
        n, counts = infer(rows(p, a), rows(q, b))
        for m, build in [(a, "GRCh37"), (b, "GRCh38")]:
            if (
                m["pgs_id"] != i
                or m["pgp_id"] != rec["publication"]
                or m["HmPOS_build"] != build
                or m["genome_build"] != a["genome_build"]
                or m["genome_build"] not in ("GRCh37", "hg19")
                or n != int(rec["GRCh37_rows"])
            ):
                raise ValueError(i)
    except (KeyError, ValueError):
        result["call"] = "incompatible"
        return result
    result.update(
        informative=sum(counts),
        matches37=counts[0],
        matches38=counts[1],
        neither=counts[2],
        call=call(*counts),
    )
    return result


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--fetch", action="store_true")
    args = ap.parse_args()
    if args.fetch:
        CACHE.mkdir(exist_ok=True, parents=True)
        with ThreadPoolExecutor(2) as pool:
            list(pool.map(fetch, panel()))
    write(Path("results/assembly7.csv"), [analyze(item) for item in panel()])
