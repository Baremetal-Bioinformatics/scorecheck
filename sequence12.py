"""Experimental reference compatibility. Expects forward-strand biallelic SNPs."""

from pathlib import Path
from hashlib import sha256
import gzip
from prsqc import digest, rows
from audit5 import write
from expansion import read
from prospective11 import anchor
from chains8 import load
from fetch11 import ROOT

DNA = "ACGT"
CHROMS = {"20", "21", "22"}


def references():
    seq = {}
    for line in Path("results/refs12.sha256").read_text().splitlines():
        fingerprint, name = line.split()
        build, c, _ = name.split(".")
        path = Path("cache/v12") / name
        if digest(path) != fingerprint:
            raise ValueError(name)
        with gzip.open(path, "rb") as f:
            if f.readline().strip() != f">chr{c}".encode():
                raise ValueError(name)
            seq[build, c] = " " + f.read().replace(b"\n", b"").decode().upper()
    return seq


def base(seq, b, c, p):
    dna = seq[b, c]
    return dna[p] if 0 < p < len(dna) else "N"


def decide(a, b, both, neither):
    total = a + b + both + neither
    if a + b < 20:
        return "sparse"
    for votes, label in [(a, "GRCh37"), (b, "GRCh38")]:
        if 10 * votes >= 9 * (a + b) and 20 * (votes + both) >= 19 * total:
            return label
    return "unresolved"


def screen(records, seq):
    unique = {}
    for c, p, pair in records:
        if c in CHROMS and p > 0:
            unique[c, p] = None if (c, p) in unique else pair
    counts = [0] * 4
    for (c, p), pair in unique.items():
        if not pair or len(set(pair)) != 2 or not set(pair) <= set(DNA):
            continue
        x, y = base(seq, "hg19", c, p), base(seq, "hg38", c, p)
        if x in DNA and y in DNA:
            counts[(x in pair) + 2 * (y in pair)] += 1
    n, a, b, t = counts
    return dict(only37=a, only38=b, both=t, neither=n, call=decide(a, b, t, n))


def analyze(r, seq, forward, reverse):
    i = r["id"]
    path = ROOT / f"{i}.37.gz"
    if digest(path) != r["sha256_37"]:
        raise ValueError(i)
    meta = {}
    sets = {k: [] for k in ("source", "pure37", "pure38", "mixed", "shift", "sparse")}
    for row in rows(path, meta):
        c, p = row.get("chr_name"), row.get("chr_position", "")
        if c in CHROMS and p.isdigit():
            sets["source"].append(
                (c, int(p), (row.get("effect_allele"), row.get("other_allele")))
            )
        if row.get("hm_chr") not in CHROMS:
            continue
        a = anchor(row, forward)
        if not a:
            continue
        c, x, y = a
        x, y = int(x), int(y)
        if reverse.project("chr" + c, y) != {("chr" + c, x)}:
            continue
        ref = base(seq, "hg19", c, x)
        if ref not in DNA or base(seq, "hg38", c, y) != ref:
            continue
        h = sha256(f"sequence12:{c}:{x}".encode()).digest()
        pair = ref + DNA.replace(ref, "")[h[0] % 3]
        for k, p in [
            ("pure37", x),
            ("pure38", y),
            ("mixed", x if h[1] % 2 else y),
            ("shift", x + 1),
        ]:
            sets[k].append((c, p, pair))
    sets["sparse"] = sets["pure37"][:19]
    for k, v in sets.items():
        yield dict(
            id=i,
            source_build=meta.get("genome_build", "NR"),
            condition=k,
            rows=len(v),
            **screen(v, seq),
        )


if __name__ == "__main__":
    seq = references()
    forward, reverse = load(37), load(38)
    write(
        Path("results/sequence12.csv"),
        [
            out
            for r in read("results/challenge11.csv")
            if r["positions"] == "37" and r["declared"] == "37"
            for out in analyze(r, seq, forward, reverse)
        ],
    )
