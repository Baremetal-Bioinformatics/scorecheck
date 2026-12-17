"""Compare unordered, forward-strand allele pairs by spelling local haplotypes."""

from pathlib import Path
from decimal import Decimal
import csv
import gzip
import re
from audit5 import write
from context9 import request, regions
from tian7 import CACHE, SHA, LINK
from intent import pinned
from catalog_scan import ROOT
from prsqc import digest
from wave9 import frame


def reconstruct():
    from docx import Document

    doc = Document(pinned(CACHE / "tian.docx", LINK, SHA))
    (table,) = [
        t for t in doc.tables if t.cell(0, 0).text.strip().startswith("Table S10.")
    ]
    rows = [[cell.text.strip() for cell in row.cells] for row in table.rows]
    if rows[1] != [
        "SNP",
        "Chromosome",
        "Position (GRCh37)",
        "Risk allele",
        "Reference allele",
        "P",
        "BETA",
    ]:
        raise ValueError("Unexpected columns")
    path = ROOT / "PGS004912.original.gz"
    if digest(path) != frame()[1]["PGS004912"]["original_sha256"]:
        raise ValueError("Changed score")
    with gzip.open(path, "rt") as f:
        submitted = list(
            csv.DictReader(
                (line for line in f if not line.startswith("#")), delimiter="\t"
            )
        )
    out = {}
    for j, (s, t) in enumerate(zip(rows[2:], submitted, strict=True), 3):
        if s[1:5] != [
            t[k] for k in ("chr_name", "chr_position", "effect_allele", "other_allele")
        ] or Decimal(s[6]) != Decimal(t["effect_weight"]):
            raise ValueError(j)
        if s[0] in out:
            raise ValueError("Duplicate source ID")
        out[s[0]] = (j, s[1] + ":" + s[2], "/".join(s[3:5]), t["rsID"])
    if len(out) != 183:
        raise ValueError("Unexpected extent")
    return out


def spell(dna, offset, ref, alt):
    if not 0 <= offset <= len(dna) - len(ref) or dna[offset : offset + len(ref)] != ref:
        return None
    return dna[:offset] + alt + dna[offset + len(ref) :]


def alternatives(dna, offset, pair):
    a, b = pair
    return {
        s
        for s in [spell(dna, offset, a, b), spell(dna, offset, b, a)]
        if s is not None and s != dna
    }


def matches(dna, offset, pair, records):
    wanted = alternatives(dna, offset, pair)
    ids = set()
    for key, start, end, ref, alts in records:
        if end - start != len(ref):
            continue
        # UCSC terminates the comma-separated list even for an empty allele.
        for alt in alts.removesuffix(",").split(","):
            if re.fullmatch("[ACGT]*", alt) and spell(dna, start, ref, alt) in wanted:
                ids.add(key)
    return ids


def analysis():
    src = reconstruct()
    for r, build, c, x in regions():
        key = r["rsID"]
        row, pos, bases, i = src[key]
        if (pos, bases, i) != (r["source"], r["reported_pair"], key):
            raise ValueError(key)
        pair = bases.split("/")
        seq, seq_sha = request(build, c, x, "sequence")
        track, track_sha = request(build, c, x, "track")
        if len(seq) != 201 or not re.fullmatch("[ACGT]{201}", seq):
            raise ValueError(key)
        records = [
            (k, a - x + 101, b - x + 101, ref, alts) for k, a, b, ref, alts in track
        ]
        possible = alternatives(seq, 100, pair)
        ids = matches(seq, 100, pair, records)
        yield dict(
            row=row,
            rsID=key,
            build=build,
            chrom=c,
            position=x,
            declared=int(build == "hg19" and x == int(pos.split(":")[1])),
            pair=bases,
            reference=seq[100 : 100 + max(map(len, pair))],
            possible=len(possible),
            submitted_present=int(any(v[0] == key for v in records)),
            submitted_match=int(key in ids),
            candidates="|".join(sorted(ids - {key})),
            seq_sha256=seq_sha,
            track_sha256=track_sha,
        )


if __name__ == "__main__":
    write(Path("results/identity9.csv"), list(analysis()))
