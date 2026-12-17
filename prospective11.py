"""Run PROTOCOL11.md on local pairs only."""

from pathlib import Path
from tempfile import TemporaryDirectory
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
from functools import lru_cache
import csv
from assembly7 import AUTOSOMES
from chains8 import load
from buildcheck import inspect
from prsqc import rows, digest
from fetch11 import jobs, ROOT
from audit5 import write

CELLS = [(pos, b) for pos in ("37", "38") for b in ("37", "38")] + [
    ("sparse", "37"),
    ("mixed", "37"),
]
FIELDS = ("hm_source", "hm_rsID", "hm_chr", "hm_pos")


@lru_cache
def chain():
    return load(37)


def anchor(r, mapper):
    c = r.get("hm_chr")
    p = r.get("hm_pos", "")
    if c not in AUTOSOMES or not p.isdigit() or int(p) < 1:
        return None
    projected = mapper.project("chr" + c, int(p))
    if len(projected) != 1:
        return None
    chrom, x = next(iter(projected))
    if chrom == "chr" + c and x != int(p):
        return (c, p, str(x))


def inputs(r, paths):
    raw = inspect(*paths)
    if (
        raw["score"] != r["id"]
        or not raw["count_matches_header"]
        or raw["rows"] != int(r["declared"])
    ):
        raise ValueError("identity/count")
    meta = {}
    data = []
    for a, b in zip(rows(paths[0], meta), rows(paths[1], {}), strict=True):
        key = a.get("rsID", "")
        data.append(
            (
                key,
                anchor(a, chain()),
                tuple(tuple(row.get(k, "") for k in FIELDS) for row in (a, b)),
            )
        )
    if meta["pgp_id"] != r["publication"]:
        raise ValueError("publication")
    return data


def simulate(r, data, pos, decl, d):
    paths = [d / "37", d / "38"]
    n = 0
    with paths[0].open("w") as a, paths[1].open("w") as b:
        writers = []
        for f, build in zip((a, b), (37, 38)):
            print(
                f"#pgs_id={r['id']}\n#pgp_id={r['publication']}\n#variants_number={r['declared']}\n#genome_build=GRCh{decl}\n#HmPOS_build=GRCh{build}",
                file=f,
            )
            w = csv.writer(f, delimiter="\t", lineterminator="\n")
            w.writerow(("rsID", "chr_name", "chr_position", *FIELDS))
            writers.append(w)
        for key, p, pair in data:
            c = x = ""
            if p and (pos != "sparse" or n < 19):
                n += 1
                newer = pos == "38" or (
                    pos == "mixed" and sha256(key.encode()).digest()[0] % 2
                )
                c, x = p[0], p[2 if newer else 1]
            for w, fields in zip(writers, pair):
                w.writerow((key, c, x, *fields))
    out = inspect(*paths)
    if not out["count_matches_header"] or out["score"] != r["id"]:
        raise ValueError("simulation")
    v = out["predominant_build_conflict"]
    return dict(
        anchors=n,
        **{
            k: out[k]
            for k in ("informative", "matches37", "matches38", "neither", "call")
        },
        screen="abstain" if v is None else "alert" if v else "negative",
    )


def challenge(r):
    paths = [ROOT / f"{r['id']}.{b}.gz" for b in (37, 38)]
    base = dict(
        id=r["id"],
        publication=r["publication"],
        **{
            f"sha256_{b}": digest(p) if p.exists() else ""
            for b, p in zip((37, 38), paths)
        },
    )
    try:
        data = inputs(r, paths)
    except (ValueError, OSError, EOFError, csv.Error) as e:
        print(r["id"], e, flush=True)
        return [
            dict(
                base,
                positions=p,
                declared=b,
                anchors="",
                informative="",
                matches37="",
                matches38="",
                neither="",
                call="",
                screen="failed",
                error=type(e).__name__,
            )
            for p, b in CELLS
        ]
    with TemporaryDirectory() as d:
        return [
            dict(
                base,
                positions=p,
                declared=b,
                **simulate(r, data, p, b, Path(d)),
                error="",
            )
            for p, b in CELLS
        ]


if __name__ == "__main__":
    with ProcessPoolExecutor(3) as pool:
        write(
            Path("results/challenge11.csv"),
            [row for batch in pool.map(challenge, jobs()) for row in batch],
        )
