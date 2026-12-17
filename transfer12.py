"""Post hoc transfer to smaller previously audited original files."""

from pathlib import Path
from sequence12 import screen, references, CHROMS
from prsqc import digest, rows
from coverage12 import panel, ROOT
from audit5 import write


def check(path, seq):
    meta = {}

    def records():
        for r in rows(path, meta):
            c, p = r.get("chr_name"), r.get("chr_position", "")
            if c in CHROMS and p.isdigit():
                yield c, int(p), (r.get("effect_allele"), r.get("other_allele"))

    out = screen(records(), seq)
    build = meta.get("genome_build", "NR")
    expected = {
        "hg19": "GRCh37",
        "hg38": "GRCh38",
        "GRCh37": "GRCh37",
        "GRCh38": "GRCh38",
    }.get(build)
    status = (
        "abstain"
        if out["call"] not in ("GRCh37", "GRCh38")
        else "unknown"
        if not expected
        else "consistent"
        if expected == out["call"]
        else "review"
    )
    return dict(declared=build, **out, status=status)


def transfer(seq):
    for r in panel():
        if int(r["original_rows"]) > 150000:
            continue
        p = ROOT / (r["id"] + ".original.gz")
        if digest(p) != r["original_sha256"]:
            raise ValueError(p)
        yield dict(id=r["id"], **check(p, seq))


if __name__ == "__main__":
    import argparse
    import json

    ap = argparse.ArgumentParser(description=__doc__)
    group = ap.add_mutually_exclusive_group(required=True)
    group.add_argument("--original", type=Path)
    group.add_argument("--panel", action="store_true")
    args = ap.parse_args()
    seq = references()
    if args.panel:
        write(Path("results/transfer12.csv"), list(transfer(seq)))
    else:
        print(json.dumps(check(args.original, seq)))
