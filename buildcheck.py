"""Compare local GRCh37 and GRCh38 Catalog harmonizations. No network or corrections."""

import argparse
import json
from pathlib import Path
from assembly7 import infer, call
from prsqc import rows, digest


def inspect(p, q):
    a, b = {}, {}
    n, counts = infer(rows(p, a), rows(q, b))
    if (
        not n
        or not a.get("pgs_id")
        or not a.get("pgp_id")
        or any(
            a.get(k) != b.get(k)
            for k in ("pgs_id", "pgp_id", "genome_build", "variants_number")
        )
    ):
        raise ValueError("Missing or different source identity")
    if a.get("HmPOS_build") != "GRCh37" or b.get("HmPOS_build") != "GRCh38":
        raise ValueError("Supply GRCh37 followed by GRCh38")
    label = call(*counts)
    declared = a.get("genome_build", "NR")
    expected = {
        "hg19": "GRCh37",
        "hg38": "GRCh38",
        "GRCh37": "GRCh37",
        "GRCh38": "GRCh38",
    }.get(declared)
    return dict(
        score=a["pgs_id"],
        declared_build=declared,
        rows=n,
        count_matches_header=str(n) == a.get("variants_number"),
        informative=sum(counts),
        excluded=n - sum(counts),
        matches37=counts[0],
        matches38=counts[1],
        neither=counts[2],
        call=label,
        predominant_build_conflict=label != expected
        if expected and label in ("GRCh37", "GRCh38")
        else None,
        sha256_37=digest(p),
        sha256_38=digest(q),
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("grch37", type=Path)
    ap.add_argument("grch38", type=Path)
    args = ap.parse_args()
    try:
        result = inspect(args.grch37, args.grch38)
    except (ValueError, OSError, EOFError) as exc:
        ap.error(str(exc))
    print(json.dumps(result, indent=2))
