"""Post hoc mapping screen restricted to smaller bounded files."""

import csv
import gzip
from audit5 import assemble
from catalog_scan import ROOT
from prsqc import digest


def split_loci(records):
    pos = {}
    for r in records:
        rs = r.get("rsID", "")
        a = (r.get("chr_name"), r.get("chr_position"))
        b = (r.get("hm_chr"), r.get("hm_pos"))
        if not rs.startswith("rs") or not rs[2:].isdigit() or not all(a + b):
            continue
        if not all(p.isdigit() and int(p) > 0 for p in [a[1], b[1]]):
            continue
        pos.setdefault(a, set()).add((rs, b))
    return {
        k: sorted(v)
        for k, v in pos.items()
        if len({x[0] for x in v}) > 1 and len({x[1] for x in v}) > 1
    }


def analyze():
    _, reports = assemble()
    for i, r in sorted(reports.items()):
        if int(r["declared"]) > 20000 or r["comparison"] in ("incomplete", "malformed"):
            continue
        path = ROOT / (i + ".GRCh37.gz")
        if digest(path) != r["GRCh37_sha256"]:
            raise ValueError(i)
        with gzip.open(path, "rt", encoding="utf-8-sig") as f:
            build = ""
            for line in f:
                if line.startswith("#genome_build="):
                    build = line.strip().split("=", 1)[1]
                if not line.startswith("#") and line.strip():
                    break
            fields = line.rstrip("\r\n").split("\t")
            if build not in ("hg19", "hg38", "GRCh37", "GRCh38") or not {
                "rsID",
                "chr_position",
                "chr_name",
                "hm_chr",
                "hm_pos",
            } <= set(fields):
                continue
            groups = split_loci(
                csv.DictReader(f, delimiter="\t", fieldnames=fields, strict=True)
            )
            yield (
                i,
                build,
                len(groups),
                "|".join(
                    f"{c}:{p} " + ",".join(f"{rs}={a}:{b}" for rs, (a, b) in v)
                    for (c, p), v in groups.items()
                ),
            )


if __name__ == "__main__":
    with open("results/collisions.csv", "w") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["id", "build", "groups", "original_to_GRCh37"])
        w.writerows(analyze())
