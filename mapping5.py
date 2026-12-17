"""Check a targeted GRCh38 conflict and two other review loci using Ensembl variation records."""

import argparse
import json
import subprocess
from pathlib import Path

from audit5 import write
from catalog_scan import ROOT
from expansion import read
from prsqc import digest, rows

CASES = {
    "PGS000028": ["rs204247", "rs2046210"],
    "PGS000148": ["rs7229639"],
    "PGS005322": ["rs3918226"],
}


def extract(record, rs, assembly="GRCh38"):
    if record["name"] != rs:
        raise ValueError(rs)
    (loc,) = [
        x
        for x in record["mappings"]
        if x["assembly_name"] == assembly and x["coord_system"] == "chromosome"
    ]
    if loc["start"] != loc["end"] or loc["strand"] != 1:
        raise ValueError("Unexpected mapping")
    return str(loc["seq_region_name"]), str(loc["start"]), loc["allele_string"]


def run(cache, fetch=False):
    inputs = {r["id"]: r for r in read("results/files.csv")}
    for i, ids in CASES.items():
        meta = {}
        p = ROOT / f"{i}.GRCh37.gz"
        if digest(p) != inputs[i]["GRCh37_sha256"]:
            raise ValueError(i)
        data = list(rows(p, meta))
        for rs in ids:
            url = f"https://rest.ensembl.org/variation/human/{rs}?content-type=application/json"
            target = cache / f"{rs}.json"
            if fetch and not target.exists():
                cache.mkdir(exist_ok=True, parents=True)
                subprocess.run(
                    ["curl", "-fsSL", "--max-time", "45", url, "-o", str(target)],
                    check=True,
                )
            c, pos, alleles = extract(json.loads(target.read_text()), rs)
            hits = [x for x in data if x["rsID"] == rs]
            if not hits or any(x != hits[0] for x in hits):
                raise ValueError(rs)
            x = hits[0]
            src = (x.get("chr_name", ""), x.get("chr_position", ""))
            status = "not_comparable"
            if meta["genome_build"] in ("hg38", "GRCh38") and all(src):
                status = "agree" if (c, pos) == src else "conflict"
            yield dict(
                id=i,
                rsID=rs,
                terms=len(hits),
                source_build=meta["genome_build"],
                source_position=":".join(src),
                harmonized_GRCh37=x["hm_chr"] + ":" + x["hm_pos"],
                ensembl_GRCh38=c + ":" + pos,
                alleles=alleles,
                coordinate_check=status,
                source=url,
                sha256=digest(target),
            )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--fetch", action="store_true")
    ap.add_argument("--out", type=Path, default=Path("cache/mapping5.csv"))
    args = ap.parse_args()
    write(args.out, list(run(Path("cache/v5"), args.fetch)))
