"""Exploratory height comparison on the fixed development subset."""

import csv
import gzip
import hashlib
import json
from decimal import Decimal
from pathlib import Path

import tomllib

from build import bundle
from prsqc import audit, digest


def prepare(source, dest, card):
    with source.open("rb") as f:
        if hashlib.file_digest(f, "md5").hexdigest() != card["md5"]:
            raise ValueError("Unexpected reference digest")
    with gzip.open(source, "rt") as f, dest.open("w") as o:
        reader = csv.reader(f, delimiter="\t")
        if (
            next(reader)
            != "chromosome base_pair_location effect_allele other_allele effect_allele_frequency beta standard_error p_value variant_id".split()
        ):
            raise ValueError("Reference schema changed")
        w = csv.writer(o, delimiter="\t", lineterminator="\n")
        w.writerow("trait build rsID chr pos effect_allele other_allele beta p".split())
        ids = strong = 0
        for c, p, a, b, _, v, _, pv, rs in reader:
            if (
                pv == "NA"
                or Decimal(pv) > Decimal("5e-8")
                or not c.isdigit()
                or not 1 <= int(c) <= 22
            ):
                continue
            if not rs.startswith("rs") or not rs[2:].isdigit():
                rs = f"pos:{c}:{p}"
            else:
                ids += 1
            strong += 1
            w.writerow([card["trait"], card["build"], rs, c, p, a, b, v, pv])
        return strong, ids


def run(cache=Path("cache"), out=Path("results")):
    card = tomllib.loads(Path("registry.toml").read_text())["height"]
    source = cache / "height.gz"
    ref = cache / "height.tsv"
    strong, ids = prepare(source, ref, card)
    provenance = dict(
        raw_reference_sha256=digest(source),
        reference=card["reference"],
        registry_sha256=digest("registry.toml"),
        strong_rows=strong,
        strong_rsids=ids,
    )
    with (out / "inventory.csv").open() as f:
        inventory = {r["id"]: r for r in csv.DictReader(f)}
    reports = []
    for i, overlap in card["scores"].items():
        row = inventory[i]
        score = cache / (i + ".37.gz")
        if (
            row["partition"] != "development"
            or row["target"] != "height"
            or row["file_check"] != "basic_checks_clear"
            or digest(score) != row["file_sha256"]
        ):
            raise ValueError(i)
        for policy in card["analyses"]:
            d = audit(
                score, ref, card["trait"], card["build"], card["direction"], policy
            )
            if (
                d["id"] != i
                or d["weight_type"] != card["model"]
                or d["label"] != card["trait"]
            ):
                raise ValueError(i)
            d.update(provenance, overlap=overlap)
            if not ids and policy == "primary":
                d["primary"] = d["window"] = "unavailable"
            reports.append(d)
            (cache / f"{i}.{policy}.json").write_text(json.dumps(d, indent=2))
    keys = "id publication protocol overlap observed primary primary_n primary_inverse window_n window_inverse sha256 reference raw_reference_sha256 reference_sha256 registry_sha256 strong_rows strong_rsids".split()
    with (out / "height.csv").open("w") as f:
        w = csv.DictWriter(f, keys, extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        w.writerows(reports)
    bundle(reports, cache / "Height.html")


if __name__ == "__main__":
    run()
