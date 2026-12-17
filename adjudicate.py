"""Independent reparse of review cases with pandas C engine, separate from the scanner."""

import csv
import hashlib
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

from catalog_scan import ROOT
from intent import pinned

SHI = "https://pmc-oa-opendata.s3.amazonaws.com/PMC6558466.1/CAM4-8-3196-s001.docx"
SHA = "9ecc8008f585a0eb9b4c17d991477a22bbd011e894a761b942e32d68c384f859"


def ovarian():
    cache = Path("cache/v4")
    cache.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(pinned(cache / "CAM4-8-3196-s001.docx", SHI, SHA)) as z:
        doc = ET.fromstring(z.read("word/document.xml"))
    markers = []
    for r in doc.iterfind(".//{*}tr"):
        fields = [
            "".join(v.text or "" for v in c.iterfind(".//{*}t"))
            for c in r.findall("{*}tc")
        ]
        if fields and fields[0] == "Ovarian":
            markers.append(fields[1])
    if len(set(markers)) != 10:
        raise ValueError("Check ovarian source")
    return set(markers)


def review(row):
    import pandas as pd

    i = row["id"]
    tables = []
    for kind in ("original", "GRCh37"):
        path = ROOT / f"{i}.{kind}.gz"
        if hashlib.sha256(path.read_bytes()).hexdigest() != row[kind + "_sha256"]:
            raise ValueError("Input drift " + i)
        frame = pd.read_csv(
            path, sep="\t", comment="#", engine="c", dtype=str, na_filter=False
        )
        tables.append(frame)
        if len(frame) != int(row[kind + "_rows"]):
            raise ValueError("Row count conflict " + i)
    a, b = tables

    def anomalies(frame):
        return (
            int(frame[list(a.columns)].duplicated().sum()),
            int(frame.effect_allele.eq("").sum()),
            int(
                frame.apply(lambda col: col.str.contains(r"[\r\n\t]")).any(axis=1).sum()
            ),
        )

    measures = anomalies(a)
    if measures != anomalies(b):
        raise ValueError("Structural differences " + i)
    if i == "PGS000158" and set(a.rsID) != ovarian():
        raise ValueError("Ovarian marker conflict")
    missing = a.effect_weight.eq("")
    if not missing.equals(b.effect_weight.eq("")):
        raise ValueError("Difference in missing weights " + i)
    if not a.effect_allele.equals(b.effect_allele) or not a.effect_weight[~missing].map(
        float
    ).equals(b.effect_weight[~missing].map(float)):
        raise ValueError("Difference in allele or binary64 weight " + i)
    if "rsID" in a and not a.rsID.equals(b.rsID):
        raise ValueError("Identifier order " + i)
    return [
        i,
        row["declared"],
        len(a),
        len(b),
        *measures,
        "agree"
        if not missing.any()
        else f"agree observed, missing weights={missing.sum()}",
        "awaiting_second_reviewer",
    ]


def run():
    result = []
    for filename in ["results/files.csv", "results/large.csv"]:
        with open(filename) as f:
            result.extend(
                review(row) for row in csv.DictReader(f) if row["review"] == "yes"
            )
    with open("results/recheck.csv", "w") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(
            "id declared original_rows GRCh37_rows duplicated blank_effect embedded_separator paired_allele_binary64_weight independent_review".split()
        )
        w.writerows(result)


if __name__ == "__main__":
    run()
