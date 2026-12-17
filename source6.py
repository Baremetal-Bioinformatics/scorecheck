"""Read selected supplementary tables by column, preserving multiplicity."""

from pathlib import Path
import zipfile
import xml.etree.ElementTree as ET
import re

from collections import Counter
from math import ulp
from audit5 import assemble, write
from prsqc import rows, digest
from catalog_scan import ROOT
from intent import pinned


def sheet(path, n):
    with zipfile.ZipFile(path) as z:
        strings = [
            "".join(x.itertext()) for x in ET.fromstring(z.read("xl/sharedStrings.xml"))
        ]
        with z.open(f"xl/worksheets/sheet{n}.xml") as stream:
            for _, row in ET.iterparse(stream):
                if not row.tag.endswith("}row"):
                    continue
                result = {}
                for cell in row.findall("{*}c"):
                    v = cell.findtext("{*}v")
                    if v is None:
                        continue
                    result[re.match("[A-Z]+", cell.get("r"))[0]] = (
                        strings[int(v)] if cell.get("t") == "s" else v
                    )
                yield int(row.get("r")), result
                row.clear()


SOURCES = {
    "aly": (
        "https://static-content.springer.com/esm/art%3A10.1038%2Fs41588-021-00948-2/MediaObjects/41588_2021_948_MOESM2_ESM.xlsx",
        "729fd83603077f02da09ea6c76ce33dc7869f417e740c69200e0a7eb3dda15e8",
        9,
    ),
    "blood": (
        "https://pmc-oa-opendata.s3.amazonaws.com/PMC7482360.1/mmc3.xlsx",
        "884fa1ee696b4eedebfd4b3e4897f2f805e7f3a83e1b97cedee5369a2397661a",
        1,
    ),
    "crc": (
        "https://static-content.springer.com/esm/art%3A10.1038%2Fs41588-022-01222-9/MediaObjects/41588_2022_1222_MOESM3_ESM.xlsx",
        "8c01f6ace7542e30debbe37a69830a088c4d10e86bb18b06f2fd5cbaf37e8558",
        4,
    ),
}


def table(k):
    url, sha, n = SOURCES[k]
    folder = Path("cache/v6")
    folder.mkdir(exist_ok=True, parents=True)
    return sheet(pinned(folder / (k + ".xlsx"), url, sha), n)


def catalog(i, reports):
    p = ROOT / f"{i}.GRCh37.gz"
    rec = reports[i]
    if (
        rec["comparison"] not in ("same_raw_fields", "format_only")
        or digest(p) != rec["GRCh37_sha256"]
    ):
        raise ValueError(i)
    return list(rows(p, {}))


def signed(r, x, relaxed=False):
    chrom = "X" if relaxed and r["I"] == "XY" else r["I"]
    if (x["chr_name"], x["chr_position"]) != (chrom, r["J"]):
        return False
    pair = x["effect_allele"], x["other_allele"]
    if pair == (r["L"], r["K"]):
        sgn = 1
    elif pair == (r["K"], r["L"]):
        sgn = -1
    else:
        return False
    expected = sgn * float(r["P"])
    return abs(expected - float(x["effect_weight"])) <= (
        ulp(expected) if relaxed else 0
    )


def repeats(reports):
    blood = list(table("blood"))
    aly = [(j, r) for j, r in table("aly") if r.get("BQ") == "Retinopathy"]
    for i, t in [
        ("PGS000862", "Retinopathy"),
        ("PGS000177", "MONO#"),
        ("PGS000178", "MONO%"),
        ("PGS000181", "MSCV"),
    ]:
        data = catalog(i, reports)
        (dup,) = [x for x, n in Counter(r["rsID"] for r in data).items() if x and n > 1]
        if t == "Retinopathy":
            raw = aly
            col = "BR"

            def compare(r, x):
                return r["BS"] == x["effect_allele"] and float(r["BT"]) == float(
                    x["effect_weight"]
                )
        else:
            raw = [(j, r) for j, r in blood if r["A"] == t]
            col = "G"
            compare = signed
        by_id = {}
        for j, r in raw:
            by_id.setdefault(r[col], []).append((j, r))
        matches = [
            x["rsID"]
            for x in data
            if any(compare(r, x) for j, r in by_id.get(x["rsID"], []))
        ]
        # A secondary pass permits one ULP, blank IDs and XY to X labels.
        # Retain source row identity to detect reuse of one association.
        used = Counter()
        for x in data:
            if t == "Retinopathy":
                candidates = [j for j, r in by_id[x["rsID"]] if compare(r, x)]
            else:
                pool = by_id.get(x["rsID"], []) if x["rsID"] else raw
                candidates = [j for j, r in pool if signed(r, x, True)]
            if candidates:
                chosen = min(candidates, key=lambda j: used[j])
                used[chosen] += 1
        yield dict(
            id=i,
            secondary_matched=sum(used.values()),
            distinct_source_rows=len(used),
            trait=t,
            source_rows=len(raw),
            file_rows=len(data),
            matched_rows_with_reuse=len(matches),
            matched_unique_ids=len(set(matches)),
            repeat=dup,
            file_occurrences=sum(x["rsID"] == dup for x in data),
            source_occurrences=len(by_id[dup]),
            source_rows_for_repeat="|".join(str(j) for j, r in by_id[dup]),
            repeat_matches=matches.count(dup),
        )


def crc(reports):
    data = catalog("PGS003850", reports)
    by_id = {x["rsID"]: x for x in data}
    raw = [(j, r) for j, r in table("crc") if j > 3 and r.get("D")]
    if len(by_id) != len(data) or Counter(r["D"] for j, r in raw) != Counter(
        by_id.keys()
    ):
        raise ValueError("ID mismatch")
    for j, r in raw:
        x = by_id[r["D"]]
        c, p = r["C"].split("_")[0].split(":")
        yield dict(
            rsID=r["D"],
            source_row=j,
            source_pos=r["B"],
            variant_pos=p,
            file_pos=x["chr_position"],
            hm_pos=x["hm_pos"],
            same_chr=int(
                r["A"] == ("X" if c == "23" else c) == x["chr_name"] == x["hm_chr"]
            ),
            alleles_agree=int(
                (r["E"], r["F"]) == (x["effect_allele"], x["other_allele"])
            ),
            beta_within_half_unit=int(
                abs(float(r["G"].removesuffix(" *")) - float(x["effect_weight"]))
                <= 0.00050000000001
            ),
        )


if __name__ == "__main__":
    _, reports = assemble()
    write(Path("results/repeats6.csv"), list(repeats(reports)))
    write(Path("results/crc6.csv"), list(crc(reports)))
