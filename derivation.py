"""Trace five known development cases to published allele columns without strand rescue."""

import csv
import xml.etree.ElementTree as ET
import zipfile
from decimal import Decimal as D
from pathlib import Path

from catalog_scan import ROOT, url
from intent import SCORES, TABLE, TABLE_SHA, pinned
from observatory import fixture, read_csv
from prsqc import rows
from replay import reference

CACHE = Path("cache/v4")
S5 = "https://pmc-oa-opendata.s3.amazonaws.com/PMC6497671.1/41598_2019_43058_MOESM2_ESM.xlsx"
S5_SHA = "d546db816f090b79fea534ccccabcadfa297df737c17f8641a936a63aba018e7"


def zubair(path):
    with zipfile.ZipFile(path) as z:
        strings = [
            "".join(x.itertext()) for x in ET.fromstring(z.read("xl/sharedStrings.xml"))
        ]
        if (
            ET.fromstring(z.read("xl/workbook.xml")).find("{*}sheets")[1].get("name")
            != "HDL-C"
        ):
            raise ValueError("Unexpected sheet")
        data = ET.fromstring(z.read("xl/worksheets/sheet2.xml")).find("{*}sheetData")
        for j, row in enumerate(data):
            cells = [
                strings[int(c.findtext("{*}v"))]
                if c.get("t") == "s"
                else c.findtext("{*}v")
                for c in row
            ]
            if j == 0:
                if cells != "profile rsid chr pos altAllele altFreq beta".split():
                    raise ValueError("Unexpected columns")
                continue
            profile, rs, c, pos, alt, freq, beta = cells
            if profile != "polygenic_hdl":
                raise ValueError(profile)
            yield rs, alt, None, D(beta), (c, pos)


def summarize(i, source, scored, ref):
    if len(scored) != len(source) or len(set(x[0] for x in source)) != len(source):
        raise ValueError("Nonunique or incomplete data")
    literal = n = a1 = a2 = opposite = same = 0
    for rs, allele, other, w, loc in source:
        s = scored[rs]
        if (
            allele != s["effect_allele"]
            or (other and other != s["other_allele"])
            or (loc and loc != (s["chr_name"], s["chr_position"]))
        ):
            raise ValueError((i, rs))
        weight = D(s["effect_weight"])
        if not w.is_finite() or float(weight) != float(w):
            raise ValueError((rs, w, weight))
        literal += weight == w
        if not ref.get(rs):
            continue
        pos, x, y, beta, _ = ref[rs]
        if loc and loc != pos:
            continue
        if allele not in (x, y) or (other and {allele, other} != {x, y}):
            continue
        if not other and s.get("hm_inferOtherAllele") != (y if allele == x else x):
            continue
        n += 1
        a1 += allele == x
        a2 += allele == y
        aligned = beta if allele == x else -beta
        opposite += weight == -aligned
        same += weight == aligned
    return [i, len(source), literal, len(source), n, a1, a2, opposite, same]


def run():
    CACHE.mkdir(parents=True, exist_ok=True)
    with pinned(CACHE / "s4", TABLE, TABLE_SHA).open() as f:
        johnson = list(csv.DictReader(f))
    with fixture() as z:
        pilot = {r["id"]: r for r in read_csv(z, "results")}
        for i in (*SCORES, "PGS000825"):
            r = pilot[i]
            trait = r["trait"]
            path = pinned(ROOT / f"{i}.GRCh37.gz", url(i, "GRCh37"), r["sha256"])
            records = list(rows(path, {}))
            byid = {x["rsID"]: x for x in records}
            if len(byid) != len(records):
                raise ValueError("Duplicate score ID")
            if i == "PGS000825":
                src = list(zubair(pinned(CACHE / "z.xlsx", S5, S5_SHA)))
                year = "13"
            else:
                src = [
                    (x["rs#"], x["A2"], x["A1"], D(x["A2_weight"]), None)
                    for x in johnson
                    if x["Trait"] == trait
                ]
                year = "10"
            yield [*summarize(i, src, byid, reference(z, trait, year)), "GLGC20" + year]


if __name__ == "__main__":
    ROOT.mkdir(parents=True, exist_ok=True)
    data = list(run())
    with open("results/derivation.csv", "w") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(
            "id source_rows decimal_equal binary64_equal aligned counted_A1 counted_A2 exact_inverse exact_same reference".split()
        )
        w.writerows(data)

S1 = TABLE.replace("s006", "s003")
S1_SHA = "9d302f6d111dff48e4269feec75c2fd7bebe9ba9f351f8fc51b2bff299debf87"
ARTICLE = "https://journals.plos.org/plosone/article/file?type=manuscript&id=10.1371/journal.pone.0126361"
ARTICLE_SHA = "205f2f5eaefc5d251a07eff9b20f8ec183fdd8e6564cf66fd97fb052e088e841"


def group_means():
    with pinned(CACHE / "s1", S1, S1_SHA).open() as f:
        freq = list(csv.DictReader(f))
    with pinned(CACHE / "s4", TABLE, TABLE_SHA).open() as f:
        weights = list(csv.DictReader(f))
    index = {r["rs#"]: r for r in freq}
    if len(index) != len(freq):
        raise ValueError("Nonunique frequency table")
    table = ET.parse(pinned(CACHE / "j.xml", ARTICLE, ARTICLE_SHA)).find(
        ".//table-wrap"
    )
    observed = [
        ["".join(c.itertext()).strip().split(" ")[0] for c in row]
        for row in table.iterfind(".//tr")
    ]
    if observed[0][1:] != ["African", "Asian", "Caucasian", "Hispanic"]:
        raise ValueError("Group order changed")
    for trait, *means in observed[1:]:
        selected = [x for x in weights if x["Trait"] == trait]
        for group, mean in zip(["AfrA", "AsA", "Cau", "Hisp"], means, strict=True):
            a2 = a1 = D(0)
            for w in selected:
                r = index[w["rs#"]]
                if {w["A1"], w["A2"]} != {r["A1"], r["A2"]}:
                    raise ValueError("Allele mismatch")
                f = D(r[group])
                if w["A2"] != r["A2"]:
                    f = 1 - f
                a2 += 2 * f * D(w["A2_weight"])
                a1 += 2 * (1 - f) * D(w["A2_weight"])
            yield trait, group, mean, a2, a1, D(mean) - a1


if __name__ == "__main__":
    with open("results/group_means.csv", "w") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(
            "trait group published expected_S4_A2 expected_S4_A1 published_minus_A1".split()
        )
        w.writerows(group_means())
