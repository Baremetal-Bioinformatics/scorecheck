"""Post hoc source check of the mixed-coordinate signal in PGS004912."""

from zipfile import ZipFile
from xml.etree import ElementTree as ET
from decimal import Decimal
from assembly7 import CACHE, ROOT, rows, vote, write, Path
from intent import pinned
from prsqc import digest
from expansion import read
from loci6 import combined

LINK = "https://pmc-oa-opendata.s3.amazonaws.com/PMC11170922.1/13073_2024_1355_MOESM1_ESM.docx"
SHA = "c6cffa7761cd68417f73e7b53e2c1cbf5a3a69940377468274388bfa8e5e7ec0"


def compare():
    with ZipFile(pinned(CACHE / "tian.docx", LINK, SHA)) as z:
        table = ET.fromstring(z.read("word/document.xml")).findall(".//{*}tbl")[11]
    data = [
        [
            "".join(s.text or "" for s in c.findall(".//{*}t")).strip()
            for c in r.findall("{*}tc")
        ]
        for r in table.findall("{*}tr")
    ]
    if not data[0][0].startswith("Table S10.") or data[1][2] != "Position (GRCh37)":
        raise ValueError("Title")
    i = "PGS004912"
    p, q = ROOT / f"{i}.GRCh37.gz", CACHE / f"{i}.gz"
    if (
        digest(p) != combined()[1][i]["GRCh37_sha256"]
        or digest(q)
        != next(x for x in read("results/assembly7.csv") if x["id"] == i)["sha256_38"]
    ):
        raise ValueError("File drift")
    for j, (r, s, a) in enumerate(
        zip(rows(p, {}), rows(q, {}), data[2:], strict=True), 3
    ):
        if a[1:3] != [r["chr_name"], r["chr_position"]]:
            raise ValueError(j)
        yield dict(
            row=j,
            source_id=a[0],
            rsID=r["rsID"],
            chr=a[1],
            source_position=a[2],
            pos37=r["hm_pos"],
            pos38=s["hm_pos"],
            mapping={0: "37", 1: "38", 2: "neither", None: "excluded"}[vote(r, s)],
            alleles=int(a[3:5] == [r["effect_allele"], r["other_allele"]]),
            weight=int(Decimal(a[6]) == Decimal(r["effect_weight"])),
        )


if __name__ == "__main__":
    write(Path("results/tian7.csv"), list(compare()))
