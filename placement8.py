"""Compare source coordinates directly with RefSNP primary chromosome placements."""

from collections import Counter
from pathlib import Path
from ref8 import targets, CACHE, DR, TIAN
from audit5 import write
from prsqc import digest
from assembly7 import call
import json
import re


AUTOSOME = re.compile(r"NC_0*([1-9]|1[0-9]|2[0-2])\.\d+")


def placements(record):
    loc = {}
    for p in record.get("primary_snapshot_data", {}).get("placements_with_allele", []):
        match = AUTOSOME.fullmatch(p["seq_id"])
        if not match:
            continue
        for trait in p["placement_annot"]["seq_id_traits_by_assembly"]:
            build = trait["assembly_name"].split(".")[0]
            if build not in ("GRCh37", "GRCh38"):
                continue
            alleles = [item["allele"]["spdi"] for item in p["alleles"]]
            if not alleles or any(
                len(a["deleted_sequence"]) != 1 or len(a["inserted_sequence"]) != 1
                for a in alleles
            ):
                continue
            sites = {a["position"] for a in alleles}
            if len(sites) != 1 or build in loc:
                return {}
            loc[build] = match[1] + ":" + str(sites.pop() + 1)
    return loc


def assess(key, r, record):
    if str(record.get("refsnp_id")) != key[2:]:
        return "id_mismatch", "", ""
    loc = placements(record)
    a, b = loc.get("GRCh37", ""), loc.get("GRCh38", "")
    source = r.get("chr_name", "") + ":" + r.get("chr_position", "")
    if not a or not b or a == b or a.split(":")[0] != b.split(":")[0]:
        label = "excluded"
    elif source == a:
        label = "GRCh37"
    elif source == b:
        label = "GRCh38"
    else:
        label = "neither"
    return label, a, b


def alleles(record, r, build):
    pair = [r.get("effect_allele", ""), r.get("other_allele", "")]
    if not all(pair) or build not in ("GRCh37", "GRCh38"):
        return "unassessed", ""
    for p in record["primary_snapshot_data"]["placements_with_allele"]:
        if not AUTOSOME.fullmatch(p["seq_id"]) or not any(
            t["assembly_name"].split(".")[0] == build
            for t in p["placement_annot"]["seq_id_traits_by_assembly"]
        ):
            continue
        bases = {a["allele"]["spdi"]["inserted_sequence"] for a in p["alleles"]}
        if not all(re.fullmatch("[ACGT]+", x) for x in pair):
            status = "unassessed"
        elif any(len(x) != 1 for x in pair):
            status = "non_snv_vs_snv"
        elif set(pair) <= bases:
            status = "compatible"
        elif {x.translate(str.maketrans("ACGT", "TGCA")) for x in pair} <= bases:
            status = "complement_only"
        else:
            status = "incompatible"
        return status, "/".join(sorted(bases))
    raise ValueError("No primary placement")


def compare():
    for i, r in targets():
        if i == DR:
            continue
        key = r["rsID"]
        p = CACHE / (key + ".json")
        record = json.loads(p.read_text()) if p.exists() else {}
        label, a, b = assess(key, r, record) if record else ("missing", "", "")
        status, ref = alleles(record, r, label)
        yield dict(
            id=i,
            rsID=key,
            source=r.get("chr_name", "") + ":" + r.get("chr_position", ""),
            ncbi37=a,
            ncbi38=b,
            vote=label,
            reported_pair=r.get("effect_allele", "") + "/" + r.get("other_allele", ""),
            reference=ref,
            allele_check=status,
            sha256=digest(p) if p.exists() else "",
        )


def summarize(data):
    for i in sorted({r["id"] for r in data}):
        rows = [r for r in data if r["id"] == i]
        ids = Counter(r["rsID"] for r in rows)
        c = Counter(r["vote"] for r in rows if ids[r["rsID"]] == 1)
        a, b, d = c["GRCh37"], c["GRCh38"], c["neither"]
        yield dict(
            id=i,
            scope="post_hoc" if i == TIAN else "submitted_rsids",
            records=len(rows),
            usable=a + b + d,
            match37=a,
            match38=b,
            neither=d,
            excluded=len(rows) - a - b - d,
            call=call(a, b, d),
            conflicts=sum(
                r["allele_check"] in ("incompatible", "non_snv_vs_snv") for r in rows
            ),
        )


if __name__ == "__main__":
    data = list(compare())
    write(Path("results/ref8.csv"), data)
    write(Path("results/ref_summary8.csv"), list(summarize(data)))
