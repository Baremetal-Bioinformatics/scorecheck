"""Paired same-build discrepancies, including unavailable denominators."""

from pathlib import Path
from collections import Counter
from audit5 import assemble, write, coverage
from prsqc import rows, digest
from catalog_scan import ROOT
from wave6 import plan
from build import files


def classify(r):
    a, b = r.get("chr_name", ""), r.get("hm_chr", "")
    x, y = r.get("chr_position", ""), r.get("hm_pos", "")
    if not a or not b or not all(v.isdigit() and int(v) > 0 for v in (x, y)):
        return "unavailable"
    if a != b:
        if a in ("X", "Y", "XY", "23", "24", "25") or b in (
            "X",
            "Y",
            "XY",
            "23",
            "24",
            "25",
        ):
            return "sex_label"
        return "chromosome"
    d = abs(int(x) - int(y))
    if not d:
        return "match"
    if d <= 10:
        return "near"
    return "distant" if d >= 100000 else "intermediate"


def examine(record):
    i = record["id"]
    p = ROOT / f"{i}.GRCh37.gz"
    if digest(p) != record["GRCh37_sha256"]:
        raise ValueError(i)
    meta = {}
    stats = Counter()
    examples = {}
    for j, r in enumerate(rows(p, meta), 1):
        if meta.get("genome_build") not in ("hg19", "GRCh37"):
            stats["other_build"] = int(record["GRCh37_rows"])
            break
        status = classify(r)
        stats[status] += 1
        if status in ("chromosome", "near", "intermediate", "distant", "sex_label"):
            if (
                r.get("hm_source") == "ENSEMBL"
                and r.get("rsID", "").startswith("rs")
                and r.get("rsID") == r.get("hm_rsID")
            ):
                stats["stable_id_discrepancies"] += 1
            if (
                status in ("intermediate", "distant")
                and int(r["chr_position"]) % 1000000 == 0
                and abs(int(r["chr_position"]) - int(r["hm_pos"])) <= 500000
            ):
                stats["million_rounding_candidates"] += 1
            if status not in examples:
                examples[status] = dict(
                    id=i,
                    category=status,
                    row=j,
                    **{
                        k: r.get(k, "")
                        for k in (
                            "rsID",
                            "chr_name",
                            "chr_position",
                            "hm_source",
                            "hm_rsID",
                            "hm_chr",
                            "hm_pos",
                        )
                    },
                )
    keys = "other_build unavailable match near intermediate distant sex_label chromosome".split()
    if sum(stats[k] for k in keys) != int(record["GRCh37_rows"]):
        raise ValueError(i)
    return dict(
        id=i,
        build=meta.get("genome_build", ""),
        **{
            k: stats[k]
            for k in keys + ["stable_id_discrepancies", "million_rounding_candidates"]
        },
    ), list(examples.values())


def combined():
    inventory, reports = assemble()
    new = files("results/wave6.csv")
    expected = list(plan())
    for r, e in zip(new, expected, strict=True):
        if any(
            str(e[k]) != r[k]
            for k in ("id", "publication", "declared", "rank", "sample")
        ):
            raise ValueError("Unexpected sample")
        reports[r["id"]] = r
    return inventory, reports


if __name__ == "__main__":
    inventory, reports = combined()
    write(Path("results/coverage6.csv"), list(coverage(inventory, reports)))
    stats = []
    examples = []
    for i in sorted(reports):
        if reports[i]["comparison"] in ("malformed", "incomplete"):
            continue
        row, ex = examine(reports[i])
        stats.append(row)
        examples.extend(ex)
    write(Path("results/loci6.csv"), stats)
    write(Path("results/examples6.csv"), examples)
