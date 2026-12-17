"""Build the data behind the score lookup page, site/scores/.

Every result comes from the tables in results/. Context comes from two PGS Catalog
files, which are not in this repository. Download them to cache/ to rebuild:

  https://ftp.ebi.ac.uk/pub/databases/spot/pgs/metadata/pgs_all_metadata_scores.csv
    as cache/scores.csv
  https://ftp.ebi.ac.uk/pub/databases/spot/pgs/metadata/pgs_all_metadata_publications.csv
    as cache/publications.csv

The build stops if either file differs from the 24 November 2026 release used here.

Tables made from changed or simulated files are left out on purpose. They test the
checks, so they say nothing about the published score. That includes challenge11,
controls7, controls9, sequence12, coordinates_masking, sign_lipid and impact7. The
coordinate-only build check in transfer12 is experimental and is also left out.
"""

import json
from pathlib import Path

from expansion import read
from prsqc import digest

OUT = Path("site/scores/data")
SOURCES = {
    "cache/scores.csv": "ee7e26470e55c517cb75a7bc939c7425c317b16e01e597a12c69928ecc143401",
    "cache/publications.csv": "de2303525efc3452016af999d39638f643937b191fe67f985a0b41a60e495846",
}
RELEASED = "2026-11-24"
CHECKED = "2026-12-14"
FILES = "files expansion large wave6 wave7 wave8 wave9".split()
CHECKS = ("file", "build", "direction")
# One letter per check in the index, in the order of CHECKS.
CODES = {"no flag": "n", "needs review": "r", "no answer": "a", "not assessed": "-"}
BUILDS = {"hg19": "GRCh37", "hg37": "GRCh37", "hg38": "GRCh38"}
TRAITS = {
    "HDL": "HDL cholesterol",
    "LDL": "LDL cholesterol",
    "TC": "total cholesterol",
    "TG": "triglycerides",
}
# What the sources say about flagged scores. Each note is recorded in its result's log
# or in V04.md. Add one only after reading the source.
PAPER = "The weights in the file match the paper's own table."
NOTES = {
    ("PGS000018", "file"): (
        "The header says 1,745,180, which is also the number in the paper."
    ),
    ("PGS000028", "file"): "The paper also describes 83 variants.",
    ("PGS000060", "direction"): PAPER,
    ("PGS000061", "direction"): PAPER,
    ("PGS000062", "direction"): PAPER,
    ("PGS000063", "direction"): PAPER,
    ("PGS000148", "file"): (
        "The file has the same 63 variants as the paper. The row is rs7229639."
    ),
    ("PGS000158", "file"): (
        "The paper's supplement lists the same 10 variants as the file."
    ),
    ("PGS000825", "direction"): (
        PAPER + " Three related scores from the same study point the same way as the "
        "reference."
    ),
    ("PGS005307", "file"): "The paper describes 65 variants, the same as the file.",
} | {
    (f"PGS00{i}", "file"): (
        "The paper describes 286 variants. PGS002284 to PGS002287 all have the same 285 "
        "variants, so treat them as one difference, not four."
    )
    for i in range(2284, 2288)
}
EBI_TERMS = "PGS obtained from the Catalog should be cited appropriately"


def count(n, noun):
    return f"{n:,} {noun}" + ("" if n == 1 else "s")


def share(k, n):
    return f"All {n:,}" if k == n else f"{k:,} of {n:,}"


def result(status, summary, table, log, why="", **extra):
    out = dict(status=status, summary=summary)
    if why:
        out["why"] = why
    return out | dict(table=f"results/{table}.csv", log=log, checked=CHECKED) | extra


def file_flags(r):
    """Describe each thing the file check noticed, with ordinary reasons for it."""
    found, why = [], []
    issues = dict(
        x.split("=")
        for x in r["original_checks"].split("|")
        if r["original_checks"] != "clear"
    )
    n, listed = int(r["original_rows"]), int(r["declared"])
    if "inventory_count" in issues:
        found.append(
            f"The file has {count(n, 'row')}, but the Catalog lists "
            f"{count(listed, 'variant')}. The count in the file's own header "
            "doesn't match the rows either."
        )
    elif "header_count" in issues:
        found.append(
            f"The file has {count(n, 'row')}, the number the Catalog lists, but the "
            "count in the file's own header is different."
        )
    if "header_count" in issues:
        why.append(
            "Counts can differ when variants are added, dropped or combined while a "
            "file is prepared, or when one count describes an earlier version. The "
            "counts alone don't show which one is right."
        )
    if "repeated_raw_row" in issues:
        k = int(issues["repeated_raw_row"])
        found.append(
            "One row appears twice." if k == 1 else f"{k:,} rows appear twice."
        )
        why.append(
            "A repeat can be intentional or left over from merging tables. It matters "
            "because scoring tools treat repeats differently: some count both, some "
            "drop both and some stop."
        )
    if "missing_allele" in issues:
        found.append("One row doesn't say which allele to count.")
        why.append("The source paper or its authors may be able to supply it.")
    if "missing_weight" in issues:
        found.append("One row has no weight.")
        why.append("The source paper or its authors may be able to supply it.")
    if "embedded_separator" in issues:
        found.append("One allele contains a line break inside quotation marks.")
        why.append(
            "The file is still valid, but software that reads it line by line could "
            "split that row in two."
        )
    if r["weight_changes"]:
        if int(r["binary64_changes"]) or int(r["sign_changes"]):
            raise ValueError(f"{r['id']}: describe this weight change first")
        k = int(r["weight_changes"])
        found.append(
            f"{count(k, 'weight')} {'is' if k == 1 else 'are'} written slightly "
            "differently in the original and harmonized files. The largest difference "
            f"is {r['max_abs_delta'].replace('E', 'e')}."
        )
        why.append(
            "This looks like rounding in the last digits. Software that uses standard "
            "double precision reads the same number from both files."
        )
    elif r["comparison"] == "rows_differ":
        if r["id"] != "PGS004941":
            raise ValueError(f"{r['id']}: describe this difference first")
        found.append(
            "Two positions are written as 72000000 and 77000000 in the original file, "
            "and as 7.2e+07 and 7.7e+07 in the harmonized file."
        )
        why.append(
            "The numbers are the same. Spreadsheets and data tools often switch large "
            "numbers to this format. Software that expects only digits could skip "
            "those rows."
        )
    known = {
        "header_count",
        "inventory_count",
        "repeated_raw_row",
        "missing_allele",
        "missing_weight",
        "embedded_separator",
    }
    if set(issues) - known or r["original_checks"] != r["GRCh37_checks"] or not found:
        raise ValueError(f"{r['id']}: describe this flag first")
    return " ".join(found), " ".join(dict.fromkeys(why))


def file_checks():
    logs = dict(
        files="FILES.md", expansion="V05.md", large="V04.md", wave6="V06.md",
        wave7="V07.md", wave8="V08.md", wave9="V09.md",
    )  # fmt: skip
    out = {}
    for table in FILES:
        for r in read(f"results/{table}.csv"):
            n, off = int(r["original_rows"]), int(r["without_position"])
            why = ""
            if r["review"] == "yes":
                status = "needs review"
                summary, why = file_flags(r)
            else:
                status = "no flag"
                summary = (
                    f"The original and harmonized files have the same {count(n, 'row')}."
                    if n > 1
                    else "The original and harmonized files have the same single row."
                )
                if r["comparison"] == "format_only":
                    summary += (
                        " Some values are written differently, such as 0.50 and 0.5, "
                        "but mean the same."
                    )
            if off:
                summary += (
                    f" {count(off, 'row')} {'has' if off == 1 else 'have'} no GRCh37 "
                    "position in the harmonized file."
                )
            out[r["id"]] = result(
                status,
                summary,
                table,
                logs[table],
                why,
                sha256=dict(original=r["original_sha256"], GRCh37=r["GRCh37_sha256"]),
            )
    return out


def build_checks(stated):
    """Compare each build call with the build stated in the Catalog."""
    out = {}
    for r in read("results/assembly7.csv"):
        n, a, b = (int(r[k]) for k in ("informative", "matches37", "matches38"))
        says = stated[r["id"]]
        want = BUILDS.get(says, says)
        called, why = r["call"], ""
        if called == "sparse":
            status = "no answer"
            summary = (
                f"The check needs at least 20 positions it can compare, and this file "
                f"gave {n if n else 'none'}. It can only use variants that have an rsID "
                "and a different position in each build."
            )
        elif called == "unresolved":
            best, k = max(("GRCh37", a), ("GRCh38", b), key=lambda x: x[1])
            status = "no answer"
            summary = (
                f"{k:,} of {n:,} positions match {best} ({100 * k / n:.0f}%). The check "
                "needs 90% to give an answer."
            )
        elif want not in ("GRCh37", "GRCh38"):
            raise ValueError(f"{r['id']}: no supported stated build")
        else:
            k = a if called == "GRCh37" else b
            summary = f"{share(k, n)} positions match {called}, "
            if called == want:
                status = "no flag"
                summary += "the build stated for this file."
            else:
                status = "needs review"
                summary += f"but the stated build is {says}."
                why = (
                    "The label may be out of date, or the positions may have been "
                    "updated without changing it. This is about the original file's "
                    "positions, not its weights."
                )
        if says in BUILDS and status == "no flag":
            summary = summary[:-1] + f" ({says} is another name for {want})."
        out[r["id"]] = result(status, summary, "assembly7", "V07.md", why)
    return out


def direction_checks():
    """Use the primary policy, which matches on the file's own variant IDs."""
    out = {}
    for r in read("results/coordinates.csv"):
        n, inverse = int(r["primary_n"]), int(r["primary_inverse"])
        ref = f"a large 2013 study of {TRAITS[r['trait']]} (GLGC)"
        why = ""
        if r["primary"] == "sparse":
            status = "no answer"
            summary = (
                "The check needs at least 10 of the file's variant IDs among the strong "
                f"results of {ref}. It found {n if n else 'none'}."
            )
        elif r["primary"] == "review":
            status = "needs review"
            summary = (
                f"{share(inverse, n)} variants we could "
                f"compare point the opposite way to {ref}."
            )
            why = (
                "The score may be meant to run the other way, for example so that a "
                "higher score means higher risk. The allele columns may also be labelled "
                "differently from what we assumed. The original scoring code could "
                "settle it."
            )
        elif r["primary"] == "below":
            status = "no flag"
            summary = (
                f"{share(n - inverse, n)} variants we could compare point the same way "
                f"as {ref}."
            )
        else:
            raise ValueError(r["primary"])
        if r["type"] == "NR" and status != "no answer":
            summary += " The weight type isn't stated, so we assumed a standard additive score."
        log = "LIPID5.md" if status == "needs review" else "COORDINATES.md"
        out[r["id"]] = result(status, summary, "coordinates", log, why)
    for r in read("results/height.csv"):
        if r["protocol"].endswith("/primary"):
            if r["primary"] != "unavailable":
                raise ValueError(r["id"])
            out[r["id"]] = result(
                "no answer",
                "The check matches variants by ID, and the height study we compared "
                "with doesn't list IDs it can use.",
                "height",
                "COORDINATES.md",
            )
    return out


def assess(stated):
    """Return every result, keyed by score and then by check."""
    tables = dict(
        zip(CHECKS, (file_checks(), build_checks(stated), direction_checks()))
    )
    for (i, check), note in NOTES.items():
        if tables[check][i]["status"] != "needs review":
            raise ValueError(f"{i}: the note no longer applies")
        tables[check][i]["note"] = note
    return {
        i: {k: t[i] for k, t in tables.items() if i in t}
        for i in sorted(set().union(*tables.values()))
    }


def codes(checks):
    return "".join(
        CODES[checks.get(k, {}).get("status", "not assessed")] for k in CHECKS
    )


def ancestry(text):
    return [[a, float(p)] for a, p in (x.rsplit(":", 1) for x in text.split("|") if x)]


def context(m):
    terms = m["License/Terms of Use"]
    out = dict(
        name=m["PGS Name"],
        trait=m["Reported Trait"],
        mapped=m["Mapped Trait(s) (EFO label)"].split("|"),
        publication=m["PGS Publication (PGP) ID"],
        method=m["PGS Development Method"],
        details=m["PGS Development Details/Relevant Parameters"],
        build=m["Original Genome Build"],
        variants=int(m["Number of Variants"]),
        interactions=int(m["Number of Interaction Terms"]),
        weights=m["Type of Variant Weight"],
        ancestry=dict(
            gwas=ancestry(
                m["Ancestry Distribution (%) - Source of Variant Associations (GWAS)"]
            ),
            development=ancestry(
                m["Ancestry Distribution (%) - Score Development/Training"]
            ),
            evaluation=ancestry(m["Ancestry Distribution (%) - PGS Evaluation"]),
        ),
        license="" if terms.startswith(EBI_TERMS) else terms,
        released=m["Release Date"],
    )
    return {k: v for k, v in out.items() if v not in ("", 0, [])}


def lines(records):
    """Write one record per line, so a rebuild gives a readable diff."""
    dump = lambda x: json.dumps(x, ensure_ascii=False, separators=(",", ":"))  # noqa: E731
    return (
        "{\n" + ",\n".join(f"{dump(k)}:{dump(v)}" for k, v in records.items()) + "\n}"
    )


def build():
    for path, sha in SOURCES.items():
        if digest(Path(path)) != sha:
            raise SystemExit(f"{path} is not the {RELEASED} Catalog release.")
    meta = {r["Polygenic Score (PGS) ID"]: context(r) for r in read("cache/scores.csv")}
    if set(meta) != {r["id"] for r in read("results/inventory.csv")}:
        raise SystemExit("The Catalog scores do not match results/inventory.csv.")
    used = {m["publication"] for m in meta.values()}
    papers = {
        r["PGS Publication/Study (PGP) ID"]: [
            r["First Author"],
            r["Title"],
            r["Journal Name"],
            r["Publication Date"][:4],
            r["digital object identifier (doi)"],
            r["PubMed ID (PMID)"],
        ]
        for r in read("cache/publications.csv")
        if r["PGS Publication/Study (PGP) ID"] in used
    }
    results = assess({i: m["build"] for i, m in meta.items()})
    index, shards = {}, {}
    for i, m in sorted(meta.items()):
        checks = results.get(i, {})
        other = [t for t in m["mapped"] if t.lower() != m["trait"].lower()]
        index[i] = [m["trait"], "; ".join(other), m["publication"], codes(checks)]
        shards.setdefault(i[:6], {})[i] = m | dict(checks=checks)
    head = dict(
        about="Scorecheck results and PGS Catalog context. Beta, not for clinical use.",
        catalog_release=RELEASED,
        checked=CHECKED,
        checks=CHECKS,
        codes={v: k for k, v in CODES.items()},
        score_fields=["trait", "mapped traits", "publication", "codes"],
        publication_fields=["first author", "title", "journal", "year", "doi", "pmid"],
    )
    text = json.dumps(head, ensure_ascii=False, indent=1)[:-2]
    text += f',\n"publications":{lines(dict(sorted(papers.items())))}'
    text += f',\n"scores":{lines(index)}\n}}\n'
    out = {"index.json": text}
    out |= {f"{k}.json": lines(v) + "\n" for k, v in shards.items()}
    return out


if __name__ == "__main__":
    files = build()
    OUT.mkdir(parents=True, exist_ok=True)
    for old in OUT.glob("*.json"):
        if old.name not in files:
            old.unlink()
    for name, text in files.items():
        (OUT / name).write_text(text)
    print(f"{len(files)} files, {sum(map(len, files.values())):,} characters")
