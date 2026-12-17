"""Build the local review site and a deterministic, allowlisted offline kit."""

import json
import zipfile
from pathlib import Path
from expansion import read
from prsqc import digest

SITE = Path("site")
KIT = SITE / "kit"
VERSION = "1.0.1"
# Earlier archives are kept unchanged as evidence for past results.
ARCHIVE = f"scorecheck-kit-{VERSION}.zip"


def cases():
    yield dict(
        id="terms-01",
        task="multiplicity",
        title="Repeated score terms",
        kind="synthetic",
        prompt="Compare the file term count with the source specification for each synthetic marker. Equal counts do not imply biological correctness.",
        labels=["same", "extra", "absent"],
        rows=[
            dict(id=i, source=a, file=b)
            for i, a, b in [("m1", 1, 2), ("m2", 2, 2), ("m3", 1, 0), ("m4", 1, 1)]
        ],
    )
    yield dict(
        id="build-01",
        task="position",
        title="Assembly contrasts",
        kind="synthetic",
        prompt="Classify the reported one-based position against two mappings. A missing reported position, missing mapping or identical mappings are uninformative. Otherwise use the matching assembly or neither.",
        labels=["37", "38", "neither", "uninformative"],
        rows=[
            dict(id=f"p{j}", reported=x, grch37=a, grch38=b)
            for j, (x, a, b) in enumerate(
                [
                    (101, 101, 151),
                    (201, 202, 201),
                    (301, 300, 302),
                    (401, 401, 401),
                    (501, None, 501),
                    (None, 601, 602),
                ],
                1,
            )
        ],
    )
    selected = [
        x
        for x in read("results/ref8.csv")
        if x["id"] == "PGS004912" and x["vote"] == "GRCh38"
    ]
    previous = {r["rsID"] for r in read("results/tian7.csv") if r["mapping"] == "38"}
    if len(selected) != 4 or previous != {r["rsID"] for r in selected}:
        raise ValueError("Check disputed site set")
    yield dict(
        id="alleles-01",
        task="alleles",
        title="Position and allele agreement",
        kind="public extract",
        prompt="Review four selected PGS004912 rows. For single-base references, prioritize missing pairs, then a non-single-base reported allele, direct subset, complement subset, or incompatibility. The reference field is an unordered allele set. This is a selected reconstruction, not a blind test.",
        labels=[
            "unassessed",
            "different_class",
            "compatible",
            "complement_only",
            "incompatible",
        ],
        source="https://pmc.ncbi.nlm.nih.gov/articles/PMC11170922/",
        table="S10",
        rows=[
            dict(
                id=r["rsID"],
                reported=r["reported_pair"].split("/"),
                reference=r["reference"].split("/"),
                record_url="https://api.ncbi.nlm.nih.gov/variation/v0/refsnp/"
                + r["rsID"][2:],
                record_sha256=r["sha256"],
            )
            for r in selected
        ],
    )

    yield dict(
        id="counts-01",
        task="counts",
        title="Header and inventory counts",
        kind="synthetic",
        prompt="Compare observed rows with the inventory and file header. Label the sources that disagree with the observed count. Missing counts are unassessed.",
        labels=["agree", "inventory", "header", "both", "unassessed"],
        rows=[
            dict(id=f"c{j}", inventory=a, header=b, observed=c)
            for j, (a, b, c) in enumerate(
                [
                    (9, 9, 9),
                    (9, 10, 9),
                    (9, 10, 10),
                    (10, 10, 9),
                    (9, None, 9),
                    (0, 0, 0),
                ],
                1,
            )
        ],
    )
    yield dict(
        id="edits-01",
        task="edits",
        title="Shifted sequence edits",
        kind="synthetic",
        prompt="Apply each edit separately to the same reference string. Offsets are zero-based. An empty string inserts or deletes bases. A reference mismatch or out-of-bounds edit makes the pair invalid. Otherwise compare the complete resulting sequences.",
        labels=["equivalent", "different", "invalid"],
        rows=[
            dict(id=f"e{j}", dna=d, left=a, right=b)
            for j, (d, a, b) in enumerate(
                [
                    ("CAAAG", [1, "A", ""], [3, "A", ""]),
                    ("CAAAG", [1, "", "A"], [3, "A", ""]),
                    ("CAAAG", [1, "T", ""], [2, "A", ""]),
                    ("ATATG", [0, "AT", ""], [2, "AT", ""]),
                    ("CTAG", [1, "T", "C"], [2, "A", "C"]),
                    ("AG", [2, "", "T"], [1, "G", "GT"]),
                    ("CT", [3, "", "A"], [1, "T", "TA"]),
                ],
                1,
            )
        ],
    )
    yield dict(
        id="alleles-02",
        task="alleles",
        title="Strand and missing alleles",
        kind="synthetic",
        prompt="For a missing pair or reference choose unassessed. Then check for longer reported alleles, direct subset, complement subset or incompatibility, in that order. A match cannot establish dosage direction.",
        labels=[
            "unassessed",
            "different_class",
            "compatible",
            "complement_only",
            "incompatible",
        ],
        rows=[
            dict(id=f"a{j}", reported=a, reference=b)
            for j, (a, b) in enumerate(
                [
                    ([], ["A", "G"]),
                    (["T", "G"], ["A", "C"]),
                    (["A", "T"], ["A", "T"]),
                    (["T", "C"], ["C", "G"]),
                    (["A", "AG"], ["A", "G"]),
                    (["G", "A"], ["C", "G", "A"]),
                ],
                1,
            )
        ],
    )

    yield dict(
        id="position-text-01",
        task="position-text",
        title="Coordinate spelling",
        kind="synthetic",
        prompt="Use positive one-based positions. A missing, nonfinite, fractional or nonpositive value is invalid. Otherwise label a numeric change first, then a spelling change at equal value, or an identical string.",
        labels=["identical", "spelling", "changed", "invalid"],
        rows=[
            dict(id=f"x{j}", original=a, mapped=b)
            for j, (a, b) in enumerate(
                [
                    ("12000000", "1.2e+07"),
                    ("123", "123"),
                    ("210", "2.11e2"),
                    ("010", "10."),
                    ("10", "10.01"),
                    ("0", "0"),
                    ("5", None),
                    ("13", "NaN"),
                    ("72000000", "72000000.000000001"),
                ],
                1,
            )
        ],
    )


def save(p, obj):
    p.write_text(json.dumps(obj, ensure_ascii=False, indent=2) + "\n", encoding="utf8")


def schema(data, sha):
    def rule(**kw):
        return {"type": "string", **kw}

    fields = dict(
        schema=rule(const="scorecheck.finding.v1"),
        benchmark_sha256=rule(const=sha),
        case=rule(enum=[c["id"] for c in data]),
        method=rule(
            enum=["manual", "independent-code", "agent-assisted", "kit-replay"]
        ),
        verdict=rule(enum=["reproduced", "disputed", "unresolved"]),
        observed={"type": "object", "additionalProperties": {"type": "string"}},
        evidence_ids={
            "type": "array",
            "items": {"type": "string"},
            "minItems": 1,
            "uniqueItems": True,
        },
        evidence_summary=rule(minLength=20, maxLength=800),
        limitations=rule(minLength=10, maxLength=500),
    )
    choices = []
    for c in data:
        ids = [r["id"] for r in c["rows"]]
        choices.append(
            {
                "properties": {
                    "case": {"const": c["id"]},
                    "observed": {
                        "properties": {i: {"enum": c["labels"]} for i in ids},
                        "required": ids,
                        "additionalProperties": False,
                    },
                    "evidence_ids": {"items": {"enum": ids}},
                }
            }
        )
    return {
        "$schema": "https://json-schema.org/draft/2020-12/schema",
        "type": "object",
        "properties": fields,
        "required": list(fields),
        "additionalProperties": False,
        "oneOf": choices,
    }


def build():
    data = list(cases())
    save(KIT / "benchmark.json", dict(version="0.9.0", cases=data))
    sha = digest(KIT / "benchmark.json")
    save(KIT / "finding.schema.json", schema(data, sha))
    (KIT / "LICENSE").write_bytes(Path("LICENSE").read_bytes())
    names = [
        "benchmark.json",
        "scorecheck.py",
        "finding.schema.json",
        "README.md",
        "LICENSE",
    ]
    with zipfile.ZipFile(SITE / ARCHIVE, "w") as z:
        for name in names:
            info = zipfile.ZipInfo("scorecheck-kit/" + name, (2026, 12, 16, 0, 0, 0))
            info.external_attr = 0o100644 << 16
            z.writestr(info, (KIT / name).read_bytes())
    (SITE / "cases").mkdir(exist_ok=True)
    inputs = []
    for case in data:
        name = "cases/" + case["id"] + ".json"
        save(SITE / name, case)
        inputs.append(name)
    manifest = dict(
        version=VERSION,
        benchmark_version="0.9.0",
        status="beta",
        license="MIT",
        evaluator_version="0.9.0",
        benchmark_sha256=sha,
        finding_format="scorecheck.finding.v1",
        network_required=False,
        runtime="Python 3.11+",
        benchmark="kit/benchmark.json",
        schema="kit/finding.schema.json",
        instructions="kit/README.md",
        download=ARCHIVE,
        files={
            n: digest(SITE / n)
            for n in ["kit/" + f for f in names] + [ARCHIVE, "llms.txt"] + inputs
        },
        cases=[
            dict(
                id=r["id"],
                kind=r["kind"],
                url="review/index.html#" + r["id"],
                input="cases/" + r["id"] + ".json",
                task=r["task"],
                rows=len(r["rows"]),
            )
            for r in data
        ],
        contribution=dict(
            repository="https://github.com/Baremetal-Bioinformatics/scorecheck",
            base="main",
            draft=True,
            files_added=1,
            path="findings/CASE-short-description.json",
            template=".github/PULL_REQUEST_TEMPLATE/finding.md",
            requires_human_approval=True,
            automatic_submission=False,
        ),
        working_directory="scorecheck-kit/",
        commands={
            x: "python3 scorecheck.py " + x + args
            for x, args in [
                ("list", ""),
                ("show", " CASE"),
                ("run", " CASE"),
                ("grade", " CASE predictions.json"),
                ("init", " CASE > finding.json"),
                ("check", " CASE finding.json"),
            ]
        },
    )
    save(SITE / "manifest.json", manifest)
    html = Path("portal8.html").read_text()
    (SITE / "review").mkdir(exist_ok=True)
    (SITE / "review/index.html").write_text(
        html.replace("@@COUNT@@", str(len(data)))
        .replace("@@ROWS@@", str(sum(len(r["rows"]) for r in data)))
        .replace("@@DATA@@", json.dumps(data).replace("<", "\\u003c"))
        .replace("@@SHA@@", sha)
        .replace("@@ARCHIVE@@", ARCHIVE)
    )


if __name__ == "__main__":
    build()
