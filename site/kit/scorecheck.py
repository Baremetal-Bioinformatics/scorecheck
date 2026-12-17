"""Scorecheck research review kit. Local, dependency-free and network-free."""

import argparse
from decimal import Decimal, InvalidOperation
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def unique(items):
    obj = {}
    for key, value in items:
        if key in obj:
            raise ValueError("Duplicate key " + key)
        obj[key] = value
    return obj


def load(path):
    if path.stat().st_size > 200000:
        raise ValueError("Oversized file")
    return json.loads(
        path.read_text(encoding="utf-8"),
        object_pairs_hook=unique,
        parse_constant=reject,
    )


def reject(value):
    raise ValueError("Non-finite value " + value)


def fingerprint(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def dataset():
    path = ROOT / "benchmark.json"
    return load(path), fingerprint(path)


def apply_edit(dna, edit):
    offset, ref, alt = edit
    if offset < 0 or offset > len(dna) or not dna.startswith(ref, offset):
        return None
    return dna[:offset] + alt + dna[offset + len(ref) :]


def classify(case):
    """One categorical outcome per named observation, keyed by stable row ID."""
    labels = {}
    for r in case["rows"]:
        kind = case["task"]
        if kind == "multiplicity":
            label = (
                "same"
                if r["file"] == r["source"]
                else "extra"
                if r["file"] > r["source"]
                else "absent"
            )
        elif kind == "position":
            a, b = r["grch37"], r["grch38"]
            label = (
                "uninformative"
                if not a or not b or a == b or not r["reported"]
                else "37"
                if a == r["reported"]
                else "38"
                if b == r["reported"]
                else "neither"
            )
        elif kind == "position-text":
            try:
                a, b = Decimal(r["original"]), Decimal(r["mapped"])
                ok = all(
                    v.is_finite() and v > 0 and v == v.to_integral_value()
                    for v in (a, b)
                )
                label = (
                    "invalid"
                    if not ok
                    else "changed"
                    if a != b
                    else "spelling"
                    if r["original"] != r["mapped"]
                    else "identical"
                )
            except (TypeError, InvalidOperation):
                label = "invalid"
        elif kind == "counts":
            a, b, c = r["inventory"], r["header"], r["observed"]
            label = (
                "unassessed"
                if None in (a, b, c)
                else ("agree", "inventory", "header", "both")[(a != c) + 2 * (b != c)]
            )
        elif kind == "edits":
            x, y = [apply_edit(r["dna"], r[k]) for k in ("left", "right")]
            label = (
                "invalid" if None in (x, y) else "equivalent" if x == y else "different"
            )
        elif kind == "alleles":
            a, b = r["reported"], r["reference"]
            if not a or not b:
                label = "unassessed"
            elif any(len(x) != 1 for x in a):
                label = "different_class"
            elif set(a) <= set(b):
                label = "compatible"
            elif {x.translate(str.maketrans("ACGT", "TGCA")) for x in a} <= set(b):
                label = "complement_only"
            else:
                label = "incompatible"
        else:
            raise ValueError(kind)
        labels[r["id"]] = label
    return labels


def check_predictions(case, observed):
    if not isinstance(observed, dict) or set(observed) != {
        r["id"] for r in case["rows"]
    }:
        raise ValueError("Supply one label per row")
    if any(v not in case["labels"] for v in observed.values()):
        raise ValueError("Unknown label")


def evaluate(case, observed):
    check_predictions(case, observed)
    expected = classify(case)
    diffs = [k for k in observed if observed[k] != expected[k]]
    return dict(
        case=case["id"],
        rows=len(observed),
        matching=len(observed) - len(diffs),
        disagreeing_ids=diffs,
    )


def template(case, sha):
    return dict(
        schema="scorecheck.finding.v1",
        benchmark_sha256=sha,
        case=case["id"],
        method="",
        verdict="",
        observed={},
        evidence_ids=[],
        evidence_summary="",
        limitations="",
    )


def validate(row, case, sha):
    if not isinstance(row, dict) or set(row) != set(template(case, sha)):
        raise ValueError("Unexpected or missing fields")
    schema = load(ROOT / "finding.schema.json")
    for key, rule in schema["properties"].items():
        value = row[key]
        if "const" in rule and value != rule["const"]:
            raise ValueError("Incorrect " + key)
        if "enum" in rule and value not in rule["enum"]:
            raise ValueError("Invalid " + key)
        if rule["type"] == "string":
            if (
                not isinstance(value, str)
                or not rule.get("minLength", 1)
                <= len(value.strip())
                <= len(value)
                <= rule.get("maxLength", 1000)
                or not value.isprintable()
            ):
                raise ValueError("Invalid " + key)
    if row["benchmark_sha256"] != sha or row["case"] != case["id"]:
        raise ValueError("Wrong case or benchmark revision")
    ids = row["evidence_ids"]
    if (
        not isinstance(ids, list)
        or not ids
        or not all(isinstance(i, str) for i in ids)
        or len(set(ids)) != len(ids)
        or not set(ids)
        <= set(row["observed"] if isinstance(row["observed"], dict) else {})
    ):
        raise ValueError("Cite distinct row identifiers")
    result = evaluate(case, row["observed"])
    if row["verdict"] == "reproduced" and result["disagreeing_ids"]:
        raise ValueError("Disagreement requires a different verdict")
    if (
        row["verdict"] == "disputed"
        and result["disagreeing_ids"]
        and not set(ids) & set(result["disagreeing_ids"])
    ):
        raise ValueError("Cite a disputed row")
    return result


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("action", choices=["list", "show", "run", "grade", "init", "check"])
    ap.add_argument("case", nargs="?")
    ap.add_argument("file", type=Path, nargs="?")
    args = ap.parse_args()
    data, sha = dataset()
    cases = {r["id"]: r for r in data["cases"]}
    if args.action == "list":
        return dict(version=data["version"], sha256=sha, cases=list(cases))
    if args.case not in cases:
        ap.error("Select a case from list")
    case = cases[args.case]
    if args.action == "show":
        return case
    if args.action == "run":
        return classify(case)
    if args.action == "init":
        return template(case, sha)
    if not args.file:
        ap.error("A local JSON file is required")
    entry = load(args.file)
    if args.action == "grade":
        return evaluate(case, entry)
    return dict(valid=True, **validate(entry, case, sha))


if __name__ == "__main__":
    try:
        print(json.dumps(main(), indent=2, allow_nan=False))
    except (ValueError, OSError, TypeError, KeyError, RecursionError) as exc:
        raise SystemExit(str(exc))
