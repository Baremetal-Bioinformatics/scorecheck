"""Compare original and GRCh37 files. Keep representation changes separate from errors."""

import csv
import gzip
import hashlib
import tempfile
import zlib
from collections import Counter
from decimal import Decimal, InvalidOperation

from prsqc import digest
from spill import Bag

KINDS = ("original", "GRCh37")
KNOWN_CASES = {f"PGS00{i}" for i in range(2284, 2288)}


def canonical(k, v):
    if k.startswith("is_") and v.lower() in ("true", "false"):
        return v.lower()
    if (
        k.startswith("allelefrequency_effect_")
        or k in ("effect_weight", "OR", "HR", "allelefrequency_effect")
        or (k.startswith("dosage_") and k.endswith("_weight"))
    ):
        try:
            value = Decimal(v)
            if value.is_finite():
                if not value:
                    return "0"
                sign, digits, exponent = value.as_tuple()
                s = "".join(map(str, digits))
                return (
                    ("-" if sign else "")
                    + s.rstrip("0")
                    + "e"
                    + str(exponent + len(s) - len(s.rstrip("0")))
                )
        except InvalidOperation:
            pass
    return v


def parse(path, record, kind):
    with tempfile.TemporaryDirectory() as folder:
        return parse_rows(path, record, kind, folder)


def parse_rows(path, record, kind, folder):
    meta = {}
    issues = Counter()
    content = Bag(folder, "raw")
    normalized = Bag(folder, "normalized")
    mapped = 0
    n = 0
    with gzip.open(path, "rt", encoding="utf-8-sig") as f:

        def lines():
            for line in f:
                if line.startswith("#"):
                    key, sep, val = line.strip().lstrip("#").partition("=")
                    if sep:
                        if key in meta and meta[key] != val:
                            issues["header_conflict"] += 1
                        meta[key] = val
                elif line.strip():
                    yield line

        reader = csv.DictReader(lines(), delimiter="\t", strict=True)
        cols = reader.fieldnames or []
        if len(cols) != len(set(cols)):
            issues["duplicate_field"] += 1
        raw = sorted(k for k in cols if not k.startswith("hm_"))
        dosage = all(f"dosage_{i}_weight" in cols for i in range(3))
        if "effect_allele" not in cols:
            issues["missing_allele_column"] += 1
        if "effect_weight" not in cols and not dosage:
            issues["missing_weight_column"] += 1
        for r in reader:
            n += 1
            if None in r or None in r.values():
                issues["width"] += 1
                continue
            if any("\n" in v or "\r" in v or "\t" in v for v in r.values()):
                issues["embedded_separator"] += 1
            # Hash the unmodified source fields including any dosage/interaction terms.
            content.add(
                hashlib.sha256(repr(tuple(r[k] for k in raw)).encode()).digest()
            )
            normalized.add(
                hashlib.sha256(
                    repr(tuple(canonical(k, r[k]) for k in raw)).encode()
                ).digest()
            )
            if not r.get("effect_allele", "").strip():
                issues["missing_allele"] += 1
            weights = [r.get("effect_weight", "")]
            if dosage and not weights[0]:
                weights = [r[f"dosage_{i}_weight"] for i in range(3)]
            for weight in weights:
                if not weight.strip():
                    issues["missing_weight"] += 1
                else:
                    try:
                        if not Decimal(weight).is_finite():
                            issues["nonfinite"] += 1
                    except InvalidOperation:
                        issues["invalid_weight"] += 1
            if (
                kind == "GRCh37"
                and r.get("hm_chr")
                and r.get("hm_pos", "").isdigit()
                and int(r["hm_pos"]) > 0
            ):
                mapped += 1
    if not n:
        issues["empty"] += 1
    if int(record["declared"]) != n:
        issues["inventory_count"] += 1
    if str(n) != meta.get("variants_number"):
        issues["header_count"] += 1
    if record["id"] != meta.get("pgs_id"):
        issues["identity"] += 1
    if record["publication"] != meta.get("pgp_id"):
        issues["publication"] += 1
    if kind == "GRCh37" and meta.get("HmPOS_build") != "GRCh37":
        issues["build"] += 1
    content, repeated = content.finish()
    normalized, _ = normalized.finish()
    if repeated:
        issues["repeated_raw_row"] = repeated
    return n, mapped, raw, content, normalized, issues


def weight_deltas(root, i):
    # Secondary diagnostic only when every non-weight field agrees in row order.
    def read(k):
        with gzip.open(root / f"{i}.{k}.gz", "rt", encoding="utf-8-sig") as f:
            for r in csv.DictReader(
                (line for line in f if not line.startswith("#")),
                delimiter="\t",
                strict=True,
            ):
                yield {
                    key: canonical(key, v)
                    for key, v in r.items()
                    if not key.startswith("hm_")
                }

    changes = binary = signs = 0
    maximum = Decimal(0)
    for a, b in zip(read("original"), read("GRCh37"), strict=True):
        if "effect_weight" not in a or "effect_weight" not in b:
            return {}
        x, y = a.pop("effect_weight"), b.pop("effect_weight")
        if a != b:
            return {}
        if x != y:
            try:
                left, right = Decimal(x), Decimal(y)
            except InvalidOperation:
                return {}
            if not left.is_finite() or not right.is_finite():
                return {}
            changes += 1
            maximum = max(maximum, abs(left - right))
            binary += float(left) != float(right)
            signs += (left > 0) != (right > 0) or (left < 0) != (right < 0)
    if not changes:
        return {}
    return dict(
        weight_changes=changes,
        max_abs_delta=str(maximum),
        binary64_changes=binary,
        sign_changes=signs,
    )


def check(record, root):
    i = record["id"]
    row = {k: record[k] for k in ("id", "publication", "declared", "rank")}
    row["sample"] = record.get(
        "sample", "prior_count_case" if i in KNOWN_CASES else "publication_sample"
    )
    parts = {}
    for kind in KINDS:
        p = root / f"{i}.{kind}.gz"
        if not p.exists():
            row[kind + "_checks"] = "unfetched"
            continue
        row[kind + "_sha256"] = digest(p)
        try:
            n, mapped, cols, content, normalized, issues = parse(p, record, kind)
        except (
            EOFError,
            gzip.BadGzipFile,
            zlib.error,
            csv.Error,
            UnicodeError,
            ValueError,
        ):
            row[kind + "_checks"] = "unreadable"
            continue
        parts[kind] = (cols, content, normalized)
        row[kind + "_rows"] = n
        row[kind + "_checks"] = (
            "|".join(f"{k}={v}" for k, v in sorted(issues.items())) or "clear"
        )
        if kind == "GRCh37":
            row["without_position"] = n - mapped
    if any(
        "width=" in row[k + "_checks"] or "duplicate_field=" in row[k + "_checks"]
        for k in KINDS
    ):
        row["comparison"] = "malformed"
    elif len(parts) < 2:
        row["comparison"] = "incomplete"
    elif parts["original"][0] != parts["GRCh37"][0]:
        row["comparison"] = "fields_differ"
    elif parts["original"][2] != parts["GRCh37"][2]:
        row["comparison"] = "rows_differ"
        if row["original_rows"] == row["GRCh37_rows"]:
            row.update(weight_deltas(root, i))
    elif parts["original"][1] != parts["GRCh37"][1]:
        row["comparison"] = "format_only"
    else:
        row["comparison"] = "same_raw_fields"
    row["review"] = (
        "yes"
        if row["comparison"] not in ("same_raw_fields", "format_only")
        or any(row[k + "_checks"] != "clear" for k in KINDS)
        else "no"
    )
    return row


def report(plan, root, out):
    columns = "id publication declared rank sample original_rows GRCh37_rows without_position original_checks GRCh37_checks comparison review weight_changes max_abs_delta binary64_changes sign_changes original_sha256 GRCh37_sha256".split()
    tmp = out.with_suffix(".csv.part")
    counts = Counter()
    with tmp.open("w") as f:
        w = csv.DictWriter(f, columns, lineterminator="\n")
        w.writeheader()
        for record in plan:
            row = check(record, root)
            counts[row["comparison"]] += 1
            w.writerow(row)
    tmp.replace(out)
    print(counts)
