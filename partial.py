"""Check already aligned evidence against a verified direct source, or run the Q2 experiment."""

import argparse
import csv
import json
import random
from collections import Counter
from decimal import Decimal
from fractions import Fraction
from pathlib import Path

from matching import classify
from prsqc import digest


def number(value):
    d = Decimal(str(value))
    if not d.is_finite():
        raise ValueError("Nonfinite coefficient or parameter")
    return Fraction(d)


def compare(evidence, *, source="", multiplier="1", tolerance="0"):
    """source is an explicit attestation that aligned_beta represents the intended model."""
    m, eps = number(multiplier), number(tolerance)
    if m <= 0 or eps < 0:
        raise ValueError("Expected positive multiplier and nonnegative tolerance")
    result = dict(
        protocol="source/0.3",
        source=source,
        multiplier=str(multiplier),
        tolerance=str(tolerance),
        n=len(evidence),
        findings=[],
        status="unverified",
    )
    if not source.strip():
        return result
    if len(evidence) < 10:
        result["status"] = "sparse"
        return result
    seen = set()
    low = Fraction(0)
    high = None
    for r in evidence:
        key = r["rsID"]
        if not key or key in seen:
            raise ValueError("Missing or duplicate marker")
        seen.add(key)
        expected = number(r["aligned_beta"]) * m
        actual = number(r["weight"])
        if not expected or not actual:
            raise ValueError("Requires nonzero aligned evidence")
        lo = (abs(actual) - eps) / abs(expected)
        hi = (abs(actual) + eps) / abs(expected)
        low = max(low, lo)
        high = hi if high is None else min(high, hi)
        if abs(expected - actual) <= eps:
            continue
        if actual * expected < 0:
            reason = (
                "reversal" if abs(expected + actual) <= eps else "sign_and_magnitude"
            )
        else:
            reason = "magnitude"
        result["findings"].append(
            dict(
                rsID=key, reason=reason, actual=str(r["weight"]), expected=str(expected)
            )
        )
    counts = Counter(f["reason"] for f in result["findings"])
    if not counts:
        status = "within_tolerance"
    elif counts["reversal"] == len(evidence):
        status = "all_reversed"
    elif set(counts) == {"reversal"}:
        status = "partial_reversal"
    elif set(counts) == {"magnitude"} and low <= high:
        status = "common_scale"
        result["factor_interval"] = [str(low), str(high)]
    else:
        status = "other_discrepancy"
    result["status"] = status
    return result


def challenges():
    for seed in range(20):
        rng = random.Random(20261214 + seed)
        base = [
            Decimal(rng.randint(1, 99999) * rng.choice([-1, 1])) / 100000
            for _ in range(100)
        ]
        sample = rng.sample(range(100), 100)
        targets = {
            "random": rng.sample(range(100), 100),
            "largest": sorted(range(100), key=lambda j: -abs(base[j])),
            "block": list(range(100)),
        }
        for n in (100, 25, 5):

            def run(
                mode,
                amount,
                weights,
                changed=(),
                *,
                source="synthetic",
                multiplier="1",
                tolerance="0",
                direction=1,
            ):
                rows = [
                    dict(
                        rsID=f"test{j}",
                        weight=weights[j],
                        aligned_beta=base[j] * direction,
                    )
                    for j in sample[:n]
                ]
                report = compare(
                    rows, source=source, multiplier=multiplier, tolerance=tolerance
                )
                inv = sum(r["weight"] * r["aligned_beta"] < 0 for r in rows)
                visible = set(sample[:n]).intersection(changed)
                yield [
                    seed,
                    n,
                    mode,
                    amount,
                    len(visible),
                    classify(n, inv),
                    report["status"],
                    len(report["findings"]),
                ]

            for mode, order in targets.items():
                for k in (1, 5, 10, 25, 50):
                    changed = order[:k]
                    weights = [-v if j in changed else v for j, v in enumerate(base)]
                    yield from run(mode, k, weights, changed)
            for factor in ("0.01", "0.1", "10", "100"):
                yield from run(
                    "scale", factor, [v * Decimal(factor) for v in base], range(100)
                )
            yield from run("unaltered", "", base)
            yield from run(
                "rounding",
                "",
                [v.quantize(Decimal("0.0001")) or v for v in base],
                tolerance="0.00005",
            )
            yield from run("units", "", [v * 100 for v in base], multiplier="100")
            yield from run("intentional_inverse", "", [-v for v in base], direction=-1)
            yield from run(
                "joint",
                "",
                [v * (-1 if j % 3 == 0 else 1) for j, v in enumerate(base)],
                source="",
            )
            yield from run("external", "", [v * 100 for v in base], source="")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "report",
        type=Path,
        nargs="?",
        help="Full CLI JSON with complete primary evidence",
    )
    parser.add_argument(
        "--verified-source",
        default="",
        help="Citation of independently checked direct source for aligned weights",
    )
    parser.add_argument("--multiplier", default="1")
    parser.add_argument("--tolerance", default="0")
    args = parser.parse_args()
    if args.report:
        report = json.loads(args.report.read_text())
        if report["primary_n"] != len(report["evidence"]):
            raise ValueError("Incomplete evidence")
        result = compare(
            report["evidence"],
            source=args.verified_source,
            multiplier=args.multiplier,
            tolerance=args.tolerance,
        )
        result.update(
            report_sha256=digest(args.report),
            id=report["id"],
            observed=report["observed"],
        )
        print(json.dumps(result, indent=2))
    else:
        with Path("results/partial.csv").open("w", newline="") as f:
            w = csv.writer(f, lineterminator="\n")
            w.writerow(
                "parent matched challenge amount visible historical status findings".split()
            )
            w.writerows(challenges())


if __name__ == "__main__":
    main()
