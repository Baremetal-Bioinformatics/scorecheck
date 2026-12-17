"""Investigate source fidelity independently from direction. Public development cases only."""

import csv
import random
import subprocess
import tempfile
from decimal import Decimal
from pathlib import Path

from observatory import fixture, read_csv
from prsqc import digest, rows

TABLE = "https://journals.plos.org/plosone/article/file?type=supplementary&id=info:doi/10.1371/journal.pone.0126361.s006"
TABLE_SHA = "d619372c1dd84958d439707bb9f9fe52a938241eb856dacacd326ee5faa24d7b"
SCORES = ("PGS000060", "PGS000061", "PGS000062", "PGS000063")


def compare(source, scored):
    """Compare exact representation. A recoding may be intentional and requires review."""

    def index(records):
        out = {}
        for rs, a, b, w in records:
            if not rs or rs in out or not a or not b or not w.is_finite():
                raise ValueError("Ambiguous source comparison")
            out[rs] = (a, b, w)
        if not out:
            raise ValueError("Empty comparison")
        return out

    left, right = index(source), index(scored)
    shared = left.keys() & right.keys()
    exact = sum(left[k] == right[k] for k in shared)
    return dict(
        source_n=len(left),
        score_n=len(right),
        missing=len(left) - len(shared),
        extra=len(right) - len(shared),
        changed=len(shared) - exact,
        exact=exact,
    )


def pinned(path, url, sha):
    if not path.exists():
        with tempfile.NamedTemporaryFile(dir=path.parent) as tmp:
            subprocess.run(
                [
                    "curl",
                    "-fsSL",
                    "--retry",
                    "3",
                    "--retry-all-errors",
                    "--proto",
                    "=https",
                    url,
                    "-o",
                    tmp.name,
                ],
                check=True,
            )
            if digest(tmp.name) != sha:
                raise ValueError("Unexpected release " + url)
            path.write_bytes(Path(tmp.name).read_bytes())
    if digest(path) != sha:
        raise ValueError("Unexpected cached release " + url)
    return path


def reconstruct(cache):
    table = pinned(cache / "s4", TABLE, TABLE_SHA)
    with table.open() as f:
        entries = list(csv.DictReader(f))
    with fixture() as z:
        pilot = {r["id"]: r for r in read_csv(z, "results")}
    for i in SCORES:
        r = pilot[i]
        path = pinned(cache / (i + ".gz"), r["url"], r["sha256"])
        expected = [
            (x["rs#"], x["A2"], x["A1"], Decimal(x["A2_weight"]))
            for x in entries
            if x["Trait"] == r["trait"]
        ]
        observed = [
            (
                x["rsID"],
                x["effect_allele"],
                x["other_allele"],
                Decimal(x["effect_weight"]),
            )
            for x in rows(path, {})
        ]
        yield dict(
            id=i,
            trait=r["trait"],
            **compare(expected, observed),
            primary_inverse=r["primary_inverse"],
            primary_n=r["primary_n"],
            source_sha256=TABLE_SHA,
            file_sha256=r["sha256"],
        )


def bmi_review(cache=Path("cache")):
    expected = next(
        s.split()[0]
        for s in Path("results/inputs.sha256").read_text().splitlines()
        if s.endswith("scores.csv")
    )
    if digest(cache / "scores.csv") != expected:
        raise ValueError("Metadata drift")
    with open("results/inventory.csv") as f:
        eligible = {
            r["id"]: r["publication"]
            for r in csv.DictReader(f)
            if r["target"] == "BMI" and r["partition"] == "development"
        }
    with (cache / "scores.csv").open() as f:
        for r in csv.DictReader(f):
            i = r["Polygenic Score (PGS) ID"]
            if i not in eligible:
                continue
            label = r["Reported Trait"]
            yield dict(
                id=i,
                publication=eligible[i],
                label=label,
                route="endpoint_review" if label == "Thinness" else "unchecked",
                intended_direction="unknown",
            )


def route(screen, source_match, intended):
    """Never establish intent by selecting a better-fitting sign."""
    if intended not in ("unknown", "higher", "lower"):
        raise ValueError(intended)
    if source_match is False:
        return "source_difference_review"
    if source_match is None or intended == "unknown" or screen == "sparse":
        return "unresolved"
    if screen == "review":
        return (
            "consistent_with_inverse_intent"
            if intended == "lower"
            else "direction_review"
        )
    return "no_global_alert" if intended == "higher" else "unresolved"


def blind_controls(seed=20261214):
    # The only difference is the hidden source specification. Neither screen sees it.
    observed = [(f"rs{i}", "A", "G", -Decimal(i)) for i in range(1, 21)]
    spec = [(f"rs{i}", "A", "G", Decimal(i)) for i in range(1, 21)]
    cases = [
        ("intentional", observed, "lower"),
        ("transcription_flip", spec, "higher"),
        ("source_inverse_unexplained", observed, "unknown"),
    ]
    random.Random(seed).shuffle(cases)
    from matching import classify, select

    ref = {
        rs: (("1", str(j)), a, b, w, Decimal("1e-12"))
        for j, (rs, a, b, w) in enumerate(spec, 1)
    }
    candidate = [
        (rs, "", "1", str(j), a, b, "", str(w))
        for j, (rs, a, b, w) in enumerate(observed, 1)
    ]
    hits, _ = select(candidate, ref, "primary")
    inverse = sum(h[4] for h in hits)
    screen = classify(len(hits), inverse)
    before = route(screen, None, "unknown")
    for j, (label, src, intent) in enumerate(cases, 1):
        exact = compare(src, observed)["exact"] == len(src)
        yield dict(
            case=j,
            n=len(hits),
            inverse=inverse,
            screen=screen,
            masked=before,
            source_only=route(screen, exact, "unknown"),
            with_specification=route(screen, exact, intent),
            truth=label,
        )


def save(name, records):
    data = list(records)
    with Path("results/intent_" + name + ".csv").open("w") as f:
        writer = csv.DictWriter(f, fieldnames=list(data[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(data)


if __name__ == "__main__":
    cache = Path("cache/intent")
    cache.mkdir(exist_ok=True, parents=True)
    save("controls", blind_controls())
    save("bmi", bmi_review())
    save("source", reconstruct(cache))
