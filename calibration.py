"""Exploratory publication-held-out calibration on previously inspected development cases."""

import csv
import math
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from pathlib import Path
from statistics import mean

from prsqc import digest
from sign_screen import screen

BASE = Path("results")
METHODS = {
    "associated": [
        "GWAS-significant (lead and secondary) variants",
        "Genome-wide significant SNPs",
        "Genome-wide significant variants",
        "Previously associated SNPs",
    ],
    "clumped": [
        "Clumping and Thresholding (C+T)",
        "LD-pruning and p-value thresholding",
        "P + T",
        "Pruning and Thresholding (P+T)",
        "pt_clump.auto",
        "pt_clump_nested.CV",
    ],
    "ldpred2": ["LDpred2", "LDpred2 (bigsnpr)", "LDpred2-auto", "LDpred2.CV"],
}


def family(method):
    return next(
        (
            k
            for k, v in METHODS.items()
            if method.casefold() in {m.casefold() for m in v}
        ),
        "unsupported",
    )


def inputs():
    src = BASE / "sign_lipid.csv"
    meta = Path("cache/scores.csv")
    if (
        digest(src)
        != "61708835fb54f3fa6e61099d7f14c86cda5cf34d755cb0a7a63481715e4b18c2"
        or digest(meta) != (BASE / "inputs.sha256").read_text().split()[0]
    ):
        raise ValueError("Input drift")
    with src.open() as f:
        cases = {x["id"]: x for x in csv.DictReader(f) if x["flipped_pct"] == "0"}
    with (BASE / "inventory.csv").open() as f:
        dev = {
            x["id"]: x["publication"]
            for x in csv.DictReader(f)
            if x["id"] in cases and x["partition"] == "development"
        }
    with meta.open() as f:
        methods = {
            x["Polygenic Score (PGS) ID"]: x["PGS Development Method"]
            for x in csv.DictReader(f)
            if x["Polygenic Score (PGS) ID"] in cases
        }
    for i, x in cases.items():
        pub = x["publication"]
        if dev.get(i) != pub:
            raise ValueError("Development membership mismatch")
        n, k = int(x["n"]), int(x["inverse"])
        group = family(methods[i])
        status = (
            "prior_publication"
            if pub in ("PGP000045", "PGP000210")
            else "sparse"
            if n < 30
            else "unsupported"
            if group == "unsupported"
            else "eligible"
        )
        yield dict(
            id=i,
            publication=pub,
            method=methods[i],
            family=group,
            n=n,
            inverse=k,
            status=status,
        )


@lru_cache(None)
def flips(n, k, pct):
    m = (pct * n + 50) // 100
    return tuple(
        (k + m - 2 * j, math.comb(k, j) * math.comb(n - k, m - j) / math.comb(n, m))
        for j in range(max(0, k + m - n), min(m, k) + 1)
    )


@lru_cache(None)
def fixed(n):
    return next((k for k in range(n + 1) if screen(n, k, 0.1) == "review"), n + 1)


def fit(cases):
    groups = defaultdict(set)
    for r in cases:
        if r["status"] == "eligible":
            groups[r["family"]].add(r["publication"])
    supported = [
        r for r in cases if r["status"] == "eligible" and len(groups[r["family"]]) >= 4
    ]
    for r in cases:
        if r["status"] != "eligible":
            yield dict(r)
            continue
        pub = r["publication"]
        g = r["family"]
        train = [x for x in supported if x["publication"] != pub]
        same = [x for x in train if x["family"] == g]
        if len(groups[g]) < 4:
            yield dict(r, status="too_few_publications")
            continue
        n = r["n"]

        def cutoff(pool):
            return 1 + math.floor(n * max(Fraction(x["inverse"], x["n"]) for x in pool))

        yield dict(
            r,
            train_publications=len(groups[g]) - 1,
            family_min=cutoff(same),
            pooled_min=cutoff(train),
            fixed_min=fixed(n),
            historical_min=(9 * n + 9) // 10,
        )


RULES = ("family", "pooled", "fixed", "historical")


def evaluate(folds, pct):
    by_pub = defaultdict(list)
    for r in folds:
        if r["status"] != "eligible":
            continue
        k = r["inverse"]
        limits = [r[x + "_min"] for x in RULES]
        values = [0.0] * 8
        for changed, prob in flips(r["n"], k, pct):
            events = [changed >= limit and (not pct or k < limit) for limit in limits]
            for j, event in enumerate(events):
                if event:
                    values[j] += prob
            for j, control in enumerate(events[1:3]):
                if events[0] != control:
                    values[4 + 2 * j + int(control)] += prob
        by_pub[r["publication"]].append(values)
    if not by_pub:
        raise ValueError("No supported folds")
    macro = [
        mean(v)
        for v in zip(*[list(map(mean, zip(*values))) for values in by_pub.values()])
    ]
    return [
        len(by_pub),
        sum(map(len, by_pub.values())),
        *macro,
        macro[0] - macro[1],
        macro[0] - macro[2],
    ]


def write(out=BASE):
    cases = list(inputs())
    folds = list(fit(cases))
    with (out / "calibration_folds.csv").open("w") as f:
        w = csv.DictWriter(
            f,
            list(cases[0]) + ["train_publications"] + [r + "_min" for r in RULES],
            lineterminator="\n",
        )
        w.writeheader()
        w.writerows(folds)
    with (out / "calibration.csv").open("w") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(
            [
                "delete",
                "flipped_pct",
                "publications",
                "scores",
                *RULES,
                "gain_pooled",
                "loss_pooled",
                "gain_fixed",
                "loss_fixed",
                "net_pooled",
                "net_fixed",
            ]
        )
        for pub in ["none"] + sorted(
            {r["publication"] for r in folds if r["status"] == "eligible"}
        ):
            training = list(fit([r for r in cases if r["publication"] != pub]))
            for pct in (0, 5, 10, 25, 50):
                w.writerow([pub, pct, *[round(x, 8) for x in evaluate(training, pct)]])

    with (out / "calibration_size.csv").open("w") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow("flipped_pct family size_matched net".split())
        w.writerows(size_control(folds))


def size_control(folds):
    eligible = [r for r in folds if r["status"] == "eligible"]
    maxima = defaultdict(Fraction)
    for r in eligible:
        p = r["publication"]
        maxima[p] = max(maxima[p], Fraction(r["inverse"], r["n"]))
    # Average over every same-size training set within each held-out fold.
    limits = []
    for r in eligible:
        others = [v for p, v in maxima.items() if p != r["publication"]]
        values = [
            1 + math.floor(r["n"] * max(group))
            for group in combinations(others, r["train_publications"])
        ]
        limits.append(values)
    for pct in (0, 5, 10, 25, 50):
        grouped = defaultdict(list)
        for r, cuts in zip(eligible, limits, strict=True):
            changes = flips(r["n"], r["inverse"], pct)
            grouped[r["publication"]].append(
                mean(
                    sum(
                        p
                        for k, p in changes
                        if k >= cut and (not pct or r["inverse"] < cut)
                    )
                    for cut in cuts
                )
            )
        rate = mean(map(mean, grouped.values()))
        model = evaluate(folds, pct)[2]
        yield pct, round(model, 8), round(rate, 8), round(model - rate, 8)


if __name__ == "__main__":
    write()
