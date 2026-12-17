"""Dry-run tools for a family-level study. No automatic access to Catalog records."""

import csv
import zlib
from collections import Counter
from hashlib import sha256
from math import comb
from pathlib import Path
from audit5 import write

LIMITS = {"alert": 120, "negative": 60, "abstain": 60}
LABELS = {"conflict", "agreement", "mixed", "unresolved", "incompatible"}


def screen(grch37, grch38, accession):
    """Apply the build-symmetric local checker to a previously frozen representative."""
    from buildcheck import inspect

    try:
        result = inspect(grch37, grch38)
    except (ValueError, OSError, EOFError, csv.Error, zlib.error):
        return "abstain"
    if result["score"] != accession or not result["count_matches_header"]:
        return "abstain"
    conflict = result["predominant_build_conflict"]
    return "abstain" if conflict is None else "alert" if conflict else "negative"


def sample(frame, seed):
    """Simple random sampling within mutually exclusive family strata."""
    if not seed or not frame or len({r["family"] for r in frame}) != len(frame):
        raise ValueError("Need a seed and one row per family")
    counts = Counter(r["stratum"] for r in frame)
    if set(counts) - set(LIMITS) or any(not r["family"].strip() for r in frame):
        raise ValueError("Invalid frame")

    def priority(r):
        return sha256((seed + "\0" + r["family"]).encode()).hexdigest()

    for stratum, cap in LIMITS.items():
        eligible = [r for r in frame if r["stratum"] == stratum]
        for row in sorted(eligible, key=priority)[:cap]:
            yield dict(
                family=row["family"],
                stratum=stratum,
                population=counts[stratum],
                draw=min(cap, counts[stratum]),
            )


def estimate(draw, labels, *, frame, seed):
    if sorted(draw, key=lambda r: r["family"]) != sorted(
        sample(frame, seed), key=lambda r: r["family"]
    ):
        raise ValueError("Draw differs from frozen frame and seed")
    if (
        len(set(r["family"] for r in draw)) != len(draw)
        or set(labels) != {r["family"] for r in draw}
        or not set(labels.values()) <= LABELS
    ):
        raise ValueError("Require exactly one final label per sampled family")
    result = []
    for s, cap in LIMITS.items():
        group = [r for r in draw if r["stratum"] == s]
        if not group:
            continue
        N = group[0]["population"]
        n = len(group)
        if n != min(cap, N) or any(
            (r["population"], r["draw"]) != (N, n) for r in group
        ):
            raise ValueError("Incomplete stratum")
        c = Counter(labels[r["family"]] for r in group)
        good = c["conflict"]
        known = good + c["agreement"]
        result.append(
            dict(
                stratum=s,
                population=N,
                draw=n,
                **{k: c[k] for k in sorted(LABELS)},
                conditional=good / known if known else None,
                adjudicability=known / n,
                sample_lower=good / n,
                sample_upper=(good + n - known) / n,
                population_lower95=interval(N, n, good)[0] / N,
                population_upper95=interval(N, n, good + n - known)[1] / N,
            )
        )
    if sum(r["draw"] for r in result) != len(draw):
        raise ValueError("Unknown stratum")
    return result


def cdf(N, K, n, x):
    """Finite-population sampling without replacement."""
    return sum(
        comb(K, j) * comb(N - K, n - j)
        for j in range(max(0, n - N + K), min(K, n, x) + 1)
    ) / comb(N, n)


def interval(N, n, k):
    """Equal-tailed conservative 95% interval for population total successes."""
    if not 0 <= k <= n <= N or not n:
        raise ValueError("Invalid counts")

    def last(successes):
        lo, hi = 0, N
        while lo < hi:
            mid = (lo + hi + 1) // 2
            if cdf(N, mid, n, successes) >= 0.025:
                lo = mid
            else:
                hi = mid - 1
        return lo

    return N - last(n - k), last(k)


def planning():
    for N in (12, 50, 120, 250, 1000):
        n = min(N, LIMITS["alert"])
        for unresolved in (0, n // 5, n // 2):
            k = (n - unresolved) // 2
            lower = interval(N, n, k)[0]
            upper = interval(N, n, k + unresolved)[1]
            yield dict(
                families=N,
                draw=n,
                unknown=unresolved,
                confirmed=k,
                low=round(lower / N, 5),
                high=round(upper / N, 5),
            )


if __name__ == "__main__":
    write(Path("results/planning9.csv"), list(planning()))
