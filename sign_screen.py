"""Exploratory sign-only review. Input is one boolean disagreement per lead locus."""

import csv
import math
import random
from functools import lru_cache
from pathlib import Path

from matching import select, windows
from observatory import fixture, read_csv
from replay import reference


@lru_cache(maxsize=8192)
def tail(n, k, p):
    if k == 0:
        return 1.0
    # Start at k and use the binomial recurrence in log space.
    lp = (
        math.lgamma(n + 1)
        - math.lgamma(k + 1)
        - math.lgamma(n - k + 1)
        + k * math.log(p)
        + (n - k) * math.log1p(-p)
    )
    total = math.exp(lp)
    for j in range(k, n):
        lp += math.log(n - j) - math.log(j + 1) + math.log(p) - math.log1p(-p)
        total += math.exp(lp)
    return min(1.0, total)


def screen(n, k, background=None):
    if not isinstance(n, int) or not isinstance(k, int) or not 0 <= k <= n:
        raise ValueError("Invalid counts")
    if background is None:
        return "unverified"
    if not 0 < background < 1:
        raise ValueError("Invalid background")
    if n < 30:
        return "sparse"
    return "review" if tail(n, k, background) <= 0.01 else "below"


LEVELS = (0, 5, 10, 25, 50)


def perturb(signs, rng):
    n = len(signs)
    order = rng.sample(range(n), n)
    for pct in LEVELS:
        m = (pct * n + 50) // 100
        yield pct, sum(signs) + m - 2 * sum(signs[j] for j in order[:m])


def synthetic():
    for n in (30, 100, 300):
        for base, block in ((0.02, 1), (0.10, 1), (0.25, 1), (0.10, 5)):
            alerts = dict.fromkeys(LEVELS, 0)
            for parent in range(500):
                rng = random.Random(20261214 + parent + 1000 * n)
                signs = [
                    flag
                    for _ in range(n // block)
                    for flag in [rng.random() < base] * block
                ]
                for pct, k in perturb(signs, rng):
                    alerts[pct] += screen(n, k, 0.1) == "review"
            for pct, count in alerts.items():
                yield (n, base, block, pct, 500, count)


def lipid():
    with fixture() as z:
        refs = {t: reference(z, t, "13") for t in ("HDL", "TC", "TG", "LDL")}
        for r in read_csv(z, "results"):
            if r["type"] != "beta" or r["primary"] not in ("below", "sparse"):
                continue
            i = r["id"]
            rows = list(
                csv.reader(
                    z.read("lipid-audit/hits/" + i + ".tsv").decode().splitlines()[1:],
                    delimiter="\t",
                )
            )
            hits, _ = select(rows, refs[r["trait"]], "primary")
            signs = [h[4] for h in windows(hits)]
            if (len(signs), sum(signs)) != (
                int(r["window_n"]),
                int(r["window_inverse"]),
            ):
                raise ValueError(i)
            for pct, k in perturb(signs, random.Random("v04-" + i)):
                yield (
                    i,
                    r["publication"],
                    len(signs),
                    pct,
                    k,
                    screen(len(signs), k, 0.1),
                )


if __name__ == "__main__":
    for name, fields, data in [
        ("sim", "n actual_background block flipped_pct parents alerts", synthetic()),
        ("lipid", "id publication n flipped_pct inverse status", lipid()),
    ]:
        with Path("results/sign_" + name + ".csv").open("w") as f:
            w = csv.writer(f, lineterminator="\n")
            w.writerow(fields.split())
            w.writerows(data)
