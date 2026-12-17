"""Independent-dosage upper-tail benchmark by finite probability convolution."""

from decimal import Decimal
from pathlib import Path
from expansion import read
from audit5 import write
from ld8 import panel


def units(records):
    weights = [Decimal(r["effect_weight"]) * 1000 for r in records]
    if any(x != int(x) for x in weights):
        raise ValueError("Weight precision changed")
    return [int(x) for x in weights]


def decile(points, mass):
    import numpy as np

    offset = points.min()
    bins = np.bincount(points.ravel() - offset, weights=mass.ravel())[::-1]
    if abs(bins.sum() - 1) > 1e-10:
        raise ValueError("Invalid probability mass")
    j = np.searchsorted(bins.cumsum(), 0.1)
    threshold = offset + len(bins) - 1 - j
    prob = np.where(
        points == threshold,
        (0.1 - bins[:j].sum()) / bins[j],
        (points > threshold).astype(float),
    )
    if abs((mass * prob).sum() - 0.1) > 1e-10:
        raise ValueError("Tail probability")
    return prob


def tail(weights, freq, index):
    import numpy as np

    dist = np.ones(1)
    # Shift each negative-weight term by a constant to use nonnegative bins.
    for j, (w, p) in enumerate(zip(weights, freq, strict=True)):
        if j == index:
            continue
        if w < 0:
            w, p = -w, 1 - p
        for _ in range(2):
            tmp = np.zeros(len(dist) + w)
            tmp[: len(dist)] += dist * (1 - p)
            tmp[w:] += dist * p
            dist = tmp
    p = freq[index]
    mass = np.outer([(1 - p) ** 2, 2 * p * (1 - p), p * p], dist)
    background = np.arange(len(dist))
    term = weights[index] * np.arange(3)[:, None]
    a, b = (decile(background + k * term, mass) for k in (1, 2))
    # Shared continuous tie breaker for the two rankings.
    return float((mass * np.maximum(a - b, 0)).sum() / 0.1)


def benchmark():
    data = panel()
    weights = units(data)
    frequencies = {
        r["rsID"]: int(r["nonmajor"]) / int(r["total"])
        for r in read("results/frequencies8.csv")
    }
    index = next(i for i, r in enumerate(data) if r["rsID"] == "rs115523882")
    for template in ("constant", "folded", "reverse_affected"):
        freq = [
            0.25 if template == "constant" else frequencies[r["rsID"]] for r in data
        ]
        if template == "reverse_affected":
            freq[index] = 1 - freq[index]
        yield dict(
            template=template,
            expected_exits_per_1000=round(1000 * tail(weights, freq, index), 5),
        )


if __name__ == "__main__":
    write(Path("results/tails8.csv"), list(benchmark()))
