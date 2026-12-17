"""Summarize simulated top-decile exits. Range shows seed variation only."""

from itertools import groupby
from statistics import median
from pathlib import Path
from expansion import read
from audit5 import write


def summarize():
    keys = "template phase length_bp p_affected expected_rms expected_corr".split()
    for values, records in groupby(
        read("results/ld8.csv"), lambda r: tuple(r[k] for k in keys)
    ):
        group = list(records)
        if [int(r["repeat"]) for r in group] != list(range(5)) or {
            r["draws"] for r in group
        } != {"10000"}:
            raise ValueError(values)
        exits = [int(r["exits"]) for r in group]
        yield dict(
            zip(keys, values), low=min(exits), median=median(exits), high=max(exits)
        )


def chart(data):
    panels = [
        ("independent", "0", "Independent"),
        ("aligned", "10000", "Aligned · 10 kb"),
        ("aligned", "100000", "Aligned · 100 kb"),
        ("alternating", "100000", "Alternating · 100 kb"),
    ]
    colors = {
        "constant": ("#586676", "Uniform 0.25"),
        "folded": ("#007667", "Folded frequency"),
        "reverse_affected": ("#B14B1D", "Affected frequency reversed"),
    }
    yield '<svg xmlns="http://www.w3.org/2000/svg" width="850" height="570" viewBox="0 0 850 570" role="img" aria-labelledby="title desc"><title id="title">Top-decile exits after doubling one term</title><desc id="desc">Median and range of five synthetic runs. Under independence, reversing the affected frequency changes median exits from 57 to 3 per thousand.</desc><rect width="850" height="570" fill="#fff"/><g font-family="system-ui,sans-serif" fill="#173244" font-size="15">'
    yield '<text x="26" y="36" font-size="23" font-weight="bold">Top-decile exits after doubling one term in PGS000862</text><text x="26" y="66">Exits per 1,000 original top-ranked scores · median and range across five simulated samples</text>'
    for j, (color, label) in enumerate(colors.values()):
        yield f'<circle cx="{35 + j * 228}" cy="100" r="6" fill="{color}"/><text x="{50 + j * 228}" y="105">{label}</text>'
    for mark in range(0, 201, 50):
        x = 210 + 2.8 * mark
        yield f'<path d="M{x} 145v372" stroke="#cfdbde"/><text x="{x}" y="136" text-anchor="middle">{mark}</text>'
    for j, (phase, length, name) in enumerate(panels):
        y = 188 + 94 * j
        yield f'<text x="26" y="{y + 5}">{name}</text>'
        for k, (template, (color, _)) in enumerate(colors.items()):
            (r,) = [
                r
                for r in data
                if (r["template"], r["phase"], r["length_bp"])
                == (template, phase, length)
            ]
            low, mid, high = [210 + 2.8 * r[m] for m in ["low", "median", "high"]]
            v = y + (k - 1) * 24
            yield f'<path d="M{low} {v}H{high}" stroke="{color}" stroke-width="3"/><circle cx="{mid}" cy="{v}" r="5" fill="{color}"/><text x="{high + 10}" y="{v + 5}" fill="{color}">{r["median"]}</text>'
    yield '<text x="26" y="550">Synthetic haplotypes · 10,000 draws per run · distance scales describe simulated dependence</text></g></svg>'


if __name__ == "__main__":
    data = list(summarize())
    write(Path("results/ld_summary8.csv"), data)
    Path("results/exits8.svg").write_text("\n".join(chart(data)) + "\n")
