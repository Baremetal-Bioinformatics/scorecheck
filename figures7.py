"""Generate manuscript figures directly from the retained tables."""

from pathlib import Path
from collections import Counter
from expansion import read
from html import escape

INK = "#142f46"
TEAL = "#007b75"
AMBER = "#ab4c1c"


def figure(name, title, subtitle, height):
    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 940 {height}" role="img" aria-labelledby="title desc"><title id="title">{escape(title)}</title><desc id="desc">{escape(subtitle)}</desc><rect width="940" height="{height}" fill="#f8fafc"/><g font-family="Arial, sans-serif" fill="{INK}">'
    ]

    def label(x, y, s, size=16, weight=400, color=INK):
        parts.append(
            f'<text x="{x}" y="{y}" font-size="{size}" font-weight="{weight}" fill="{color}">{escape(str(s))}</text>'
        )

    def rect(x, y, w, h, c):
        parts.append(f'<rect x="{x}" y="{y}" width="{w:.3f}" height="{h}" fill="{c}"/>')

    def save():
        Path("results/" + name + ".svg").write_text(
            "\n".join(parts + ["</g></svg>"]) + "\n"
        )

    label(32, 40, title, 25, 700)
    label(32, 69, subtitle, 16)
    return label, rect, save


def impact():
    data = read("results/impact7.csv")
    label, rect, save = figure(
        "impact7",
        "Rank changes under alternative scoring rules",
        "Profiles leaving the top 1,000 of 10,000 simulated scores after changing how terms are counted.",
        495,
    )
    label(32, 112, "Score", 15, 700)
    label(164, 112, "Change", 15, 700)
    label(360, 112, "Exits at p = 0.25", 15, 700)
    label(778, 112, "Range across p", 15, 700)
    j = 0
    for r in data:
        if r["p"] != "0.25" or r["id"] in ("PGS000340", "PGS003403"):
            continue
        i, m = r["id"], r["mode"]
        vals = [
            int(t["top_decile_exits"]) for t in data if (t["id"], t["mode"]) == (i, m)
        ]
        n = int(r["top_decile_exits"])
        y = 149 + 39 * j
        label(32, y, i)
        label(
            164,
            y,
            {"double": "Double", "drop": "Omit", "replace": "Replace"}[m]
            + " × "
            + r["affected"],
        )
        rect(360, y - 13, 351, 14, "#e1e9ef")
        rect(360, y - 13, n * 1.17, 14, TEAL if m == "double" else AMBER)
        label(720, y, n, 16, 700)
        label(778, y, f"{min(vals)}–{max(vals)}")
        j += 1
    label(
        32,
        439,
        "Bars span 0–300 exits. Ranges use common allele frequencies of 0.05, 0.25 and 0.50.",
        15,
    )
    label(
        32,
        465,
        "Independent simulated dosages. Ranges describe scenarios, without population or clinical interpretation.",
        15,
    )
    save()


def assembly():
    data = read("results/assembly7.csv")
    label, rect, save = figure(
        "assembly7",
        "Assembly evidence in two selected groups",
        "Each block represents one score. Priority cases came from the earlier coordinate screen.",
        346,
    )
    order = [
        ("GRCh37", TEAL, "GRCh37"),
        ("GRCh38", AMBER, "GRCh38"),
        ("unresolved", "#526680", "Unresolved"),
        ("sparse", "#c2ccd8", "Sparse"),
    ]
    for j, (group, title) in enumerate(
        [("priority", "Priority"), ("comparison", "Comparison")]
    ):
        counts = Counter(r["call"] for r in data if r["group"] == group)
        y = 115 + 63 * j
        label(32, y + 5, title, 17, 700)
        x = 162
        for key, col, _ in order:
            for _ in range(counts[key]):
                rect(x, y - 16, 20, 25, col)
                x += 24
    for j, (key, col, title) in enumerate(order):
        x = 34 + j * 217
        rect(x, 230, 15, 15, col)
        label(x + 23, 244, f"{title} ({sum(r['call'] == key for r in data)})")
    label(
        32,
        288,
        "A call requires at least 20 informative identifiers and 90% agreement. Both GRCh38 cases were known.",
        15,
    )
    label(
        32,
        315,
        "The comparison group has no independent labels. Counts do not estimate accuracy.",
        15,
    )
    save()


if __name__ == "__main__":
    impact()
    assembly()
