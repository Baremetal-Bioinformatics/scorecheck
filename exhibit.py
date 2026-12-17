"""Draw the calibration tradeoff directly from the release tables."""

from pathlib import Path
from expansion import read


def figure():
    primary = {
        r["flipped_pct"]: r
        for r in read("results/calibration.csv")
        if r["delete"] == "none"
    }
    secondary = {r["flipped_pct"]: r for r in read("results/calibration_size.csv")}
    elements = [
        """<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 980 416" role="img" aria-labelledby="title desc">
<title id="title">Review workload and response to random sign flips</title>
<desc id="desc">The family threshold increases expected new alerts and unmodified alerts versus pooling all eligible training publications. This development replay does not identify true errors.</desc>
<rect width="980" height="416" fill="#fcfcf8"/>
<g font-family="Helvetica,Arial,sans-serif" fill="#183643">"""
    ]

    def label(x, y, text, size=16, weight=400):
        elements.append(
            f'<text x="{x}" y="{y}" font-size="{size}" font-weight="{weight}">{text}</text>'
        )

    label(28, 38, "Calibration changes both detection and review workload", 26, 700)
    label(
        28,
        67,
        "22 development scores across 10 publications · equal weight per publication",
        17,
    )
    label(28, 114, "Threshold", 16, 700)
    label(245, 114, "Unmodified alerts", 16, 700)
    label(600, 114, "New alerts after 10% flips", 16, 700)
    for j, (key, name) in enumerate(
        [
            ("family", "Model family"),
            ("pooled", "Pooled"),
            ("size_matched", "Size-matched pool*"),
            ("fixed", "Fixed background"),
            ("historical", "Historical 90%"),
        ]
    ):
        y = 146 + j * 39
        label(28, y + 5, name)
        for x, level, color in [(245, "0", "#ad5528"), (600, "10", "#087c77")]:
            v = float((secondary if key == "size_matched" else primary)[level][key])
            for width, fill in [(260, "#e7ebe8"), (260 * v, color)]:
                elements.append(
                    f'<rect x="{x}" y="{y - 9}" width="{width:.4f}" height="18" fill="{fill}"/>'
                )
            label(x + 272, y + 5, f"{v:.1%}", 16, 600)
    label(
        28,
        357,
        "Both axes span 0–100%. New alerts require no alert before perturbation. Original cases lack truth labels.",
        15,
    )
    label(
        28,
        386,
        "* Post hoc comparison with four training publications per fold, matching the model-family sample size.",
        15,
    )
    return "\n".join(elements + ["</g></svg>"])


if __name__ == "__main__":
    Path("results/calibration.svg").write_text(figure())
