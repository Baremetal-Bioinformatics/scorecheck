"""Seeded paired synthetic challenges to the historical direction rule."""

import csv
import random
import tempfile
from pathlib import Path

from prsqc import audit


def challenges(seed=20261214):
    order = random.Random(seed).sample(range(100), 100)
    with tempfile.TemporaryDirectory() as tmp:
        score = Path(tmp) / "score.tsv"
        ref = Path(tmp) / "ref.tsv"
        ref.write_text(
            "trait\tbuild\trsID\tchr\tpos\teffect_allele\tother_allele\tbeta\tp\n"
            + "".join(
                f"Synthetic\tGRCh37\trs{i}\t1\t{1 + i * 1000000}\tA\tG\t{(-1) ** i * (i + 1)}\t5e-8\n"
                for i in range(100)
            )
        )
        for mode, levels in [
            ("flip", [0, 1, 5, 10, 25, 50, 89, 90, 100]),
            ("swap", [100]),
            ("recode", [100]),
            ("scale", [100]),
            ("drop", [90, 91]),
            ("position", [100]),
        ]:
            for level in levels:
                changed = set(order[:level])
                with score.open("w") as f:
                    f.write(
                        "#genome_build=GRCh37\n#weight_type=beta\n#variants_number=100\nrsID\tchr_name\tchr_position\teffect_allele\tother_allele\teffect_weight\n"
                    )
                    for i in range(100):
                        a, b = "A", "G"
                        w = (-1) ** i * (i + 1)
                        p = 1 + i * 1000000
                        if i in changed:
                            if mode == "drop":
                                continue
                            if mode in ("swap", "recode"):
                                a, b = b, a
                            if mode in ("flip", "recode"):
                                w = -w
                            if mode == "scale":
                                w *= 100
                            if mode == "position":
                                p += 1
                        print(f"rs{i}", 1, p, a, b, w, sep="\t", file=f)
                d = audit(score, ref, "Synthetic", "GRCh37", policy="primary")
                yield [
                    seed,
                    mode,
                    level,
                    d["primary_n"],
                    d["primary_inverse"],
                    d["primary"],
                    d["observed"] != d["declared"],
                ]


if __name__ == "__main__":
    with open("results/synthetic.csv", "w") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(
            "seed challenge changed matched inverse status count_mismatch".split()
        )
        w.writerows(challenges())
