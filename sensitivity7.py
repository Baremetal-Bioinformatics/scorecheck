"""Post hoc assembly threshold sensitivity, keeping the development rule fixed."""

from collections import Counter
from pathlib import Path
from audit5 import write
from expansion import read


def sweep(records):
    for minimum in (10, 20, 30):
        for pct in (80, 90, 95):
            counts = Counter()
            for r in records:
                if r["call"] in ("incompatible", "missing"):
                    counts["unavailable"] += 1
                    continue
                n = int(r["informative"])
                if n < minimum:
                    label = "sparse"
                elif int(r["matches37"]) * 100 >= n * pct:
                    label = "GRCh37"
                elif int(r["matches38"]) * 100 >= n * pct:
                    label = "GRCh38"
                else:
                    label = "unresolved"
                counts[label] += 1
            yield dict(
                minimum=minimum,
                agreement_pct=pct,
                **{
                    k: counts[k]
                    for k in ("GRCh37", "GRCh38", "sparse", "unresolved", "unavailable")
                },
            )


if __name__ == "__main__":
    write(Path("results/sensitivity7.csv"), list(sweep(read("results/assembly7.csv"))))
