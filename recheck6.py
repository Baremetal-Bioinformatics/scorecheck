"""Reparse the large-pair queue with the independent pandas parser."""

from pathlib import Path
from audit5 import write
from expansion import read
from recheck5 import recheck
from catalog_scan import ROOT


def run():
    import pandas as pd

    for r in read("results/wave6.csv"):
        if r["review"] != "yes" or r["comparison"] == "incomplete":
            continue
        check = recheck(r)
        df = pd.read_csv(
            ROOT / (r["id"] + ".original.gz"),
            sep="\t",
            comment="#",
            dtype=str,
            na_filter=False,
        )
        duplicates = df[df.duplicated(keep=False)]
        yield dict(
            **check,
            duplicate_groups=len(duplicates.drop_duplicates()),
            duplicate_rows=len(duplicates),
            max_multiplicity=int(duplicates.value_counts().max())
            if len(duplicates)
            else 1,
            duplicate_nonzero=int(duplicates.effect_weight.astype(float).ne(0).sum()),
        )


if __name__ == "__main__":
    write(Path("results/recheck6.csv"), list(run()))
