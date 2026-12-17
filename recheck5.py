"""Recheck expansion flags independently of the primary TSV reader."""

from pathlib import Path

from adjudicate import review
from audit5 import write
from expansion import read


def recheck(row):
    # Fail on input drift or parser disagreements. Preserve differences for inspection.
    try:
        data = review(row)
    except (ValueError, KeyError, AttributeError) as exc:
        return dict(id=row["id"], status="investigate", detail=str(exc))
    return dict(
        id=row["id"],
        status="reparsed",
        detail=f"n={data[2]}, repeats={data[4]}, blank_allele={data[5]}, separator={data[6]}, {data[7]}",
    )


if __name__ == "__main__":
    cases = [
        recheck(r)
        for r in read("results/expansion.csv")
        if r["review"] == "yes" and r["comparison"] != "incomplete"
    ]
    write(Path("results/recheck5.csv"), cases)
    print([r for r in cases if r["status"] != "reparsed"])
