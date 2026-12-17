"""New large pairs, using the frozen development inventory."""

from loci6 import combined
from catalog_scan import ROOT, acquire


def plan():
    inventory, prior = combined()
    seen = set()
    for r in sorted(inventory.values(), key=lambda x: (int(x["declared"]), x["id"])):
        if (
            r["partition"] not in ("development", "unassigned")
            or r["id"] in prior
            or r["publication"] in seen
            or not 1200000 < int(r["declared"]) <= 1450000
        ):
            continue
        seen.add(r["publication"])
        yield dict(r, rank=len(seen), sample="above_1200000")
        if len(seen) == 12:
            return
    raise ValueError("Sample changed")


if __name__ == "__main__":
    acquire(list(plan()), ROOT, timeout=200, batch=8)
