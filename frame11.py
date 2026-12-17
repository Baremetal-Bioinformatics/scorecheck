"""Freeze one new accession per previously represented publication."""

from hashlib import sha256
from pathlib import Path
from wave9 import frame
from expansion import read
from freeze10 import verify
from audit5 import write

LOCK = Path("results/frame11.csv")


def plan():
    rules = verify()
    inv, prior = frame()
    prior.update((r["id"], r) for r in read("results/wave9.csv"))
    pubs = {r["publication"] for r in prior.values()}
    groups = {}
    for i, r in inv.items():
        if (
            i not in prior
            and r["partition"] in ("development", "unassigned")
            and r["publication"] in pubs
            and 20000 < int(r["declared"]) <= 150000
            and r["weight"] == "beta"
            and r["interactions"] == "0"
        ):
            groups.setdefault(r["publication"], []).append(i)
    for pub, ids in sorted(groups.items()):
        i = min(ids, key=lambda s: (int(inv[s]["declared"]), s))
        yield dict(
            id=i,
            publication=pub,
            declared=inv[i]["declared"],
            eligible=len(ids),
            pool_sha256=sha256("\n".join(sorted(ids)).encode()).hexdigest(),
            rules=rules,
        )


if __name__ == "__main__":
    write(LOCK, list(plan()))
