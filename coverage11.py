"""Post hoc description of input availability without changing the screen."""

from pathlib import Path
from audit5 import write
from expansion import read
from prsqc import digest, rows
from fetch11 import ROOT


def coverage():
    for r in read("results/challenge11.csv"):
        if (r["positions"], r["declared"]) != ("38", "37") or r["screen"] == "failed":
            continue
        paths = [ROOT / f"{r['id']}.{b}.gz" for b in (37, 38)]
        if any(digest(p) != r[f"sha256_{b}"] for p, b in zip(paths, (37, 38))):
            raise ValueError("Changed input")
        meta = {}
        ids = sum(bool(a.get("rsID")) for a in rows(paths[0], meta))
        yield dict(
            id=r["id"],
            terms=meta["variants_number"],
            source_id_present=ids,
            anchors=r["anchors"],
            informative=r["informative"],
            screen=r["screen"],
        )


if __name__ == "__main__":
    write(Path("results/coverage11.csv"), list(coverage()))
