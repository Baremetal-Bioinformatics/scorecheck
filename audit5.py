"""Reconcile three acquisition waves and prepare a blinded local review panel."""

import csv
from collections import Counter, defaultdict
from hashlib import sha256
from pathlib import Path

from build import bundle, files
from catalog_scan import INVENTORY, ROOT
from expansion import plan, read
from prsqc import digest

WAVES = ("files", "large", "expansion")
LIPIDS = {"PGS000060", "PGS000061", "PGS000062", "PGS000063", "PGS000825"}


def band(n):
    for upper in (100, 1000, 10000, 20000):
        if n <= upper:
            return str(upper)
    return "larger"


def write(path, rows):
    tmp = path.with_suffix(".part")
    with tmp.open("w") as f:
        w = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    tmp.replace(path)


def assemble():
    inventory = {r["id"]: r for r in read(INVENTORY)}
    reports = {}
    planned = {r["id"] for r in plan()}
    for wave in WAVES:
        cohort = files(f"results/{wave}.csv")
        if wave == "expansion" and {r["id"] for r in cohort} != planned:
            raise ValueError("Unexpected expansion")
        for r in cohort:
            i = r["id"]
            meta = inventory[i]
            if i in reports or meta["partition"].startswith("reserved"):
                raise ValueError(i)
            if any(meta[k] != r[k] for k in ("declared", "publication")):
                raise ValueError("Drift " + i)
            reports[i] = r
    return inventory, reports


def coverage(inventory, reports):
    for group in ("100", "1000", "10000", "20000", "larger", "total"):
        members = [
            i
            for i, m in inventory.items()
            if group == "total" or band(int(m["declared"])) == group
        ]
        reserved = [
            i for i in members if inventory[i]["partition"].startswith("reserved")
        ]
        selected = [i for i in members if i in reports]
        done = [
            i
            for i in selected
            if reports[i]["comparison"] not in ("incomplete", "malformed")
        ]
        yield dict(
            upper_bound=group,
            inventory=len(members),
            reserved=len(reserved),
            eligible=len(members) - len(reserved),
            unselected=len(members) - len(reserved) - len(selected),
            selected=len(selected),
            incomplete=len(selected) - len(done),
            compared=len(done),
            review=sum(reports[i]["review"] == "yes" for i in done),
            source_publications=len({inventory[i]["publication"] for i in done}),
            trait_ids=len({t for i in done for t in inventory[i]["traits"].split("|")}),
            inventory_declared=sum(int(inventory[i]["declared"]) for i in members),
            compared_declared=sum(int(inventory[i]["declared"]) for i in done),
            original_observed=sum(int(reports[i]["original_rows"]) for i in done),
            harmonized_observed=sum(int(reports[i]["GRCh37_rows"]) for i in done),
        )


def panel(reports):
    selected = {}
    bins = defaultdict(list)
    for i, r in reports.items():
        if r["comparison"] in ("incomplete", "malformed"):
            continue
        if i in LIPIDS:
            selected[i] = ("lipid", 1, 1)
        elif r["review"] == "yes":
            selected[i] = ("review", 1, 1)
        else:
            bins[band(int(r["declared"]))].append(i)
    for group, members in bins.items():
        for i in sorted(
            members, key=lambda i: sha256(("scorecheck-05" + i).encode()).digest()
        )[:12]:
            selected[i] = ("sample", min(12, len(members)), len(members))
    return [
        dict(
            id=i, band=band(int(reports[i]["declared"])), reason=reason, drawn=n, pool=d
        )
        for i, (reason, n, d) in sorted(selected.items())
    ]


def packet(reports, selected, dest):
    # Only public, verified files are copied. Keep sampling keys and reference outcomes outside.
    from shutil import copyfile

    dest.mkdir(exist_ok=True, parents=True, mode=0o700)
    dest.chmod(0o700)
    expected = {
        s["id"] + "." + k + ".gz" for s in selected for k in ("original", "GRCh37")
    }
    if {p.name for p in dest.glob("*.gz")} - expected:
        raise ValueError("Use a fresh review packet directory")
    rows = []
    hashes = []
    for s in selected:
        i = s["id"]
        r = reports[i]
        for k in ("original", "GRCh37"):
            src = ROOT / f"{i}.{k}.gz"
            if digest(src) != r[k + "_sha256"]:
                raise ValueError("Changed input " + i)
            copyfile(src, dest / src.name)
            hashes.append(r[k + "_sha256"] + "  " + src.name)
        rows.append(r)
    (dest / "SHA256SUMS").write_text("\n".join(hashes) + "\n")
    copyfile("REVIEW.md", dest / "REVIEW.md")
    bundle(rows, dest / "Review.html", True, local_pairs=True)


if __name__ == "__main__":
    inventory, reports = assemble()
    totals = list(coverage(inventory, reports))
    print(totals[-1])
    write(Path("results/coverage.csv"), totals)
    selected = panel(reports)
    print(Counter(x["reason"] for x in selected))
    private = Path("cache/coordinator05")
    private.mkdir(exist_ok=True, parents=True, mode=0o700)
    write(private / "panel_key.csv", selected)
    bundle(list(reports.values()), "FileReview.html")
    packet(reports, selected, Path("cache/review05"))
