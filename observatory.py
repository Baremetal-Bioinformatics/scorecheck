"""Reconcile bulk metadata with the release ID list. Never fetch inside an audit."""

import argparse
import collections
import csv
import io
import re
import zipfile
from decimal import Decimal, InvalidOperation
from pathlib import Path

from prsqc import digest, rows

BASE = "https://ftp.ebi.ac.uk/pub/databases/spot/pgs/"
# Local-only pilot archive. It holds third-party extracts and is not distributed.
ARCHIVE = Path("cache/Scorecheck-kit.zip")
KIT = "22553069395000253557a2b30d1b37ca1909b241a680fb896b5beee695a3fe62"


def fixture():
    if not ARCHIVE.exists():
        raise FileNotFoundError(f"{ARCHIVE} is not distributed. See NOTICE.md.")
    if digest(ARCHIVE) != KIT:
        raise ValueError("Changed pilot archive")
    return zipfile.ZipFile(ARCHIVE)


def read_csv(z, name):
    with z.open("lipid-audit/" + name + ".csv") as f:
        return list(csv.DictReader(io.TextIOWrapper(f)))


def partitions():
    with fixture() as z:
        seen = {
            x["publication"]
            for x in read_csv(z, "results")
            if x["primary"] != "excluded"
        }
        candidates = read_csv(z, "next_inventory")
    return {r["score"]: (r["publication"], r["target"]) for r in candidates}, seen


def inspect_file(path, id, expected):
    meta = {}
    n = 0
    issues = collections.Counter()
    for r in rows(path, meta):
        n += 1
        if None in r or None in r.values():
            issues["width"] += 1
        if not r.get("effect_allele"):
            issues["allele_missing"] += 1
        if not r.get("effect_weight"):
            issues["weight_unavailable"] += 1
        else:
            try:
                if not Decimal(r["effect_weight"]).is_finite():
                    issues["nonfinite"] += 1
            except InvalidOperation:
                issues["invalid_weight"] += 1
    if not n or n != expected or str(n) != meta.get("variants_number"):
        issues["row_count"] += 1
    if id != meta.get("pgs_id"):
        issues["identity"] += 1
    if meta.get("HmPOS_build") != "GRCh37":
        issues["build"] += 1
    return n, "|".join(
        f"{k}={v}" for k, v in sorted(issues.items())
    ) or "basic_checks_clear"


def census(cache, out):
    candidates, seen = partitions()
    reserved = {pub for pub, _ in candidates.values()} - seen
    ids = (cache / "ids.txt").read_text().splitlines()
    with (cache / "scores.csv").open() as f:
        records = list(csv.DictReader(f))
    byid = {r["Polygenic Score (PGS) ID"]: r for r in records}
    if len(byid) != len(records) or len(ids) != len(byid) or set(ids) != set(byid):
        raise ValueError("Release IDs disagree")
    if candidates.keys() - byid.keys():
        raise ValueError("Reconcile removed candidate scores")
    out.mkdir(exist_ok=True, parents=True)
    staging = out / "inventory.csv.part"
    with staging.open("w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(
            "id publication traits declared weight interactions release target partition metadata_flags observed file_check file_sha256".split()
        )
        for i in sorted(ids):
            if not re.fullmatch("PGS[0-9]{6}", i):
                raise ValueError(i)
            r = byid[i]
            pub = r["PGS Publication (PGP) ID"]
            traits = r["Mapped Trait(s) (EFO ID)"]
            n = int(r["Number of Variants"])
            interaction = int(r["Number of Interaction Terms"])
            weight = r["Type of Variant Weight"]
            original, target = candidates.get(i, (pub, ""))
            if original != pub:
                raise ValueError("Publication changed " + i)
            group = (
                "development"
                if pub in seen
                else "reserved"
                if target
                else "reserved_relative"
                if pub in reserved
                else "unassigned"
            )
            flags = []
            if not pub or not traits or n <= 0 or interaction < 0:
                flags.append("metadata_incomplete")
            if interaction or weight != "beta":
                flags.append("model_review")
            if r["FTP link"] != BASE + f"scores/{i}/ScoringFiles/{i}.txt.gz":
                flags.append("source_url")
            if target and r["Reported Trait"] in ("Thinness", "Early life body size"):
                flags.append("endpoint_review")
            path = cache / (i + ".37.gz")
            detail = ("", "unfetched", "")
            if path.exists():
                try:
                    detail = (*inspect_file(path, i, n), digest(path))
                except (ValueError, OSError, EOFError, csv.Error):
                    detail = ("", "unreadable", digest(path))
            w.writerow(
                [
                    i,
                    pub,
                    traits,
                    n,
                    weight,
                    interaction,
                    r["Release Date"],
                    target,
                    group,
                    "|".join(flags),
                    *detail,
                ]
            )
    staging.replace(out / "inventory.csv")
    with (out / "inputs.sha256").open("w") as f:
        for name in ["scores.csv", "ids.txt"]:
            print(digest(cache / name), name, sep="  ", file=f)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--cache", type=Path, default=Path("cache"))
    ap.add_argument("--out", type=Path, default=Path("results"))
    args = ap.parse_args()
    census(args.cache, args.out)
