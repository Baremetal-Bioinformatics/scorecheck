"""Bundle only aggregate audit results and public variant evidence into local HTML."""

import csv
import datetime
import hashlib
import json
import sys
import tempfile
from pathlib import Path


def prepare_report(row, blind=False):
    r = dict(row)
    raw = json.dumps(r, sort_keys=True, separators=(",", ":"), allow_nan=False)
    r["result_id"] = hashlib.sha256(raw.encode()).hexdigest()
    if blind and r.get("protocol", "").startswith("files/"):
        return dict(
            id=r["id"],
            publication=r["publication"],
            result_id=r["result_id"],
            trait="File pair",
            label="Review the two scoring files and the source publication.",
            primary="blinded",
            evidence=[],
            file_blind=True,
        )
    if blind:
        r = {
            k: r[k]
            for k in (
                "id",
                "publication",
                "label",
                "trait",
                "doi",
                "sha256",
                "result_id",
                "build",
            )
            if k in r
        }
        r.update(primary="blinded", evidence=[])
    return r


def bundle(rows, out, blind=False, *, local_pairs=False):
    rows = [prepare_report(r, blind) for r in rows]
    if local_pairs:
        if not blind or not all(r.get("file_blind") for r in rows):
            raise ValueError("Expected blinded file pairs")
        for r in rows:
            r["local_pairs"] = True
    if blind:
        rows.sort(key=lambda r: r["id"])
    s = Path(__file__).with_name("template.html").read_text()
    payload = json.dumps(rows, separators=(",", ":"), allow_nan=False).replace(
        "<", "\\u003c"
    )
    Path(out).write_text(
        s.replace(
            "@@DATE@@",
            datetime.datetime.now().astimezone().strftime("%d %b %Y · %H:%M %Z"),
        ).replace("@@DATA@@", payload)
    )


def lipid(path):
    base = Path(path)
    rows = [
        r
        for r in csv.DictReader(open(base / "results.csv"))
        if r["primary"] != "excluded"
    ]
    assert len(rows) == 369 and len(set(d["id"] for d in rows)) == 369
    by = {d["id"]: d for d in rows}
    for d in rows:
        d["protocol"] = "lipid/0.1"
        d["evidence"] = []
    for r in csv.DictReader(open(base / "evidence.csv")):
        if r["test"] == "primary":
            d = by[r["score"]]
            if len(d["evidence"]) < 40 or d["primary"] == "review":
                d["evidence"].append(r)
    return rows


def files(path):
    reports = []
    with open(path) as f:
        for row in csv.DictReader(f):
            state = (
                "pending"
                if row["comparison"] == "incomplete"
                else "review"
                if row["review"] == "yes"
                else "below"
            )
            reports.append(
                dict(
                    row,
                    protocol="files/0.3",
                    trait=row["comparison"].replace("_", " "),
                    label=row["original_checks"] + " " + row["GRCh37_checks"],
                    observed=row["original_rows"],
                    primary=state,
                )
            )
    return reports


if __name__ == "__main__":
    if sys.argv[1] in ("files", "blind-files"):
        blind = sys.argv[1] == "blind-files"
        reports = [r for path in sys.argv[2:] for r in files(path)]
        if not reports or len({r["id"] for r in reports}) != len(reports):
            raise ValueError("Supply distinct file pairs")
        bundle(reports, "FileBlind.html" if blind else "FileReview.html", blind)
        sys.exit(0)
    if sys.argv[1] == "snapshot":
        from observatory import fixture

        with tempfile.TemporaryDirectory() as tmp, fixture() as z:
            for name in ["results.csv", "evidence.csv"]:
                (Path(tmp) / name).write_bytes(z.read("lipid-audit/" + name))
            data = lipid(tmp)
        data.extend(json.loads(Path(p).read_text()) for p in sys.argv[2:])
    elif sys.argv[1] == "lipids":
        data = lipid(sys.argv[2])
    else:
        data = [json.loads(Path(p).read_text()) for p in sys.argv[2:]]
    blind = sys.argv[1] == "blind"
    bundle(data, "Blind.html" if blind else "Scorecheck.html", blind)
