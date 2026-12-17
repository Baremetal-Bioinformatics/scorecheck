"""Post hoc specificity diagnostics, no external ground truth."""

from context9 import CACHE, request
from identity9 import matches, alternatives
from expansion import read
from audit5 import write
from pathlib import Path
import subprocess


def controls():
    return [
        r
        for r in read("results/ref8.csv")
        if r["id"] == "PGS004912" and r["allele_check"] == "compatible"
    ]


def inspect(r):
    chrom, pos = r["source"].split(":")
    build = {"GRCh37": "hg19", "GRCh38": "hg38"}[r["vote"]]
    x = int(pos)
    seq, a = request(build, "chr" + chrom, x, "sequence")
    track, b = request(build, "chr" + chrom, x, "track")
    records = [
        (k, start - x + 101, end - x + 101, ref, alts)
        for k, start, end, ref, alts in track
    ]
    pair = r["reported_pair"].split("/")
    ids = matches(seq, 100, pair, records)
    return dict(
        rsID=r["rsID"],
        build=build,
        anchored=int(bool(alternatives(seq, 100, pair))),
        present=int(any(t[0] == r["rsID"] for t in records)),
        submitted_match=int(r["rsID"] in ids),
        other_matches=len(ids - {r["rsID"]}),
        seq_sha256=a,
        track_sha256=b,
    )


def shifted():
    for r in read("results/identity9.csv"):
        if r["declared"] != "1":
            continue
        x = int(r["position"])
        seq, _ = request("hg19", r["chrom"], x, "sequence")
        track, _ = request("hg19", r["chrom"], x, "track")
        records = [
            (k, start - x + 101, end - x + 101, ref, alts)
            for k, start, end, ref, alts in track
        ]
        pair = r["pair"].split("/")
        for delta in (-50, -25, -10, -1, 0, 1, 10, 25, 50):
            ids = matches(seq, 100 + delta, pair, records)
            yield dict(
                rsID=r["rsID"],
                offset=delta,
                anchored=int(bool(alternatives(seq, 100 + delta, pair))),
                matches=len(ids),
                same_candidate=int(r["candidates"] in ids),
            )


if __name__ == "__main__":
    CACHE.mkdir(exist_ok=True, parents=True)
    write(Path("results/shifted9.csv"), list(shifted()))
    rows = []
    for r in controls():
        try:
            rows.append(inspect(r))
        except subprocess.CalledProcessError:
            print("retry", r["rsID"], flush=True)
        else:
            print("ok", r["rsID"], flush=True)
    if len(rows) != len(controls()):
        raise SystemExit("Retry remaining controls")
    write(Path("results/controls9.csv"), rows)
