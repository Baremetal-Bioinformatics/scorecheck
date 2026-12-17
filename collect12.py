"""Collect only confirmed pipeline completions or specific documented stops."""

import csv
import gzip
from decimal import Decimal
from pathlib import Path
from pipeline12 import ROOT
from audit5 import write
from expansion import read
from compare10 import SAMPLES


def result(r):
    d = ROOT / (r["case"] + "." + r["side"])
    log = (d / "run.log").read_text()
    code = int((d / "exit").read_text())
    base = dict(case=r["case"], side=r["side"], exit_code=code)
    if code:
        if "ZeroMatchesError" in log:
            status = "no_match"
        elif "int_parsing" in log and "input_value='2e4'" in log:
            status = "coordinate"
        else:
            raise ValueError(d)
        return dict(
            base,
            status=status,
            matched="",
            excluded="",
            unmatched="",
            sum_vector="",
            vs_plink="unscored",
        )
    if "Pipeline completed successfully" not in log:
        raise ValueError(d)
    (path,) = (d / "work").glob("*/*/aggregated_scores.txt.gz")
    with gzip.open(path, "rt") as f:
        table = list(csv.DictReader(f, delimiter="\t"))
    summary = read(d / "out/Demo/match/Demo_summary.csv")
    counts = {
        k: sum(int(a["count"]) for a in summary if a["match_status"] == k)
        for k in ("matched", "excluded", "unmatched")
    }
    if (
        sum(counts.values()) != int(r["terms"])
        or sorted(x["IID"] for x in table) != SAMPLES
        or any(
            x["PGS"] != "DEMO"
            or x["sampleset"] != "Demo"
            or int(x["DENOM"]) != 2 * counts["matched"]
            for x in table
        )
    ):
        raise ValueError(d)
    v = "|".join(str(Decimal(x["SUM"])) for x in sorted(table, key=lambda x: x["IID"]))
    return dict(
        base,
        status="scored",
        **counts,
        sum_vector=v,
        vs_plink=("same" if v == r["sum_vector"] else "different")
        if r["sum_vector"]
        else "plink_stopped",
    )


if __name__ == "__main__":
    write(
        Path("results/pipeline12.csv"),
        [result(r) for r in read("results/comparison10.csv")],
    )
