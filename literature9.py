"""Targeted extension of the initial prior-art searches."""

from literature8 import search


from pathlib import Path
from audit5 import write
from expansion import read

C = '(TITLE_ABS:"polygenic score" OR TITLE_ABS:"polygenic scores" OR TITLE_ABS:"polygenic risk score" OR TITLE_ABS:"polygenic risk scores") AND (TITLE_ABS:"analytic validity" OR TITLE_ABS:"analytical validity" OR TITLE_ABS:"strand flips" OR TITLE_ABS:"scoring files" OR TITLE_ABS:"variant matching" OR TITLE_ABS:"genome build" OR TITLE_ABS:"allele alignment") AND FIRST_PDATE:[2000-01-01 TO 2026-12-14]'

ADDITIONS = {
    "MED/43156803": ("retain", "provenance in clinical data models"),
    "MED/42632923": ("retain", "lipid score harmonization"),
    "PPR/PPR1262695": ("link", "MED/42632923"),
    "MED/42026678": ("retain", "analytic validity and missingness"),
    "MED/42514439": ("exclude", "cardiology intervention review"),
    "MED/41594172": ("exclude", "general predictive biomarkers"),
    "PPR/PPR1132943": ("link", "MED/41594172"),
}


def combined():
    data = {r["accession"]: r for r in read("results/prior8.csv")}
    new = set()
    for r in search(C, "scope9"):
        k = r["accession"]
        if k in data:
            if r["doi"] != data[k]["doi"]:
                raise ValueError(k)
            data[k]["query"] += "C"
        else:
            decision, reason = ADDITIONS[k]
            data[k] = dict(**r, query="C", decision=decision, reason=reason)
            new.add(k)
    if new != set(ADDITIONS):
        raise ValueError("Re-screen changed record set")
    return list(data.values())


if __name__ == "__main__":
    write(Path("results/prior9.csv"), combined())
