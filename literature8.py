"""Reproduce a bounded bibliographic search. Keep screening decisions separate."""

from pathlib import Path
from urllib.parse import urlencode
import json
import subprocess
from audit5 import write

QUERY = '(TITLE_ABS:"polygenic score" OR TITLE_ABS:"polygenic risk score") AND (TITLE_ABS:"scoring files" OR TITLE_ABS:"scoring file" OR TITLE_ABS:"PGS Catalog Calculator" OR TITLE_ABS:"allele harmonization" OR TITLE_ABS:"allele harmonisation" OR TITLE_ABS:"misspecifications" OR TITLE_ABS:"PRS quality control") AND FIRST_PDATE:[2000-01-01 TO 2026-12-14]'

SECOND = '(TITLE:"polygenic score" OR TITLE:"polygenic scores" OR TITLE:"polygenic risk score" OR TITLE:"polygenic risk scores") AND (TITLE:"quality control" OR TITLE:"pipeline" OR TITLE_ABS:"pgsc_calc" OR TITLE:"reporting standards" OR TITLE_ABS:"score harmonization" OR TITLE_ABS:"scoring errors" OR TITLE_ABS:"allele flips" OR TITLE:"reproducibility") AND FIRST_PDATE:[2000-01-01 TO 2026-12-14]'


def search(query=QUERY, name="literature"):
    cache = Path("cache/v8")
    cache.mkdir(exist_ok=True, parents=True)
    p = cache / (name + ".json")
    if not p.exists():
        u = "https://www.ebi.ac.uk/europepmc/webservices/rest/search?" + urlencode(
            dict(query=query, format="json", resultType="core", pageSize=100)
        )
        subprocess.run(
            ["curl", "-fsSL", "--max-time", "60", u, "-o", str(p)], check=True
        )
    data = json.loads(p.read_text())
    hits = data["resultList"]["result"]
    if len(hits) != data["hitCount"]:
        raise ValueError(data["hitCount"])
    for r in hits:
        yield dict(
            accession=r["source"] + "/" + r["id"],
            year=r.get("pubYear", ""),
            doi=r.get("doi", ""),
            title=r["title"].strip(),
        )


# Single-pass title/abstract decisions. Stop if the record set drifts.
SCREEN = {
    "C8351": "exclude training",
    "PPR859861": "retain catalog methods",
    "PPR1280816": "exclude confounding application",
    "36105883": "retain summary statistics QC",
    "PPR304535": "link MED/36105883",
    "34270693": "retain file access",
    "PPR286509": "link MED/34270693",
    "PPR1333589": "retain scoring parity",
    "PPR1300439": "retain curation pipeline",
    "PPR1240313": "exclude association study",
    "42272542": "retain phenome pipeline",
    "41068909": "retain multi-tool computation",
    "PPR1080893": "link MED/42272542",
    "39959831": "retain genotype QC",
    "37223852": "retain reporting implementation",
    "PPR654512": "retain GWAS pipeline",
    "33692554": "retain reporting standards",
    "PPR159991": "link MED/33692554",
    "33538426": "retain reporting commentary",
    "33692568": "retain catalog infrastructure",
    "PPR166646": "link MED/33692568",
}


def screen():
    found = {}
    for label, hits in [("A", search()), ("B", search(SECOND, "second"))]:
        for record in hits:
            key = record["accession"].split("/")[1]
            decision, reason = SCREEN[key].split(" ", 1)
            result = found.setdefault(
                key, dict(**record, query="", decision=decision, reason=reason)
            )
            if result["doi"] != record["doi"]:
                raise ValueError(key)
            result["query"] += label
    if found.keys() != SCREEN.keys():
        raise ValueError("Rescreen changed record set")
    return list(found.values())


if __name__ == "__main__":
    write(Path("results/prior8.csv"), screen())
