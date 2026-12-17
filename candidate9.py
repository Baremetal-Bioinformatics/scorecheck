"""Check selected alternative rsIDs against direct RefSNP placements."""

from pathlib import Path
import json
import re
import subprocess
import time
from audit5 import write
from context9 import request
from expansion import read
from identity9 import spell, alternatives
from prsqc import digest
from ref8 import BASE

CACHE = Path("cache/v9/ref")


def records():
    for r in read("results/identity9.csv"):
        if r["declared"] != "1":
            continue
        for key in filter(None, r["candidates"].split("|")):
            if not re.fullmatch("rs[0-9]+", key):
                raise ValueError(key)
            path = CACHE / (key + ".json")
            if not path.exists():
                time.sleep(1)
                raw = subprocess.check_output(
                    ["curl", "-fsS", "--max-time", "45", "--retry", "3", BASE + key[2:]]
                )
                json.loads(raw)
                path.write_bytes(raw)
            rec = json.loads(path.read_text())
            if str(rec.get("refsnp_id")) != key[2:]:
                raise ValueError(key)
            x = int(r["position"])
            dna, _ = request("hg19", r["chrom"], x, "sequence")
            wanted = alternatives(dna, 100, r["pair"].split("/"))
            hits = set()
            for p in rec["primary_snapshot_data"]["placements_with_allele"]:
                if p["seq_id"].split(".")[0] != "NC_" + r["chrom"][3:].zfill(6):
                    continue
                if not any(
                    t["assembly_name"].startswith("GRCh37.")
                    for t in p["placement_annot"]["seq_id_traits_by_assembly"]
                ):
                    continue
                for a in p["alleles"]:
                    q = a["allele"]["spdi"]
                    ref, alt = q["deleted_sequence"], q["inserted_sequence"]
                    if spell(dna, q["position"] - x + 101, ref, alt) in wanted:
                        hits.add(len(alt) - len(ref))
            yield dict(
                row=r["row"],
                submitted=r["rsID"],
                candidate=key,
                possible=len(wanted),
                supported_length_changes="|".join(map(str, sorted(hits))),
                sha256=digest(path),
            )


if __name__ == "__main__":
    CACHE.mkdir(exist_ok=True, parents=True)
    write(Path("results/candidates9.csv"), list(records()))
