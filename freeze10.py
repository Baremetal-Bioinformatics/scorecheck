"""Check immutable detector sources and rerun the pre-existing development panel."""

from pathlib import Path
from hashlib import sha256
from expansion import read
from audit5 import write

LOCK = Path("results/rules10.csv")


def verify():
    for row in read(LOCK):
        if sha256(Path(row["path"]).read_bytes()).hexdigest() != row["sha256"]:
            raise ValueError("Frozen rule or input changed: " + row["path"])
    return sha256(LOCK.read_bytes()).hexdigest()


def replay():
    verify()
    from assembly7 import ROOT, alternate
    from buildcheck import inspect
    from loci6 import combined

    prev = combined()[1]
    for entry in read("results/assembly7.csv"):
        i = entry["id"]
        result = inspect(ROOT / f"{i}.GRCh37.gz", alternate(i))
        if (
            result["score"] != i
            or result["sha256_37"] != prev[i]["GRCh37_sha256"]
            or result["sha256_38"] != entry["sha256_38"]
        ):
            raise ValueError(i)
        out = {
            k: result[k]
            for k in ("call", "matches37", "matches38", "neither", "informative")
        }
        if any(str(v) != entry[k] for k, v in out.items()):
            raise ValueError(i)
        yield dict(id=i, **out, header_ok=result["count_matches_header"])


if __name__ == "__main__":
    print(verify(), flush=True)
    write(Path("results/replay10.csv"), list(replay()))
