"""Exercise coordinate joins and abstentions by replacing source fields in memory."""

from assembly7 import panel, infer, call, alternate
from audit5 import write
from catalog_scan import ROOT
from pathlib import Path
from prsqc import rows, digest
from expansion import read


def imposed(pairs, mode):
    indices = {}
    left, right = [], []
    for r, s in pairs:
        key = r.get("rsID", "")
        slot = indices.setdefault(key, len(indices))
        source = r if mode == "37" or (mode == "mixed" and slot % 2 == 0) else s
        fields = dict(
            chr_name=source.get("hm_chr", ""), chr_position=source.get("hm_pos", "")
        )
        left.append(dict(r, **fields))
        right.append(dict(s, **fields))
    return infer(left, right)[1]


def controls():
    calls = {r["id"]: r for r in read("results/assembly7.csv")}
    for rec, group in panel():
        i = rec["id"]
        if int(rec["declared"]) > 20000 or calls[i]["call"] in (
            "missing",
            "incompatible",
        ):
            continue
        if (
            digest(ROOT / f"{i}.GRCh37.gz") != rec["GRCh37_sha256"]
            or digest(alternate(i)) != calls[i]["sha256_38"]
        ):
            raise ValueError("Input drift " + i)
        pairs = list(
            zip(rows(ROOT / f"{i}.GRCh37.gz", {}), rows(alternate(i), {}), strict=True)
        )
        for mode in ("37", "38", "mixed"):
            a, b, c = imposed(pairs, mode)
            yield dict(
                id=i,
                group=group,
                imposed=mode,
                n=sum([a, b, c]),
                matches37=a,
                matches38=b,
                neither=c,
                call=call(a, b, c),
            )


if __name__ == "__main__":
    write(Path("results/controls7.csv"), list(controls()))
