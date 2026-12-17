"""Recount flagged pairs with the pandas C tokenizer and exact weight parsing."""

import gzip
from decimal import Decimal
from pathlib import Path
from audit5 import write
from expansion import read
from wave8 import paths
from prsqc import digest


def header(path):
    with gzip.open(path, "rt", encoding="utf-8-sig") as stream:
        for line in stream:
            if not line.startswith("#"):
                break
            if line.startswith("#variants_number="):
                return int(line.split("=")[1])
    raise ValueError(path)


def recheck(r):
    import pandas as pd

    a, b = paths(r)
    if digest(a) != r["original_sha256"] or digest(b) != r["GRCh37_sha256"]:
        raise ValueError(r["id"])

    def chunks(path):
        return pd.read_csv(
            path,
            sep="\t",
            comment="#",
            dtype=str,
            na_filter=False,
            chunksize=50000,
            engine="c",
        )

    n = changed = binary = sign = 0
    maximum = Decimal(0)
    with chunks(a) as original, chunks(b) as mapped:
        for x, y in zip(original, mapped, strict=True):
            n += len(x)
            left, right = x.pop("effect_weight"), y.pop("effect_weight")
            if set(x) != set(k for k in y if not k.startswith("hm_")) or not x.equals(
                y[list(x)]
            ):
                raise ValueError("Source fields differ " + r["id"])
            for s, t in zip(left, right, strict=True):
                if s == t:
                    continue
                u, v = Decimal(s), Decimal(t)
                if u == v:
                    continue
                changed += 1
                maximum = max(maximum, abs(u - v))
                binary += float(u) != float(v)
                sign += (u > 0) - (u < 0) != (v > 0) - (v < 0)
    if (n, n, changed, maximum, binary, sign) != tuple(
        Decimal(r[k] or "0")
        for k in "original_rows GRCh37_rows weight_changes max_abs_delta binary64_changes sign_changes".split()
    ):
        raise ValueError(r["id"])
    return dict(
        id=r["id"],
        header_original=header(a),
        header_mapped=header(b),
        rows_each=n,
        decimal_changes=changed,
        max_delta=maximum,
        binary64_changes=binary,
        sign_changes=sign,
    )


if __name__ == "__main__":
    records = read("results/wave8.csv")
    write(
        Path("results/recheck8.csv"),
        [recheck(r) for r in records if r["review"] == "yes"],
    )
