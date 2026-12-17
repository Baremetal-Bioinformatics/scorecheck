"""Read only data from the pinned handoff. Compare the new engine to every archived test."""

import csv
import io
from decimal import Decimal as D

from matching import classify, select, valid_pair, windows
from observatory import fixture, read_csv


def reference(z, trait, year):
    ref = {}
    for line in z.read("lipid-audit/" + trait + year + ".tsv").decode().splitlines():
        rs, pos, a, b, v, p = line.split()
        if valid_pair(a, b):
            ref[rs] = (
                None if rs in ref else (tuple(pos[3:].split(":")), a, b, D(v), D(p))
            )
    return ref


def replay():
    with fixture() as z:
        refs = {
            (t, y): reference(z, t, y)
            for t in ("HDL", "LDL", "TG", "TC")
            for y in ("10", "13")
        }
        with z.open("lipid-audit/evidence.csv") as f:
            evidence = csv.reader(io.TextIOWrapper(f))
            next(evidence)
            processed = markers = 0
            for r in read_csv(z, "results"):
                i = r["id"]
                name = "lipid-audit/hits/" + i + ".tsv"
                if r["primary"] in ("pending", "excluded"):
                    if name in z.namelist():
                        raise ValueError(i)
                    continue
                processed += 1
                lines = z.read(name).decode().splitlines()
                if lines[0].split() != [r["observed"], r["sha256"]]:
                    raise ValueError(i)
                rows = list(csv.reader(lines[1:], delimiter="\t"))
                primary = []
                for tag in ("primary", "window", "older", "expanded"):
                    if tag == "window":
                        hits = windows(primary)
                    else:
                        hits, _ = select(
                            rows,
                            refs[r["trait"], "10" if tag == "older" else "13"],
                            tag,
                        )
                        if tag == "primary":
                            primary = hits
                        for p, rs, c, b, inv, exact, w, e, x in hits:
                            if next(evidence) != list(
                                map(str, [i, tag, rs, c, b, x, w, e, p, int(inv)])
                            ):
                                raise ValueError((i, tag, rs))
                            markers += 1
                    n = len(hits)
                    k = sum(h[4] for h in hits)
                    if [r[tag + s] for s in ("", "_n", "_inverse", "_exact_inv")] != [
                        classify(n, k),
                        str(n),
                        str(k),
                        str(sum(h[5] for h in hits)),
                    ]:
                        raise ValueError((i, tag))
            if next(evidence, None) is not None:
                raise ValueError("extra evidence")
            return processed, markers


if __name__ == "__main__":
    print(replay())
