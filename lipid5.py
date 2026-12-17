"""Development-only allele and frequency checks for Zubair lipid scores."""

import csv
import gzip
from collections import Counter
from decimal import Decimal as D
from pathlib import Path
from statistics import median

from catalog_scan import ROOT
from matching import valid_pair
from observatory import fixture
from prsqc import digest, rows
from replay import reference

TRAITS = dict(HDL="PGS000825", LDL="PGS000824", TG="PGS000826", TC="PGS000831")


def inputs():
    with open("results/files.csv") as f:
        hashes = {r["id"]: r["GRCh37_sha256"] for r in csv.DictReader(f)}
    scores = {}
    for t, i in TRAITS.items():
        p = ROOT / f"{i}.GRCh37.gz"
        if digest(p) != hashes[i]:
            raise ValueError(i)
        records = list(rows(p, {}))
        keys = Counter(r["rsID"] for r in records)
        pos = Counter((r["hm_chr"], r["hm_pos"]) for r in records)
        scores[t] = {}
        for r in records:
            k = r["rsID"]
            loc = r["hm_chr"], r["hm_pos"]
            a = r["effect_allele"]
            b = r["hm_inferOtherAllele"]
            if k and keys[k] == 1 and pos[loc] == 1 and valid_pair(a, b):
                scores[t][k] = (
                    loc,
                    a,
                    b,
                    D(r["effect_weight"]),
                    D(r["allelefrequency_effect"]),
                )
    return scores


def lookup(loci):
    path = Path("cache/height.gz")
    with open("results/height.csv") as f:
        expected = next(csv.DictReader(f))["raw_reference_sha256"]
    if digest(path) != expected:
        raise ValueError("GCST90018959 drift")
    out = {}
    with gzip.open(path, "rt") as f:
        header = next(f).split()
        if (
            header[:5]
            != "chromosome base_pair_location effect_allele other_allele effect_allele_frequency".split()
        ):
            raise ValueError(header)
        for line in f:
            c, p, a, b, freq, _ = line.split("\t", 5)
            pos = c, p
            if pos not in loci:
                continue
            out[pos] = None if pos in out or freq == "NA" else (a, b, D(freq))
    return out


def align_freq(a, b, ref):
    if not ref or {a, b} != set(ref[:2]) or not valid_pair(a, b):
        return None
    x, y, v = ref
    if not 0 <= v <= 1:
        raise ValueError(v)
    return v if x == a else 1 - v


def analyze(scores, external):
    with fixture() as z:
        for t, data in scores.items():
            ref = reference(z, t, "13")
            strong = {}
            for rs, (pos, a, b, w, f) in data.items():
                if not ref.get(rs):
                    continue
                loc, x, y, beta, _ = ref[rs]
                if loc == pos and {x, y} == {a, b}:
                    strong[rs] = beta if a == x else -beta
            for scope, keys in [("all", data), ("strong", strong)]:
                distances = []
                matched = 0
                for rs in keys:
                    pos, a, b, w, f = data[rs]
                    aligned = align_freq(a, b, external.get(pos))
                    if aligned is None:
                        continue
                    matched += 1
                    if abs(aligned - D("0.5")) >= D("0.1"):
                        distances.append((abs(aligned - f), abs(1 - aligned - f)))
                yield (
                    t,
                    scope,
                    len(keys),
                    matched,
                    len(distances),
                    sum(x < y for x, y in distances),
                    sum(x > y for x, y in distances),
                    sum(x == y for x, y in distances),
                    *(
                        [str(median(v).quantize(D("0.0001"))) for v in zip(*distances)]
                        if distances
                        else ["", ""]
                    ),
                    sum(data[r][3] == v for r, v in strong.items())
                    if scope == "strong"
                    else "",
                    sum(data[r][3] == -v for r, v in strong.items())
                    if scope == "strong"
                    else "",
                )


def shared(scores):
    from itertools import combinations

    for t, u in combinations(scores, 2):
        a, b = scores[t], scores[u]
        keys = [
            k
            for k in a.keys() & b.keys()
            if a[k][0] == b[k][0] and set(a[k][1:3]) == set(b[k][1:3])
        ]
        yield (
            t,
            u,
            len(keys),
            sum(a[k][1] == b[k][1] for k in keys),
            sum(a[k][4] == b[k][4] for k in keys),
            sum(abs(a[k][4] + b[k][4] - 1) < D("0.000001") for k in keys),
        )


def save(name, cols, data):
    with Path("results/lipid5_" + name + ".csv").open("w") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(cols.split())
        w.writerows(data)


def johnson():
    from derivation import S1_SHA, TABLE_SHA, group_means

    base = Path("cache/v4")
    for name, sha in [("s1", S1_SHA), ("s4", TABLE_SHA)]:
        if digest(base / name) != sha:
            raise ValueError(name)
    with (base / "s1").open() as f:
        freq = {r["rs#"]: r for r in csv.DictReader(f)}
    with (base / "s4").open() as f:
        weights = list(csv.DictReader(f))
    for trait, group, published, a2, a1, _ in group_means():
        predicted = bound = D(0)
        for w in weights:
            if w["Trait"] != trait:
                continue
            r = freq[w["rs#"]]
            beta = D(w["A2_weight"])
            if r["A2"] != w["A1"]:
                beta = -beta
            f = D(r[group])
            predicted += 2 * beta * f
            bound += 2 * (abs(beta) * D(".0005") + (f + D(".0005")) * D(".00005"))
        bound += D(".0005")
        error = D(published) - predicted
        yield (
            trait,
            group,
            published,
            a2,
            a1,
            predicted,
            predicted - a1,
            error,
            bound,
            int(abs(error) > bound),
        )


def save_means():
    save(
        "means",
        "trait group published S4_A2 S4_A1 S1_recoded_A2 offset error rounding_bound outside_bound",
        johnson(),
    )


if __name__ == "__main__":
    save_means()
    scores = inputs()
    save(
        "shared",
        "first second usable same_allele same_freq complementary_freq",
        shared(scores),
    )
    ext = lookup({r[0] for s in scores.values() for r in s.values()})
    save(
        "frequency",
        "trait scope usable unique_match informative closer_printed closer_opposite ties median_printed median_opposite exact_same exact_inverse",
        analyze(scores, ext),
    )
