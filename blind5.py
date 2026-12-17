import csv
import glob
import gzip
import math

ids = "000158 005322 000148 005307 000028 005164 002284 002285 002286 002287 000737 000777 004682 000021 004657 004662 003384 003389 000823 000814".split()


def read(i, kind):
    (path,) = glob.glob(f"cache/catalog/*/PGS{i}.{kind}.gz")
    with gzip.open(path, "rt", encoding="utf-8-sig") as f:
        meta = {}
        for line in f:
            if not line.startswith("#"):
                break
            key, _, val = line.strip("# \n").partition("=")
            meta[key] = val
        yield meta, line.strip().split("\t")
        yield from csv.reader(f, delimiter="\t", strict=True)


def inspect_pair(i):
    data = []
    for kind in ("original", "GRCh37"):
        reader = read(i, kind)
        meta, columns = next(reader)
        assert meta["pgs_id"] == "PGS" + i and len(set(columns)) == len(columns)
        if kind == "GRCh37":
            assert meta["HmPOS_build"] == kind
        rows = [dict(zip(columns, row, strict=True)) for row in reader]
        data.append((int(meta["variants_number"]), rows))
    (count, source), (target_count, target) = data
    assert count == target_count
    issues, maps, special = [], [], []
    if len(source) != count:
        issues.append(f"{len(source)} terms vs {count} declared")
    observed = {}
    for n, (x, y) in enumerate(zip(source, target, strict=True), 1):
        for k, v in x.items():
            if k in ("effect_weight", "allelefrequency_effect"):
                assert math.isfinite(float(v)) and float(v) == float(y[k])
            else:
                assert v.casefold() == y[k].casefold()
        name = x.get("rsID") or str(n)
        if any(x.get(k) == "TRUE" for k in ("is_haplotype", "is_diplotype")):
            special.append(n)
            continue
        for allele in ("effect_allele", "other_allele"):
            if allele in x and (not x[allele] or set(x[allele]) - set("ACGT")):
                issues.append(f"{name} row {n} {allele}={x[allele]!r}")
        for key, values in [
            ("id", (x.get("rsID"),)),
            ("source", (x.get("chr_name"), x.get("chr_position"))),
            ("target", (y["hm_chr"], y["hm_pos"])),
        ]:
            if not all(values):
                if key == "target":
                    maps.append(f"{name} absent")
                continue
            old = observed.setdefault((key, values), n)
            if old != n:
                reason = "identical rows" if source[old - 1] == x else "distinct rows"
                (maps if key == "target" else issues).append(
                    f"{key} {values} {reason} {old},{n}"
                )
    if special:
        issues.append(f"special model terms {special}")
    return (
        "PGS" + i,
        "review" if issues else "mapping" if maps else "clear",
        count,
        len(source),
        len(target),
        " | ".join(issues),
        " | ".join(maps),
    )


if __name__ == "__main__":
    with open("results/blind5.tsv", "w", newline="") as out:
        writer = csv.writer(
            out, quoting=csv.QUOTE_ALL, delimiter="\t", lineterminator="\n"
        )
        writer.writerow(
            [
                "id",
                "label",
                "declared",
                "original",
                "GRCh37",
                "source_notes",
                "mapping_notes",
            ]
        )
        writer.writerows(map(inspect_pair, ids))
