"""Development-only masking and collision tests on the pinned public lipid archive."""

import csv
from collections import Counter, defaultdict
from pathlib import Path
from matching import select, classify
from observatory import fixture, read_csv
from replay import reference


def hide_ids(ref):
    # Opaque keys preserve repeated positions. None entries were ineligible.
    return {f"pos:{j}": v for j, v in enumerate(ref.values()) if v}


def decoys(ref):
    """Rotate unique loci within unordered allele groups, with no fixed points."""
    groups = defaultdict(list)
    positions = Counter(v[0] for v in ref.values() if v)
    for rs, v in ref.items():
        if v and positions[v[0]] == 1:
            groups[tuple(sorted(v[1:3]))].append(rs)
    return {
        rs: ref[group[(j + 1) % len(group)]][0]
        for group in groups.values()
        if len(group) > 1
        for j, rs in enumerate(group)
    }


def challenge(rows, ref, truth):
    actual = {h[1]: h for h in truth}
    clean = [r for r in rows if r[0] in actual]
    if len(clean) != len(actual):
        raise ValueError("Non-unique truth labels")
    targets = decoys(ref)
    wrong = [[r[0], r[1], *targets[r[0]], *r[4:]] for r in clean if r[0] in targets]
    # Truth for intact mappings is indexed by the original position and marker.
    truth_by_pos = {ref[k][0]: h for k, h in actual.items()}
    if len(truth_by_pos) != len(actual):
        raise ValueError("Duplicate primary locus")
    for mask_ref in (False, True):
        current = hide_ids(ref) if mask_ref else ref
        for mask_score in (False, True):
            for mode, inputs in [("intact", clean), ("wrong_position", wrong)]:
                test = [["", "", *r[2:]] for r in inputs] if mask_score else inputs
                hits, _ = select(test, current, "coordinate")
                correct = 0
                if mode == "intact":
                    for h in hits:
                        pos = current[h[1]][0]
                        expected = truth_by_pos[pos]
                        restored = (h[0], expected[1] if mask_ref else h[1], *h[2:])
                        correct += restored == expected
                yield dict(
                    challenge=mode,
                    score_masked=int(mask_score),
                    reference_masked=int(mask_ref),
                    attempted=len(test),
                    correct=correct,
                    wrong=len(hits) - correct,
                    rejected=len(test) - len(hits),
                )


def natural(rows, ref):
    primary, _ = select(rows, ref, "primary")
    generic, _ = select(rows, ref, "generic")
    coord, excluded = select(rows, ref, "coordinate")
    # On matched loci both ID protocols deterministically map to the same rsID.
    known = {h[1] for h in generic}
    same = [h for h in coord if h[1] in known]
    out = {"id_conflicts": excluded["id_conflict"]}
    for label, hits in [
        ("primary", primary),
        ("generic", generic),
        ("matched_id", same),
        ("coordinate", coord),
    ]:
        n = len(hits)
        k = sum(h[4] for h in hits)
        out.update({label + "_n": n, label + "_inverse": k, label: classify(n, k)})
    return out, primary


def run(dest=Path("results")):
    records = []
    challenges = []
    with fixture() as z:
        refs = {t: reference(z, t, "13") for t in ["HDL", "LDL", "TC", "TG"]}
        for r in read_csv(z, "results"):
            if r["primary"] in ("excluded", "pending"):
                continue
            i = r["id"]
            ref = refs[r["trait"]]
            lines = z.read(f"lipid-audit/hits/{i}.tsv").decode().splitlines()
            rows = list(csv.reader(lines[1:], delimiter="\t"))
            stats, truth = natural(rows, ref)
            if stats["primary_n"] != int(r["primary_n"]) or stats[
                "primary_inverse"
            ] != int(r["primary_inverse"]):
                raise ValueError(i)
            info = {k: r[k] for k in ["id", "publication", "trait", "type"]}
            records.append({**info, **stats})
            challenges.extend({**info, **c} for c in challenge(rows, ref, truth))
    for name, data in [("coordinates", records), ("coordinates_masking", challenges)]:
        with (dest / (name + ".csv")).open("w") as f:
            w = csv.DictWriter(f, list(data[0]), lineterminator="\n")
            w.writeheader()
            w.writerows(data)


if __name__ == "__main__":
    run()
