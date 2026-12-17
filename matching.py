"""Shared sign and allele checks. Candidate selection is protocol-specific."""

from collections import Counter
from decimal import Decimal as D


def classify(n, k):
    return "sparse" if n < 10 else "review" if 10 * k >= 9 * n else "below"


def valid_pair(a, b):
    pair = {a, b}
    return (
        len(pair) == 2 and pair <= set("ACGT") and pair not in [{"A", "T"}, {"C", "G"}]
    )


def align(a, b, v, x, y, direction):
    if not valid_pair(a, b) or {a, b} != {x, y}:
        return None
    return v if (a == x) == (direction == "higher") else -v


def select(rows, ref, policy, direction="higher"):
    """Rows are eight fields in frozen candidate order. Return hits and exclusions."""
    if policy not in ("primary", "older", "expanded", "generic", "coordinate"):
        raise ValueError(policy)
    if direction not in ("higher", "lower"):
        raise ValueError(direction)
    ids = Counter(r[0] or r[1] for r in rows)
    coords = Counter((r[2], r[3]) for r in rows)
    bypos = {}
    if policy in ("expanded", "coordinate"):
        for k, v in ref.items():
            if v:
                loc = v[0]
                bypos[loc] = None if loc in bypos and policy == "coordinate" else k
    counts = Counter()
    hits = []
    for orig, hm, c, p, x, y, infer, w in rows:
        rs = orig or hm
        pos = (c, p)
        if policy == "coordinate":
            mapped = bypos.get(pos)
            if rs and ids[rs] > 1:
                counts["duplicate"] += 1
                continue
            if (
                rs
                and mapped
                and rs != mapped
                and (not mapped.startswith("pos:") or rs in ref)
            ):
                counts["id_conflict"] += 1
                continue
            rs = mapped
        if policy == "expanded" and not rs:
            rs = bypos.get(pos)
        if not rs or rs not in ref or (policy in ("primary", "older") and not orig):
            counts["no_strong_id"] += 1
            continue
        if not ref[rs] or ids[rs] > 1 or (policy != "generic" and coords[pos] > 1):
            counts["duplicate"] += 1
            continue
        loc, a, b, v, pval = ref[rs]
        if (
            not c.isdigit()
            or not 1 <= int(c) <= 22
            or not p.isdigit()
            or int(p) < 1
            or (policy != "older" and pos != loc)
        ):
            counts["position"] += 1
            continue
        e = align(a, b, v, x, y or infer, direction)
        if e is None:
            counts["alleles"] += 1
            continue
        weight = D(w)
        if not weight.is_finite():
            raise ValueError("Nonfinite coefficient")
        if not weight:
            counts["zero"] += 1
            continue
        hits.append(
            (
                pval,
                rs,
                c,
                (int(p) - 1) // 1000000,
                weight.is_signed() != e.is_signed(),
                weight == -e,
                weight,
                e,
                x,
            )
        )
    return sorted(hits), counts


def windows(hits):
    bins = {}
    for h in hits:
        bins.setdefault(h[2:4], h)
    return list(bins.values())
