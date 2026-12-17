"""Offline direction QC for additive PGS Catalog scores. Standard library only."""

import argparse
import collections
import csv
import gzip
import hashlib
import json
from decimal import Decimal as D
from pathlib import Path

from matching import classify, select, windows


def digest(p):
    with open(p, "rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def rows(path, meta):
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rt", encoding="utf-8-sig") as f:

        def lines():
            for line in f:
                if line.startswith("#"):
                    k, _, v = line.strip().lstrip("#").partition("=")
                    meta[k] = v
                elif line.strip():
                    yield line

        reader = csv.DictReader(lines(), delimiter="\t")
        if reader.fieldnames and len(reader.fieldnames) != len(set(reader.fieldnames)):
            raise ValueError("Duplicate header")
        yield from reader


def audit(
    score,
    reference,
    trait,
    build,
    direction="higher",
    policy="generic",
    confirm_nr=False,
):
    if direction not in ("higher", "lower"):
        raise ValueError("Unknown direction")
    meta = {}
    ref = {}
    if policy not in ("generic", "primary", "coordinate"):
        raise ValueError(policy)
    dupes = set()
    coords = set()
    seenpos = {}
    for r in rows(reference, {}):
        if r["trait"] != trait or r["build"] != build:
            raise ValueError("Reference trait/build mismatch")
        p = D(r["p"])
        v = D(r["beta"])
        if not p.is_finite() or not 0 <= p <= 1 or not v.is_finite():
            raise ValueError("Invalid reference")
        if p > D("5e-8") or not v:
            continue
        key = r["rsID"]
        if not key:
            raise ValueError("Reference needs stable marker keys")
        pos = (r["chr"], int(r["pos"]))
        if key in ref:
            dupes.add(key)
        if pos in coords:
            dupes.update((seenpos[pos], key))
        coords.add(pos)
        seenpos[pos] = key
        ref[key] = ((pos[0], str(pos[1])), r["effect_allele"], r["other_allele"], v, p)
    if not ref:
        raise ValueError("No strong reference markers")
    counts = collections.Counter()
    candidates = []
    for key in dupes:
        ref[key] = None
    observed = 0
    for r in rows(score, meta):
        observed += 1
        if None in r or None in r.values():
            raise ValueError("Malformed score row")
        if not {"effect_allele", "effect_weight"} <= r.keys():
            raise ValueError("Missing required score columns")
        if not D(r["effect_weight"]).is_finite():
            raise ValueError("Nonfinite coefficient")
        if any(
            r.get(k, "").lower() not in ("", "0", "false")
            for k in (
                "is_dominant",
                "is_recessive",
                "is_interaction",
                "is_haplotype",
                "is_diplotype",
            )
        ) or any(k.startswith("dosage_") for k in r):
            raise ValueError("Unsupported scoring model")
        orig = r.get("rsID", "")
        hm = r.get("hm_rsID", "")
        c, p = (
            ("hm_chr", "hm_pos")
            if "HmPOS_build" in meta
            else ("chr_name", "chr_position")
        )
        if c not in r or p not in r:
            raise ValueError("Missing coordinates for selected build")
        if policy == "generic" and (orig or hm) not in ref:
            counts["no_strong_id"] += 1
            continue
        candidates.append(
            (
                orig,
                hm,
                r[c],
                r[p],
                r["effect_allele"],
                r.get("other_allele", ""),
                r.get("hm_inferOtherAllele", ""),
                r["effect_weight"],
            )
        )
    if not observed:
        raise ValueError("Empty score")
    if meta.get("HmPOS_build", meta.get("genome_build")) != build:
        raise ValueError("Missing or incompatible score build")
    if meta.get("weight_type", "").lower() not in ("beta", "nr"):
        raise ValueError("Require signed additive weights")
    if meta["weight_type"].lower() == "nr" and not confirm_nr:
        raise ValueError("Confirm signed additive NR weights explicitly")
    matches, excluded = select(candidates, ref, policy, direction)
    counts.update(excluded)
    bins = windows(matches)
    hits = []
    for p, rs, c, bin, inverse, exact, w, e, x in matches:
        hits.append(
            dict(
                rsID=rs,
                chr=c,
                bin=bin,
                allele=x,
                weight=str(w),
                aligned_beta=str(e),
                P=str(p),
                inverse=int(inverse),
            )
        )
    n = len(hits)
    k = sum(h["inverse"] for h in hits)
    assert n + sum(counts.values()) == observed
    return dict(
        schema="scorecheck/0.2",
        protocol="direction/0.2/" + policy,
        weight_type=meta["weight_type"],
        primary_exact_inv=sum(h[5] for h in matches),
        trait=trait,
        id=meta.get("pgs_id", Path(score).name),
        label=meta.get("trait_reported", trait),
        publication=meta.get("pgp_id", ""),
        direction=direction,
        build=build,
        reference_sha256=digest(reference),
        sha256=digest(score),
        observed=observed,
        declared=int(meta.get("variants_number", observed)),
        primary=classify(n, k),
        primary_n=n,
        primary_inverse=k,
        window=classify(len(bins), sum(h[4] for h in bins)),
        window_n=len(bins),
        window_inverse=sum(h[4] for h in bins),
        exclusions=counts,
        evidence=hits,
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    for key in ["score", "reference", "trait", "build"]:
        ap.add_argument(key)
    ap.add_argument("--direction", choices=["higher", "lower"], required=True)
    ap.add_argument(
        "--policy", choices=["primary", "generic", "coordinate"], default="generic"
    )
    ap.add_argument("--confirm-nr", action="store_true")
    print(json.dumps(audit(**vars(ap.parse_args())), indent=2))
