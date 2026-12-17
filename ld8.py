"""Frequency and distance sensitivity, with synthetic haplotypes only."""

from pathlib import Path
from collections import Counter
import json
import math
from audit5 import write
from prsqc import digest
from ref8 import targets, DR, CACHE
from impact7 import top

N = 10000
SEED = 20261215


def frequencies():
    # Use folded aggregate counts as a template, never infer strand from frequency.
    seen = set()
    for i, r in targets():
        if i != DR or r["rsID"] in seen:
            continue
        key = r["rsID"]
        seen.add(key)
        path = CACHE / (key + ".json")
        rec = json.loads(path.read_text())
        if key != "rs" + str(rec["refsnp_id"]):
            raise ValueError(key)
        data = [
            x
            for a in rec["primary_snapshot_data"]["allele_annotations"]
            for x in a.get("frequency", [])
            if x["study_name"] == "1000Genomes"
        ]
        if (
            len(data) < 2
            or any(x["total_count"] != 5008 for x in data)
            or sum(x["allele_count"] for x in data) != 5008
        ):
            raise ValueError(key)
        yield dict(
            rsID=key,
            alleles=len(data),
            nonmajor=5008 - max(x["allele_count"] for x in data),
            total=5008,
            sha256=digest(path),
        )


def panel():
    counts = Counter(r["rsID"] for i, r in targets() if i == DR)
    if sorted(counts.values()) != [1] * 28 + [2]:
        raise ValueError("Changed panel")
    unique = {r["rsID"]: r for i, r in targets() if i == DR}
    return sorted(unique.values(), key=lambda r: (int(r["hm_chr"]), int(r["hm_pos"])))


def covariance(p, sign, sites, length):
    import numpy as np

    result = np.diag(2 * p * (1 - p))
    for j, (c, x) in enumerate(sites):
        for k, (d, y) in enumerate(sites[:j]):
            if c != d or not length:
                continue
            joint = min(p[j], p[k]) if sign[j] == sign[k] else max(0, p[j] + p[k] - 1)
            result[j, k] = result[k, j] = (
                2 * math.exp(-abs(x - y) / length) * (joint - p[j] * p[k])
            )
    return result


def dosages(rng, p, sign, sites, length, n):
    import numpy as np

    result = np.empty((n, len(p)), dtype=np.int8)
    last = None
    for j, (c, x) in enumerate(sites):
        u = rng.random((n, 2))
        if j and length and c == sites[j - 1][0]:
            reuse = rng.random((n, 2)) < math.exp(-(x - sites[j - 1][1]) / length)
            u[reuse] = last[reuse]
        last = u
        result[:, j] = ((u if sign[j] > 0 else 1 - u) < p[j]).sum(axis=1)
    return result


def simulate(freq):
    import numpy as np

    records = panel()
    w = np.array([float(r["effect_weight"]) for r in records])
    index = next(j for j, r in enumerate(records) if r["rsID"] == "rs115523882")
    sites = [(r["hm_chr"], int(r["hm_pos"])) for r in records]
    alt = w.copy()
    alt[index] *= 2
    iw, ia = [np.rint(v * 1000).astype(np.int64) for v in (w, alt)]
    if not np.array_equal(iw / 1000, w):
        raise ValueError("Weight precision changed")
    for template in ("constant", "folded", "reverse_affected"):
        p = np.array([freq[r["rsID"]] for r in records])
        if template == "constant":
            p.fill(0.25)
        if template == "reverse_affected":
            p[index] = 1 - p[index]
        for phase, length in [
            ("independent", 0),
            ("aligned", 10000),
            ("aligned", 100000),
            ("alternating", 100000),
        ]:
            sign = np.ones(len(p))
            if phase == "alternating":
                sign[1::2] = -1
            cov = covariance(p, sign, sites, length)
            variance = w @ cov @ w
            rms = math.sqrt((alt - w) @ cov @ (alt - w) / variance)
            rho = w @ cov @ alt / math.sqrt(variance * (alt @ cov @ alt))
            for repeat in range(5):
                rng = np.random.default_rng([SEED, repeat])
                raw = dosages(rng, p, sign, sites, length, N)
                g = raw - 2 * p
                x, y = (g * w).sum(axis=1), (g * alt).sum(axis=1)
                yield dict(
                    template=template,
                    phase=phase,
                    length_bp=length,
                    repeat=repeat,
                    draws=N,
                    p_affected=round(float(p[index]), 8),
                    expected_rms=round(rms, 8),
                    rms=round(float(np.sqrt(np.mean((y - x) ** 2) / variance)), 8),
                    expected_corr=round(float(rho), 8),
                    corr=round(float(np.corrcoef(x, y)[0, 1]), 8),
                    exits=len(top(raw @ iw) - top(raw @ ia)),
                )


if __name__ == "__main__":
    data = list(frequencies())
    write(Path("results/frequencies8.csv"), data)
    write(
        Path("results/ld8.csv"),
        list(simulate({r["rsID"]: r["nonmajor"] / r["total"] for r in data})),
    )
