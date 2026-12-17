"""Counterfactual additive scoring using simulated, independent dosages only."""

from collections import Counter
from math import sqrt, fsum
from pathlib import Path
from audit5 import write
from loci6 import combined
from catalog_scan import ROOT
from prsqc import digest, rows

DUP = ["PGS000862", "PGS000177", "PGS000178", "PGS000181", "PGS002746"]
LOC = ["PGS003850", "PGS000340", "PGS003403"]
N = 10000
SEED = 20261214


def weights(i, report):
    path = ROOT / f"{i}.GRCh37.gz"
    if digest(path) != report["GRCh37_sha256"]:
        raise ValueError(i)
    fixed = []
    altered = []
    if i in DUP:
        counts = Counter()
        for r in rows(path, {}):
            values = tuple(v for k, v in r.items() if not k.startswith("hm_"))
            counts[(float(r["effect_weight"]), values)] += 1
        for (w, _), n in counts.items():
            if n == 1:
                fixed.append(w)
            elif n == 2:
                altered.append(w)
            else:
                raise ValueError("Unexpected multiplicity")
    else:
        for r in rows(path, {}):
            if (r["hm_rsID"] and r["rsID"] != r["hm_rsID"]) or not r["hm_pos"]:
                raise ValueError(i)
            same = (r["chr_name"], r["chr_position"]) == (r["hm_chr"], r["hm_pos"])
            (fixed if same else altered).append(float(r["effect_weight"]))
    return fixed, altered


def theory(q, mode):
    if mode == "double":
        return sqrt(q), (1 + q) / sqrt(1 + 3 * q)
    if mode == "drop":
        return sqrt(q), sqrt(1 - q) if q < 1 else None
    if mode == "replace":
        return sqrt(2 * q), 1 - q
    raise ValueError(mode)


def top(x):
    import numpy as np

    return set(np.argsort(-x, kind="stable")[: len(x) // 10])


def experiment(i, fixed, altered, p):
    import numpy as np

    rng = np.random.default_rng([SEED, int(i[3:]), round(100 * p)])
    vf = fsum(w * w for w in fixed)
    va = fsum(w * w for w in altered)
    var = 2 * p * (1 - p)
    scale = sqrt((va + vf) * var)

    def score(ws):
        if not ws:
            return np.zeros(N)
        if len(ws) > 10000:
            return rng.normal(0, sqrt(vf * var), N)
        return ((rng.binomial(2, p, (N, len(ws))) - 2 * p) * ws).sum(axis=1)

    base = score(fixed)
    delta = score(altered)
    x = (base + delta) / scale
    for mode in ["double"] if i in DUP else ["drop", "replace"]:
        y = {
            "double": lambda: base + 2 * delta,
            "drop": lambda: base,
            "replace": lambda: base + score(altered),
        }[mode]() / scale
        q = va / (va + vf)
        rms, rho = theory(q, mode)
        corr = float(np.corrcoef(x, y)[0, 1]) if rho is not None else None
        yield dict(
            id=i,
            mode=mode,
            p=p,
            draws=N,
            affected=len(altered),
            terms=len(fixed) + len(altered),
            variance_share=round(q, 9),
            expected_rms=round(rms, 9),
            observed_rms=round(float(np.mean((y - x) ** 2) ** 0.5), 9),
            expected_corr=round(rho, 9) if rho is not None else "",
            observed_corr=round(corr, 9) if corr is not None else "",
            top_decile_exits=len(top(x) - top(y)) if rho is not None else "",
            background="normal" if len(fixed) > 10000 else "binomial",
        )


def run():
    _, reports = combined()
    for i in DUP + LOC:
        fixed, altered = weights(i, reports[i])
        for p in (0.05, 0.25, 0.5):
            yield from experiment(i, fixed, altered, p)


if __name__ == "__main__":
    write(Path("results/impact7.csv"), list(run()))
