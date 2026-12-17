"""Test v0.7 position pairs against reciprocal UCSC single-base chain mappings."""

from pathlib import Path
from bisect import bisect_right
from collections import Counter, defaultdict
import gzip
from assembly7 import vote, alternate, call
from catalog_scan import ROOT
from expansion import read
from audit5 import write
from prsqc import rows, digest
from loci6 import combined
from intent import pinned

CACHE = Path("cache/v8")
CHAINS = {
    37: (
        "https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz",
        "5c0598e500ceb5a78c73086929e8ef993aec309bcafb595139b53d440b125a1d",
    ),
    38: (
        "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/liftOver/hg38ToHg19.over.chain.gz",
        "14a712e8e147d9fc8e9d87d51977b46f6f8ddb93efbe5d0843d86b6205f587b1",
    ),
}


class Chain:
    def __init__(self, stream):
        blocks = defaultdict(list)
        for line in stream:
            x = line.split()
            if not x:
                continue
            if x[0] == "chain":
                _, _, src, _, strand, t, te, dst, size, orient, q, qe, _ = x
                if strand != "+" or orient not in ("+", "-"):
                    raise ValueError("strand")
                t, q, size = int(t), int(q), int(size)
                continue
            length = int(x[0])
            step = 1 if orient == "+" else -1
            start = q if step == 1 else size - q - 1
            blocks[src].append((t, t + length, dst, start, step))
            t += length
            q += length
            if len(x) == 3:
                t += int(x[1])
                q += int(x[2])
            elif len(x) != 1 or (t, q) != (int(te), int(qe)):
                raise ValueError("block ends")
        self.index = {}
        for chrom, data in blocks.items():
            data.sort()
            ends = []
            for _, end, *_ in data:
                ends.append(max(end, ends[-1] if ends else 0))
            self.index[chrom] = ([r[0] for r in data], ends, data)

    def project(self, chrom, pos):
        # Convert 1-based position to zero-based chain offsets and back.
        if chrom not in self.index:
            return set()
        starts, ends, data = self.index[chrom]
        x = pos - 1
        j = bisect_right(starts, x) - 1
        matches = set()
        while j >= 0 and ends[j] > x:
            a, b, dst, y, step = data[j]
            if x < b:
                matches.add((dst, y + step * (x - a) + 1))
            j -= 1
        return matches


def load(build):
    CACHE.mkdir(parents=True, exist_ok=True)
    with gzip.open(pinned(CACHE / f"{build}.gz", *CHAINS[build]), "rt") as f:
        return Chain(f)


def screen():
    ab, ba = load(37), load(38)
    reports = combined()[1]
    for entry in read("results/assembly7.csv"):
        i = entry["id"]
        p, q = ROOT / f"{i}.GRCh37.gz", alternate(i)
        if digest(p) != reports[i]["GRCh37_sha256"] or digest(q) != entry["sha256_38"]:
            raise ValueError(i)
        seen = {}
        for r, s in zip(rows(p, {}), rows(q, {}), strict=True):
            key = r.get("rsID", "")
            if not key.startswith("rs") or not key[2:].isdigit():
                continue
            if key in seen:
                seen[key] = None
                continue
            v = vote(r, s)
            if v is None:
                seen[key] = None
                continue
            a = ("chr" + r["hm_chr"], int(r["hm_pos"]))
            b = ("chr" + s["hm_chr"], int(s["hm_pos"]))
            f = ab.project(*a)
            g = ba.project(*b)
            status = (
                "reciprocal"
                if f == {b} and g == {a}
                else "unmapped"
                if not f or not g
                else "ambiguous"
                if len(f) > 1 or len(g) > 1
                else "discordant"
            )
            seen[key] = (status, v)
        counts = Counter(x[0] for x in seen.values() if x)
        votes = Counter(x[1] for x in seen.values() if x and x[0] == "reciprocal")
        if sum(counts.values()) != int(entry["informative"]):
            raise ValueError(i)
        yield dict(
            id=i,
            group=entry["group"],
            before=entry["call"],
            after=call(votes[0], votes[1], votes[2]),
            matches37=votes[0],
            matches38=votes[1],
            neither=votes[2],
            informative=entry["informative"],
            **{
                k: counts[k]
                for k in ("reciprocal", "discordant", "ambiguous", "unmapped")
            },
        )


if __name__ == "__main__":
    write(Path("results/chains8.csv"), list(screen()))
