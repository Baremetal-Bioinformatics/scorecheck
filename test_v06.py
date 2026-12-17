import unittest
from collections import Counter
from expansion import read
from wave6 import plan
from loci6 import classify, combined, coverage
from source6 import signed


class AuditTests(unittest.TestCase):
    def test_distances(self):
        base = dict(chr_name="1", hm_chr="1", chr_position="1000000", hm_pos="1000000")
        for change, expected in [
            (0, "match"),
            (-10, "near"),
            (11, "intermediate"),
            (99999, "intermediate"),
            (-100000, "distant"),
        ]:
            self.assertEqual(
                classify(dict(base, hm_pos=str(1000000 + change))), expected
            )
        for changes, expected in [
            (dict(hm_pos=""), "unavailable"),
            (dict(chr_position="0"), "unavailable"),
            (dict(hm_chr="X", chr_name="XY"), "sex_label"),
            (dict(hm_chr="2"), "chromosome"),
        ]:
            self.assertEqual(classify(dict(base, **changes)), expected)

    def test_signed(self):
        x = dict(
            chr_name="1",
            chr_position="21",
            effect_allele="G",
            other_allele="A",
            effect_weight="0.5",
        )
        r = dict(I="1", J="21", K="G", L="A", P="-0.5")
        self.assertTrue(signed(r, x))
        self.assertFalse(signed(dict(r, P="0.5"), x, True))
        self.assertFalse(signed(dict(r, J="22"), x, True))
        y = dict(x, effect_weight="0.5000000000000001")
        self.assertFalse(signed(r, y))
        self.assertTrue(signed(r, y, True))
        self.assertFalse(signed(r, dict(x, effect_weight="0.5000000000000002"), True))

    def test_sample(self):
        jobs = list(plan())
        self.assertEqual(len(set(r["publication"] for r in jobs)), 24)
        self.assertEqual(sorted(Counter(r["sample"] for r in jobs).values()), [6] * 4)
        self.assertTrue(
            all(r["partition"] in ("development", "unassigned") for r in jobs)
        )

    def test_reconciliation(self):
        inventory, reports = combined()
        self.assertEqual(len(reports), 2030)
        self.assertEqual(
            [{k: str(v) for k, v in r.items()} for r in coverage(inventory, reports)],
            read("results/coverage6.csv"),
        )
        records = read("results/loci6.csv")
        self.assertEqual(
            Counter(r["id"] for r in records),
            Counter(
                i
                for i, r in reports.items()
                if r["comparison"] not in ("malformed", "incomplete")
            ),
        )
        for r in records:
            self.assertEqual(
                sum(
                    int(r[k])
                    for k in "other_build unavailable match near intermediate distant sex_label chromosome".split()
                ),
                int(reports[r["id"]]["GRCh37_rows"]),
            )
        self.assertEqual(
            sum(
                int(r["million_rounding_candidates"])
                for r in records
                if r["id"] == "PGS003850"
            ),
            18,
        )

    def test_sources(self):
        records = read("results/crc6.csv")
        self.assertEqual(len({r["rsID"] for r in records}), 205)
        self.assertTrue(
            all(
                r["source_pos"] == r["file_pos"]
                and r["variant_pos"] == r["hm_pos"]
                and r["same_chr"] == "1"
                for r in records
            )
        )
        conflicts = [r for r in records if r["file_pos"] != r["hm_pos"]]
        self.assertEqual(len(conflicts), 18)
        self.assertTrue(
            all(
                round(int(r["variant_pos"]), -6) == int(r["source_pos"])
                for r in conflicts
            )
        )
        repeats = read("results/repeats6.csv")
        self.assertEqual(
            [int(r["file_rows"]) - int(r["distinct_source_rows"]) for r in repeats],
            [0, 1, 1, 1],
        )
        ld = read("results/reference6.csv")
        self.assertEqual(len(ld), 56)
        self.assertEqual(sum(x["original"] == x["GRCh38"] for x in ld), 55)
        self.assertTrue(all(x["original"] != x["harmonized"] for x in ld))
        refs = [x for x in ld if x["ensembl"]]
        self.assertEqual(len(refs), 2)
        for x in refs:
            self.assertEqual(x["harmonized"], x["ensembl"])
            self.assertEqual(x["GRCh38"], x["ensembl38"])
