import csv
import unittest
from decimal import Decimal as D

from lipid5 import align_freq, analyze
from observatory import ARCHIVE


class FrequencyTest(unittest.TestCase):
    def test_direction(self):
        ref = ("A", "C", D(".2"))
        self.assertEqual(align_freq("A", "C", ref), D(".2"))
        self.assertEqual(align_freq("C", "A", ref), D(".8"))
        self.assertIsNone(align_freq("A", "G", ref))
        self.assertIsNone(align_freq("A", "T", ("A", "T", D(".3"))))

    @unittest.skipUnless(ARCHIVE.exists(), "Local pilot archive absent")
    def test_empty(self):
        self.assertEqual([len(r) for r in analyze({"HDL": {}}, {})], [12, 12])

    def test_snapshots(self):
        with open("results/lipid5_frequency.csv") as f:
            for r in csv.DictReader(f):
                self.assertEqual(
                    sum(
                        int(r[k]) for k in ["closer_printed", "closer_opposite", "ties"]
                    ),
                    int(r["informative"]),
                )
                if r["scope"] == "strong":
                    self.assertEqual(
                        r["exact_inverse" if r["trait"] == "HDL" else "exact_same"],
                        r["usable"],
                    )
        with open("results/lipid5_means.csv") as f:
            rows = list(csv.DictReader(f))
            self.assertEqual(len(rows), 16)
            self.assertEqual(sum(int(r["outside_bound"]) for r in rows), 7)
            for r in rows:
                self.assertEqual(D(r["offset"]) + D(r["S4_A1"]), D(r["S1_recoded_A2"]))
