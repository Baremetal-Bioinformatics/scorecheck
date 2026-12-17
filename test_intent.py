import csv
import unittest
from decimal import Decimal
from pathlib import Path

from intent import SCORES, TABLE_SHA, blind_controls, compare, route
from observatory import ARCHIVE, fixture, read_csv


class IntentTests(unittest.TestCase):
    def test_masked_equivalence(self):
        for seed in [1, 20261214]:
            cases = {r["truth"]: r for r in blind_controls(seed)}
            self.assertEqual(
                {(r["n"], r["inverse"], r["masked"]) for r in cases.values()},
                {(20, 20, "unresolved")},
            )
            self.assertEqual(cases["intentional"]["source_only"], "unresolved")
            self.assertEqual(
                cases["intentional"]["with_specification"],
                "consistent_with_inverse_intent",
            )
            self.assertEqual(
                cases["source_inverse_unexplained"]["with_specification"], "unresolved"
            )
            self.assertEqual(
                cases["transcription_flip"]["source_only"], "source_difference_review"
            )
            self.assertEqual(route("review", True, "higher"), "direction_review")

    def test_exact_representation(self):
        a = ("rs1", "A", "C", Decimal("0.3"))
        b = ("rs2", "T", "A", Decimal("-0.2"))
        self.assertEqual(compare([a, b], [b, a])["exact"], 2)
        self.assertEqual(compare([a, b], [a])["missing"], 1)
        self.assertEqual(compare([a], [a, b])["extra"], 1)
        self.assertEqual(
            compare([a], [("rs1", "C", "A", Decimal("-0.3"))])["changed"], 1
        )
        with self.assertRaises(ValueError):
            compare([a], [a, a])

    @unittest.skipUnless(ARCHIVE.exists(), "Local pilot archive absent")
    def test_snapshot(self):
        with fixture() as z:
            pilot = {r["id"]: r for r in read_csv(z, "results")}
        with Path("results/intent_source.csv").open() as f:
            rows = list(csv.DictReader(f))
        self.assertEqual(tuple(r["id"] for r in rows), SCORES)
        for r in rows:
            p = pilot[r["id"]]
            self.assertEqual(r["source_sha256"], TABLE_SHA)
            self.assertEqual(r["file_sha256"], p["sha256"])
            self.assertEqual(r["exact"], p["observed"])
        with Path("results/inventory.csv").open() as f:
            permitted = {
                r["id"]
                for r in csv.DictReader(f)
                if r["target"] == "BMI" and r["partition"] == "development"
            }
        with Path("results/intent_bmi.csv").open() as f:
            rows = list(csv.DictReader(f))
        self.assertEqual({r["id"] for r in rows}, permitted)
        self.assertEqual({r["intended_direction"] for r in rows}, {"unknown"})
