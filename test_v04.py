import csv
import hashlib
import math
import tempfile
import unittest
from decimal import Decimal as D

from build import files, prepare_report
from derivation import summarize
from large import sample
from observatory import ARCHIVE
from sign_screen import lipid, screen, synthetic, tail
from spill import Bag


class TestV04(unittest.TestCase):
    def test_multistage(self):
        items = [hashlib.sha256(str(i % 17).encode()).digest() for i in range(131)]
        with tempfile.TemporaryDirectory() as folder:
            for chunk in (1, 5, 131, 1000):
                bag = Bag(folder, str(chunk), chunk, 3)
                for key in items:
                    bag.add(key)
                self.assertEqual(
                    bag.finish(),
                    (hashlib.sha256(b"".join(sorted(items))).digest(), 114),
                )

    def test_calibration(self):
        self.assertEqual(screen(100, 80), "unverified")
        self.assertEqual(screen(29, 29, 0.1), "sparse")
        with self.assertRaises(ValueError):
            screen(40, 41, 0.1)
        for k in range(101):
            self.assertAlmostEqual(
                tail(100, k, 0.1),
                sum(
                    math.comb(100, j) * 0.1**j * 0.9 ** (100 - j) for j in range(k, 101)
                ),
                places=11,
            )

    def check_table(self, name, gen):
        with open(f"results/sign_{name}.csv") as f:
            self.assertEqual(list(csv.reader(f))[1:], [list(map(str, r)) for r in gen])

    def test_synthetic_experiment(self):
        self.check_table("sim", synthetic())

    @unittest.skipUnless(ARCHIVE.exists(), "Local pilot archive absent")
    def test_lipid_experiment(self):
        self.check_table("lipid", lipid())

    def test_source(self):
        score = {"rs1": dict(effect_allele="T", other_allele="G", effect_weight="0.3")}
        ref = {"rs1": (None, "G", "T", D(".3"), D("1e-9"))}
        result = summarize("test", [("rs1", "T", "G", D(".3"), None)], score, ref)
        self.assertEqual(result[4:], [1, 0, 1, 1, 0])
        with self.assertRaises(ValueError):
            summarize("test", [("rs1", "G", "T", D(".3"), None)], score, ref)

    def test_blind(self):
        for r in files("results/large.csv"):
            blind = prepare_report(r, True)
            self.assertEqual(blind["result_id"], prepare_report(r)["result_id"])
            self.assertFalse(
                {"comparison", "review", "original_checks", "weight_changes"}
                & blind.keys()
            )
            self.assertNotIn(r["original_checks"], blind["label"])

    def test_large(self):
        plan = list(sample())
        self.assertEqual(len({r["publication"] for r in plan}), 29)
        self.assertFalse(any(r["partition"].startswith("reserved") for r in plan))
        self.assertEqual(
            [r["id"] for r in plan], [r["id"] for r in files("results/large.csv")]
        )
