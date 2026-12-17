import csv
import io
import unittest
from pathlib import Path

from partial import challenges, compare


class PartialTests(unittest.TestCase):
    def setUp(self):
        self.rows = [
            dict(rsID=f"r{i}", weight="2.00", aligned_beta="2") for i in range(10)
        ]

    def test_guards(self):
        self.assertEqual(compare(self.rows)["status"], "unverified")
        self.assertEqual(compare(self.rows[:9], source="mock")["status"], "sparse")
        for value in ("0", "-1", "NaN", "Infinity"):
            with self.assertRaises(ValueError):
                compare(self.rows, source="mock", multiplier=value)
        with self.assertRaises(ValueError):
            compare(self.rows * 2, source="mock")

    def test_direction_and_scale(self):
        self.rows[0]["weight"] = "-2.001"
        report = compare(self.rows, source="mock", tolerance="0.001")
        self.assertEqual(report["status"], "partial_reversal")
        self.assertEqual(
            report["findings"],
            [{"rsID": "r0", "reason": "reversal", "actual": "-2.001", "expected": "2"}],
        )
        self.assertEqual(
            compare(self.rows, source="mock")["status"], "other_discrepancy"
        )
        for row in self.rows:
            row["weight"] = "20"
        self.assertEqual(
            compare(self.rows, source="mock")["factor_interval"], ["10", "10"]
        )
        self.assertEqual(
            compare(self.rows, source="mock", multiplier=10)["status"],
            "within_tolerance",
        )
        self.rows[0]["weight"] = "20.1"
        self.assertEqual(
            compare(self.rows, source="mock")["status"], "other_discrepancy"
        )
        self.assertEqual(
            compare(self.rows, source="mock", tolerance="0.05")["status"],
            "common_scale",
        )

    def test_reproducible_experiment(self):
        buf = io.StringIO()
        w = csv.writer(buf, lineterminator="\n")
        for row in challenges():
            w.writerow(row)
            _, n, mode, k, visible, legacy, status, count = row
            if mode in ("external", "joint"):
                self.assertEqual(status, "unverified")
            elif n < 10:
                self.assertEqual(status, "sparse")
            elif mode == "scale":
                self.assertEqual((status, count), ("common_scale", n))
            elif visible:
                self.assertEqual(count, visible)
                self.assertEqual(status, "partial_reversal")
            else:
                self.assertEqual((status, count), ("within_tolerance", 0))
        self.assertEqual(
            buf.getvalue(), Path("results/partial.csv").read_text().split("\n", 1)[1]
        )
