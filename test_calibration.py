import csv
import tempfile
import unittest
from collections import Counter
from itertools import combinations
from pathlib import Path

from calibration import BASE, evaluate, family, fit, flips, size_control, write


class CalibrationTests(unittest.TestCase):
    def test_flips(self):
        signs = [True, False, True, False, False, False, False, False, True, False]
        for pct, m in [(0, 0), (5, 1), (25, 3), (50, 5)]:
            counts = Counter(
                sum(signs) - 2 * sum(signs[j] for j in chosen) + m
                for chosen in combinations(range(10), m)
            )
            actual = dict(flips(10, 3, pct))
            self.assertEqual(set(actual), set(counts))
            for k, v in counts.items():
                self.assertAlmostEqual(actual[k], v / sum(counts.values()))

    def test_exclusion(self):
        cases = [
            dict(
                publication=str(i),
                n=30,
                inverse=i,
                family="associated",
                status="eligible",
            )
            for i in range(4)
        ]
        cases.append(dict(cases[-1], inverse=30))
        trained = list(fit(cases))
        self.assertEqual(trained[3]["family_min"], 3)
        self.assertEqual(trained[0]["family_min"], 31)
        self.assertEqual(list(fit(cases[:3]))[0]["status"], "too_few_publications")
        self.assertEqual(family("weighted_LDpred2"), "unsupported")

    def test_replay(self):
        with (BASE / "calibration_folds.csv").open() as f:
            cases = list(csv.DictReader(f))
        with (BASE / "inventory.csv").open() as f:
            dev = {
                r["id"] for r in csv.DictReader(f) if r["partition"] == "development"
            }
        self.assertEqual(len(cases), 244)
        for r in cases:
            self.assertIn(r["id"], dev)
            r["n"] = int(r["n"])
            r["inverse"] = int(r["inverse"])
            if r["status"] == "too_few_publications":
                r["status"] = "eligible"
        folds = list(fit(cases))
        self.assertEqual(evaluate(folds, 0)[:2], [10, 22])
        self.assertAlmostEqual(list(size_control(folds))[2][-1], 0.30324044)
        if Path("cache/scores.csv").is_file():
            with tempfile.TemporaryDirectory() as tmp:
                out = Path(tmp)
                write(out)
                for name in [
                    "calibration.csv",
                    "calibration_folds.csv",
                    "calibration_size.csv",
                ]:
                    self.assertEqual(
                        (BASE / name).read_bytes(), (out / name).read_bytes()
                    )
