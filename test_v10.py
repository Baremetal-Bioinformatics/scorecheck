from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
from collections import Counter
from expansion import read
from freeze10 import verify
from compare10 import CASES, SAMPLES, diagnostics, project, oracle
from pilot10 import FIRST, ARCHIVE
from prsqc import digest


class Frozen(unittest.TestCase):
    def test_manifest(self):
        self.assertEqual(
            verify(), "df71df04f4489ccd48261f4f6afdc82a218432bc4f7e796bae947cdbb8058d38"
        )
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / "rules.csv"
            p.write_text("path,sha256\nprsqc.py,0000\n")
            with patch("freeze10.LOCK", p), self.assertRaises(ValueError):
                verify()

    def test_panel(self):
        a, b = read("results/assembly7.csv"), read("results/replay10.csv")
        self.assertEqual(len(b), 62)
        for r, s in zip(a, b, strict=True):
            for k in ("id", "matches37", "matches38", "neither", "informative", "call"):
                self.assertEqual(r[k], s[k])
        self.assertEqual(
            Counter(r["call"] for r in b),
            {"GRCh37": 44, "GRCh38": 2, "sparse": 10, "unresolved": 6},
        )

    def test_contributors(self):
        self.assertEqual(digest(Path("site/scorecheck-kit-1.0.zip")), ARCHIVE)
        pilots = read("results/pilot10.csv")
        self.assertEqual({p["predictions_sha256"] for p in pilots}, set(FIRST.values()))
        self.assertEqual(len(pilots), 3)
        self.assertEqual(sum(int(p["rows"]) for p in pilots), 22)
        for p in pilots:
            self.assertEqual(
                (p["receipt"], p["kit_sha256"], p["matching"]),
                ("verified", ARCHIVE, p["rows"]),
            )


class Controlled(unittest.TestCase):
    def test_control_matrix(self):
        rows = read("results/comparison10.csv")
        self.assertEqual(len(rows), 24)
        self.assertEqual(
            {(r["case"], r["side"]) for r in rows},
            {(c, s) for c in CASES for s in ("original", "GRCh37")},
        )
        with tempfile.TemporaryDirectory() as tmp:
            for row in rows:
                c = row["case"]
                actual = diagnostics(Path(tmp), c)
                for k, v in actual.items():
                    self.assertEqual(row[k], str(v))
                self.assertEqual(project(Path(tmp), row["side"]), int(row["terms"]))
                if c == "duplicate":
                    self.assertEqual(row["sum_vector"], "")
                    self.assertEqual(row["plink"], "duplicate_rejected")
                else:
                    expected = oracle(
                        "one_flip"
                        if c == "mapped_flip" and row["side"] == "GRCh37"
                        else c
                    )
                    self.assertEqual(
                        list(map(int, row["sum_vector"].split("|"))), expected
                    )
                    self.assertEqual(len(expected), len(SAMPLES))
                    self.assertEqual(row["plink"], "sum_verified")
                    self.assertEqual(
                        int(row["plink_used"]),
                        int(row["terms"]) - int(c in ("target_loss", "unknown_allele")),
                    )
                self.assertEqual(row["plink"], row["plink2"])
                self.assertEqual(row["plink_used"], row["plink2_used"])

    def test_distinct_causes(self):
        saved = {
            r["case"]: r
            for r in read("results/comparison10.csv")
            if r["side"] == "original"
        }
        self.assertEqual(
            {c for c, r in saved.items() if r["direction"] == "review"}, {"reverse"}
        )
        self.assertEqual(
            {c for c, r in saved.items() if r["assembly"] == "alert"}, {"build"}
        )
        self.assertEqual(
            {c for c, r in saved.items() if r["file_review"] == "yes"},
            {"omission", "duplicate", "mapped_flip", "spelling"},
        )
        self.assertEqual(
            {
                c
                for c, r in saved.items()
                if r["sum_vector"] == saved["omission"]["sum_vector"]
            },
            {"omission", "shorter_model", "target_loss", "unknown_allele"},
        )
