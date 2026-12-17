import csv
import gzip
import tempfile
import unittest
from pathlib import Path

from build import files
from catalog_scan import INVENTORY, cohort
from file_qc import canonical, check


class Structural(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.record = dict(
            id="PGS000001", publication="PGP000001", declared="2", rank=1
        )

    def write(self, k, lines):
        p = self.root / f"PGS000001.{k}.gz"
        with gzip.open(p, "wt") as f:
            f.write(
                "#pgs_id=PGS000001\n#pgp_id=PGP000001\n#variants_number=2\n#HmPOS_build=GRCh37\n"
            )
            f.write("effect_allele\teffect_weight\n" + lines)
        return p

    def test_format(self):
        self.write("original", "A\t0.20\nC\t-0.6\n")
        self.write("GRCh37", "C\t-6e-1\nA\t.2\n")
        self.assertEqual(check(self.record, self.root)["comparison"], "format_only")
        self.write("GRCh37", "C\t-6e-1\nA\t-.2\n")
        self.assertEqual(check(self.record, self.root)["comparison"], "rows_differ")
        self.assertNotEqual(
            canonical("effect_weight", "1." + "0" * 40 + "1"),
            canonical("effect_weight", "1"),
        )

    def test_embedded(self):
        for k in ["original", "GRCh37"]:
            self.write(k, '"A\nC"\t0.1\nG\t1\n')
        row = check(self.record, self.root)
        self.assertEqual(row["original_rows"], 2)
        self.assertEqual(row["original_checks"], "embedded_separator=1")

    def test_integrity(self):
        self.write("original", "\tNaN\n\tNaN\n")
        self.write("GRCh37", "A\t.1\n")
        row = check(self.record, self.root)
        for tag in ["nonfinite=2", "repeated_raw_row=1", "missing_allele=2"]:
            self.assertIn(tag, row["original_checks"])
        self.assertIn("inventory_count", row["GRCh37_checks"])
        self.assertEqual(row["review"], "yes")

    def test_damaged(self):
        self.assertEqual(check(self.record, self.root)["comparison"], "incomplete")
        self.write("original", "A\t0\nG\n")
        p = self.write("GRCh37", "A\t0\nG\n")
        self.assertEqual(check(self.record, self.root)["comparison"], "malformed")
        p.write_bytes(p.read_bytes()[:-4])
        self.assertEqual(check(self.record, self.root)["GRCh37_checks"], "unreadable")

    def test_manifest(self):
        with INVENTORY.open() as f:
            rows = list(cohort(csv.DictReader(f), depth=10))
        self.assertFalse(any(r["partition"].startswith("reserved") for r in rows))
        reports = files("results/files.csv")
        self.assertEqual([r["id"] for r in rows], [r["id"] for r in reports])
        self.assertEqual(len(reports), 868)
        self.assertTrue(all(r["primary"] != "pending" for r in reports))
