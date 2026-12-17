from decimal import Decimal
import unittest

from coordinates import challenge, hide_ids, natural
from matching import select


class CoordinateExperiment(unittest.TestCase):
    def setUp(self):
        self.ref = {
            "rs1": (("1", "10"), "A", "C", Decimal(".1"), Decimal("5e-9")),
            "rs2": (("2", "15"), "C", "A", Decimal("-.2"), Decimal("3e-10")),
        }
        self.rows = [
            ["rs1", "rs1", "1", "10", "A", "C", "", ".1"],
            ["rs2", "rs2", "2", "15", "A", "C", "", ".2"],
        ]

    def test_paired_masks_and_collision_controls(self):
        _, truth = natural(self.rows, self.ref)
        self.assertEqual(len(truth), 2)
        cases = list(challenge(self.rows, self.ref, truth))
        self.assertEqual(len(cases), 8)
        for case in cases:
            with self.subTest(case=case):
                self.assertEqual(case["attempted"], 2)
                if case["challenge"] == "intact":
                    self.assertEqual(case["correct"], 2)
                elif case["score_masked"] or case["reference_masked"]:
                    self.assertEqual(case["wrong"], 2)
                else:
                    self.assertEqual(case["rejected"], 2)

    def test_alternate_reference_alleles_and_duplicate_score_position(self):
        multi = {
            **self.ref,
            "rs3": (("1", "10"), "A", "G", Decimal(".2"), Decimal("1e-12")),
        }
        single = [["", "", *self.rows[0][2:]]]
        for ref in (multi, hide_ids(multi)):
            self.assertFalse(select(single, ref, "coordinate")[0])
        self.assertFalse(select(single * 2, self.ref, "coordinate")[0])

    def test_harmonized_and_position_only_separated(self):
        rows = [["", *self.rows[0][1:]], ["", "", *self.rows[1][2:]]]
        stats, _ = natural(rows, self.ref)
        self.assertEqual(stats["primary_n"], 0)
        self.assertEqual(stats["generic_n"], 1)
        self.assertEqual(stats["matched_id_n"], 1)
        self.assertEqual(stats["coordinate_n"], 2)
