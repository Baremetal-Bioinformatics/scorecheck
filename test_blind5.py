import unittest

from blind5 import inspect_pair, read
from catalog_scan import ROOT


@unittest.skipUnless(
    (ROOT / "PGS005164.original.gz").exists(), "Paired scan cache absent"
)
class ReviewTests(unittest.TestCase):
    def test_embedded_line_break(self):
        pair = inspect_pair("005164")
        self.assertEqual(pair[2:5], (109, 109, 109))
        self.assertIn(r"\n", pair[5])

    def test_collision_scope(self):
        self.assertIn("identical rows", inspect_pair("005322")[6])
        self.assertIn("distinct rows", inspect_pair("000028")[5])
        self.assertFalse(inspect_pair("000028")[6])

    def test_shared_terms(self):
        sets = []
        for i in ("002284", "002285", "002286", "002287"):
            reader = read(i, "original")
            _, h = next(reader)
            self.assertEqual(h[-1], "effect_weight")
            sets.append({tuple(x[:-1]) for x in reader})
        self.assertEqual(len(set.intersection(*sets)), 285)
