import tempfile
import unittest
from pathlib import Path

from prsqc import audit


class Tests(unittest.TestCase):
    def test_direction(self):
        for d, k in [("higher", 12), ("lower", 0)]:
            result = audit(
                "examples/score.tsv", "examples/reference.tsv", "Demo", "GRCh37", d
            )
            self.assertEqual(result["primary_inverse"], k)
            self.assertEqual(result["window_n"], 12)
            self.assertEqual(result["primary"], "review" if k else "below")

    def test_invalid(self):
        with self.assertRaises(ValueError):
            audit("examples/score.tsv", "examples/reference.tsv", "Demo", "GRCh38")

    def test_sparse(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / "score"
            p.write_text(
                "\n".join(Path("examples/score.tsv").read_text().splitlines()[:-3])
            )
            self.assertEqual(
                audit(p, "examples/reference.tsv", "Demo", "GRCh37")["primary"],
                "sparse",
            )
