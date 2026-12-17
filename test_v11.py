from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase
from unittest.mock import Mock
from compare11 import scores
from compare10 import SAMPLES
from prospective11 import anchor, simulate, CELLS
from fetch11 import jobs, read


class Release11(TestCase):
    def test_projection(self):
        m = Mock()
        row = dict(hm_chr="1", hm_pos="20")
        for ans in (
            set(),
            {("chr1", 20)},
            {("chr2", 25)},
            {("chr1", 25), ("chr1", 26)},
        ):
            m.project.return_value = ans
            self.assertIsNone(anchor(row, m))
        m.project.return_value = {("chr1", 25)}
        self.assertEqual(anchor(row, m), ("1", "20", "25"))

    def test_cells(self):
        data = []
        for j in range(20):
            key = f"rs{j + 1}"
            data.append(
                (
                    key,
                    ("1", "20", "25"),
                    tuple(("ENSEMBL", key, "1", pos) for pos in ("20", "25")),
                )
            )
        with TemporaryDirectory() as t:
            for pos, decl in CELLS:
                out = simulate(
                    dict(id="sim", publication="p", declared=20),
                    data,
                    pos,
                    decl,
                    Path(t),
                )
                self.assertEqual(
                    out["screen"],
                    "abstain"
                    if pos in ("mixed", "sparse")
                    else "negative"
                    if pos == decl
                    else "alert",
                )

    def test_sample_order(self):
        with TemporaryDirectory() as t:
            p = Path(t) / "sums"
            body = "FID IID Pt_1\n" + "".join(f"0 {i} 1\n" for i in reversed(SAMPLES))
            p.write_text(body)
            self.assertEqual(scores(p), "|".join(["1"] * 12))
            p.write_text(body.replace("S00", "S01"))
            with self.assertRaises(ValueError):
                scores(p)

    def test_scoring(self):
        ref = {(r["case"], r["side"]): r for r in read("results/comparison10.csv")}
        runs = read("results/comparison11.csv")
        self.assertEqual(
            Counter((r["case"], r["side"], r["mode"]) for r in runs),
            Counter((*k, m) for k in ref for m in ("id", "coordinates")),
        )
        self.assertEqual(
            Counter(r["status"] for r in runs),
            dict(scored=41, duplicate=4, no_match=2, coordinate=1),
        )
        for r in runs:
            baseline = ref[r["case"], r["side"]]
            if r["status"] == "scored":
                self.assertEqual(r["sum_vector"], baseline["sum_vector"])
                self.assertEqual(r["used"], baseline["plink2_used"])
            else:
                self.assertFalse(r["sum_vector"])

    def test_complete(self):
        selected = jobs()
        self.assertEqual(len({r["publication"] for r in selected}), 20)
        outcomes = read("results/challenge11.csv")
        self.assertEqual(
            Counter((r["id"], r["positions"], r["declared"]) for r in outcomes),
            Counter((r["id"], *cell) for r in selected for cell in CELLS),
        )

    def test_coverage(self):
        availability = read("results/coverage11.csv")
        self.assertEqual(sum(int(r["terms"]) for r in availability), 1066899)
        informative = {r["id"] for r in availability if int(r["source_id_present"])}
        self.assertEqual(len(informative), 8)
        for r in read("results/challenge11.csv"):
            self.assertEqual(len(r["sha256_37"]), 64)
            self.assertEqual(len(r["sha256_38"]), 64)
            if r["positions"] in ("sparse", "mixed") or r["id"] not in informative:
                self.assertEqual(r["screen"], "abstain")
            else:
                self.assertEqual(
                    r["screen"],
                    "negative" if r["positions"] == r["declared"] else "alert",
                )
