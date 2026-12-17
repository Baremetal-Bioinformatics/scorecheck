from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory
import gzip
from unittest import TestCase
from expansion import read
from sequence12 import decide, screen
from transfer12 import check
from coverage12 import count, summary
from compare10 import CASES


class Sequence(TestCase):
    def test_cutoffs(self):
        self.assertEqual(decide(19, 0, 300, 0), "sparse")
        self.assertEqual(decide(18, 2, 20, 0), "GRCh37")
        self.assertEqual(decide(2, 18, 20, 0), "GRCh38")
        self.assertEqual(decide(18, 2, 19, 0), "unresolved")
        self.assertEqual(decide(17, 3, 100, 0), "unresolved")
        self.assertEqual(decide(20, 0, 0, 3), "unresolved")

    def test_bases(self):
        seq = {("hg19", "20"): " ACTACTN", ("hg38", "20"): " GCCACGA"}
        pairs = [("20", j, ("A", "C")) for j in [0, 1, 2, 3, 4, 4, 6, 7, 10]]
        out = screen(pairs, seq)
        self.assertEqual(
            out, dict(only37=1, only38=1, both=1, neither=1, call="sparse")
        )

    def test_local(self):
        seq = {("hg19", "20"): " " + "A" * 22, ("hg38", "20"): " " + "G" * 22}
        with TemporaryDirectory() as tmp:
            p = Path(tmp) / "original.gz"
            with gzip.open(p, "wt") as f:
                print(
                    "#genome_build=hg38\nchr_name\tchr_position\teffect_allele\tother_allele",
                    file=f,
                )
                for i in range(1, 21):
                    print(f"20\t{i}\tA\tC", file=f)
            self.assertEqual(count(p), (0, 0))
            self.assertEqual(check(p, seq)["status"], "review")

    def test_release(self):
        data = read("results/sequence12.csv")
        self.assertEqual(len({(r["id"], r["condition"]) for r in data}), 120)
        for r in data:
            if r["condition"] != "source":
                self.assertEqual(
                    r["call"],
                    dict(
                        pure37="GRCh37",
                        pure38="GRCh38",
                        shift="unresolved",
                        mixed="unresolved",
                        sparse="sparse",
                    )[r["condition"]],
                )

    def test_panel(self):
        data = read("results/availability12.csv")
        self.assertEqual(len({r["id"] for r in data}), 2118)
        self.assertEqual(sum(int(r["terms"]) for r in data), 252118378)
        self.assertEqual(
            [{k: str(v) for k, v in r.items()} for r in summary(data)],
            read("results/coverage12.csv") + read("results/publications12.csv"),
        )
        t = read("results/transfer12.csv")
        self.assertEqual(
            {r["id"] for r in t}, {r["id"] for r in data if int(r["terms"]) <= 150000}
        )
        self.assertEqual(
            Counter(r["status"] for r in t),
            dict(consistent=557, unknown=8, abstain=1452),
        )

    def test_pipeline(self):
        table = read("results/pipeline12.csv")
        self.assertEqual(
            Counter((r["case"], r["side"]) for r in table),
            Counter((c, s) for c in CASES for s in ("original", "GRCh37")),
        )
        self.assertEqual(
            Counter(r["vs_plink"] for r in table),
            dict(same=19, unscored=3, plink_stopped=2),
        )
        refs = {(r["case"], r["side"]): r for r in read("results/comparison10.csv")}
        for r in table:
            if r["case"] == "duplicate":
                self.assertEqual((r["excluded"], r["matched"]), ("2", "19"))
                self.assertEqual(
                    r["sum_vector"], refs["omission", r["side"]]["sum_vector"]
                )
            elif r["status"] == "scored":
                self.assertEqual(
                    r["sum_vector"], refs[r["case"], r["side"]]["sum_vector"]
                )
            else:
                self.assertFalse(r["sum_vector"])
                self.assertNotEqual(r["exit_code"], "0")
