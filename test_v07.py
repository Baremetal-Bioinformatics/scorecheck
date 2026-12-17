import gzip
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from xml.etree import ElementTree
from collections import Counter
from assembly7 import call, infer, panel
from impact7 import theory
from fast7 import run
from file_qc import check
from expansion import read
from wave7 import plan
from loci6 import combined


class AssemblyTests(unittest.TestCase):
    def test_thresholds(self):
        self.assertEqual(call(19, 0, 0), "sparse")
        self.assertEqual(call(18, 1, 1), "GRCh37")
        self.assertEqual(call(1, 18, 1), "GRCh38")
        self.assertEqual(call(0, 17, 3), "unresolved")

    def test_exclusions(self):
        r = dict(
            rsID="rs1",
            hm_rsID="rs1",
            chr_name="1",
            chr_position="101",
            hm_chr="1",
            hm_pos="101",
            hm_source="ENSEMBL",
        )
        s = dict(r, hm_pos="201")
        self.assertEqual(infer([r], [s]), (1, [1, 0, 0]))
        self.assertEqual(infer([r, r], [s, s]), (2, [0, 0, 0]))
        for changes in [
            dict(hm_rsID="rs2"),
            dict(hm_source="liftover"),
            dict(hm_pos="101"),
            dict(hm_chr="X"),
            dict(hm_pos=""),
        ]:
            self.assertEqual(infer([r], [dict(s, **changes)])[1], [0, 0, 0])
        with self.assertRaises(ValueError):
            infer([r], [dict(s, chr_position="501")])
        with self.assertRaises(ValueError):
            infer([r], [])

    def test_groups(self):
        jobs = list(panel())
        self.assertEqual(
            Counter(g for _, g in jobs), {"priority": 31, "comparison": 31}
        )
        self.assertEqual(
            len({r["publication"] for r, g in jobs if g == "comparison"}), 31
        )
        calls = read("results/assembly7.csv")
        self.assertEqual([r["id"] for r in calls], [x["id"] for x, g in jobs])
        for r in calls:
            counts = [int(r[k]) for k in ("matches37", "matches38", "neither")]
            self.assertEqual(sum(counts), int(r["informative"]))
            self.assertEqual(call(*counts), r["call"])
        self.assertEqual(
            {r["id"] for r in calls if r["call"] == "GRCh38"},
            {"PGS003403", "PGS000340"},
        )
        for r in read("results/controls7.csv"):
            expected = {"37": "GRCh37", "38": "GRCh38", "mixed": "unresolved"}[
                r["imposed"]
            ]
            self.assertEqual(r["call"], "sparse" if int(r["n"]) < 20 else expected)

    def test_source(self):
        rows = read("results/tian7.csv")
        self.assertEqual(
            Counter(r["mapping"] for r in rows), {"37": 175, "38": 4, "excluded": 4}
        )
        self.assertEqual(sum(r["rsID"] != r["source_id"] for r in rows), 4)
        self.assertTrue(all(r["weight"] == r["alleles"] == "1" for r in rows))


class ImpactTests(unittest.TestCase):
    def test_exact(self):
        self.assertEqual(theory(1, "drop"), (1, None))
        self.assertEqual(theory(1, "double"), (1, 1))
        self.assertEqual(theory(0, "replace"), (0, 1))
        self.assertAlmostEqual(theory(0.25, "drop")[0], 0.5)
        self.assertAlmostEqual(theory(0.25, "replace")[1], 0.75)

    def test_simulation(self):
        rows = read("results/impact7.csv")
        self.assertEqual(len(rows), 33)
        for r in rows:
            self.assertAlmostEqual(
                float(r["expected_rms"]), float(r["observed_rms"]), delta=0.04
            )
            if r["expected_corr"]:
                self.assertAlmostEqual(
                    float(r["expected_corr"]), float(r["observed_corr"]), delta=0.04
                )
                self.assertTrue(0 <= int(r["top_decile_exits"]) <= 1000)
            else:
                self.assertEqual(r["top_decile_exits"], "")
                self.assertEqual(r["observed_corr"], "")
        for f in ("impact", "assembly"):
            ElementTree.parse("results/" + f + "7.svg")


class ScannerTests(unittest.TestCase):
    def test_selection(self):
        jobs = list(plan())
        prior = combined()[1]
        self.assertEqual(len({r["publication"] for r in jobs}), 12)
        for r in jobs:
            self.assertNotIn(r["id"], prior)
            self.assertIn(r["partition"], ["development", "unassigned"])
            self.assertTrue(1200000 < int(r["declared"]) <= 1450000)

    def test_parity(self):
        rec = dict(
            id="PGS000001", declared="2", publication="PGP000001", rank=1, sample="test"
        )
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            normal = ["A\t0.2", "C\t-0.3"]
            for a, b, route in [
                (normal, normal, "ordered"),
                (normal, normal[::-1], "fallback"),
                (normal, [normal[0], "C\t-0.30"], "fallback"),
                (normal, [normal[0], "C\t0.3"], "fallback"),
            ] + [
                ([x, x], [x, x], route)
                for x, route in [
                    ("A\t0", "ordered"),
                    ("A\tNaN", "fallback"),
                    ("\t1", "fallback"),
                    ('"A"\t2', "fallback"),
                ]
            ]:
                for kind, items in [("original", a), ("GRCh37", b)]:
                    with gzip.open(root / f"PGS000001.{kind}.gz", "wt") as stream:
                        stream.write(
                            "#pgs_id=PGS000001\n#pgp_id=PGP000001\n#variants_number=2\n#HmPOS_build=GRCh37\n"
                        )
                        hm = kind == "GRCh37"
                        stream.write(
                            "effect_allele\teffect_weight"
                            + ("\thm_chr\thm_pos" if hm else "")
                            + "\n"
                        )
                        for item in items:
                            stream.write(item + ("\t1\t10" if hm else "") + "\n")
                self.assertEqual(run(rec, root), (check(rec, root), route))


class LocalAssemblyCLI(unittest.TestCase):
    def test_pair(self):
        from buildcheck import inspect

        with TemporaryDirectory() as tmp:
            p, q = (Path(tmp) / name for name in ("a", "b"))
            for k, f in [(37, p), (38, q)]:
                with f.open("w") as out:
                    out.write(
                        f"#HmPOS_build=GRCh{k}\n#genome_build=hg19\n#pgs_id=PGS000001\n#pgp_id=PGP000001\n#variants_number=20\nrsID\tchr_name\tchr_position\thm_source\thm_rsID\thm_chr\thm_pos\n"
                    )
                    for j in range(1, 21):
                        out.write(
                            f"rs{j}\t1\t{j}\tENSEMBL\trs{j}\t1\t{j + int(k == 37)}\n"
                        )
            result = inspect(p, q)
            self.assertTrue(result["predominant_build_conflict"])
            self.assertEqual(result["call"], "GRCh38")
            with self.assertRaises(ValueError):
                inspect(q, p)
            with self.assertRaises(ValueError):
                inspect(p, p)
            q.write_text(q.read_text().replace("PGS000001", "PGS000002"))
            with self.assertRaises(ValueError):
                inspect(p, q)


class SensitivityTests(unittest.TestCase):
    def test_grid(self):
        from sensitivity7 import sweep

        data = read("results/assembly7.csv")
        grid = list(sweep(data))
        self.assertEqual(len(grid), 9)
        self.assertEqual(
            [{k: str(v) for k, v in x.items()} for x in grid],
            read("results/sensitivity7.csv"),
        )
        for x in grid:
            self.assertEqual(
                sum(
                    x[k]
                    for k in ["GRCh37", "GRCh38", "sparse", "unresolved", "unavailable"]
                ),
                len(data),
            )
        self.assertEqual(grid[4]["GRCh38"], 2)
        self.assertEqual(grid[-1]["GRCh38"], 0)


class CoverageTests(unittest.TestCase):
    def test_totals(self):
        from audit5 import coverage

        inventory, reports = combined()
        new = read("results/wave7.csv")
        for expected, observed in zip(plan(), new, strict=True):
            for key in ("id", "sample", "rank", "declared", "publication"):
                self.assertEqual(observed[key], str(expected[key]))
            self.assertNotIn(observed["id"], reports)
            reports[observed["id"]] = observed
        actual = [
            {k: str(v) for k, v in r.items()} for r in coverage(inventory, reports)
        ]
        self.assertEqual(actual, read("results/coverage7.csv"))
        self.assertEqual(int(actual[-1]["selected"]), 2042)
        self.assertEqual(int(actual[-1]["reserved"]), 1005)
        replay = read("results/timing7.csv")[-1]
        self.assertEqual(
            int(replay["rows_per_side"]),
            11 * sum(int(r["original_rows"]) for r in read("results/wave6.csv")),
        )
