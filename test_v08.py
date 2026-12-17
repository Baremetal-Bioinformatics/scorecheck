import unittest
import json
import subprocess
import tempfile
import sys
import zipfile
from pathlib import Path
from collections import Counter
from chains8 import Chain
from expansion import read
from prsqc import digest
from placement8 import assess, alleles
from check_pr8 import review, trusted_kit
from portal8 import cases, schema
from wave8 import frame, plan
from figure8 import summarize
from literature8 import SCREEN


class Mapping(unittest.TestCase):
    def test_gaps_strands_and_overlaps(self):
        c = Chain(
            """chain 1 chr1 500 + 10 17 chr2 500 + 50 58 1
3 2 3
2
chain 1 chr1 500 + 11 13 chr3 500 - 20 22 2
2""".splitlines()
        )
        self.assertEqual(c.project("chr1", 10), set())
        self.assertEqual(c.project("chr1", 11), {("chr2", 51)})
        self.assertEqual(c.project("chr1", 12), {("chr2", 52), ("chr3", 480)})
        self.assertIn(("chr3", 479), c.project("chr1", 13))
        self.assertFalse(c.project("chr1", 14))
        self.assertEqual(c.project("chr1", 17), {("chr2", 58)})
        self.assertFalse(c.project("chr1", 18))
        with self.assertRaises(ValueError):
            Chain(["chain 1 x 10 + 0 3 y 10 + 0 3 1", "2"])

    def test_spdi(self):
        def placement(build, pos):
            return dict(
                seq_id="NC_000001.11",
                placement_annot=dict(
                    seq_id_traits_by_assembly=[dict(assembly_name=build + ".p1")]
                ),
                alleles=[
                    dict(
                        allele=dict(
                            spdi=dict(
                                position=pos, deleted_sequence="A", inserted_sequence=x
                            )
                        )
                    )
                    for x in "AC"
                ],
            )

        ps = [placement("GRCh37", 9), placement("GRCh38", 19)]
        rec = dict(
            refsnp_id="12", primary_snapshot_data=dict(placements_with_allele=ps)
        )
        r = dict(chr_name="1", chr_position="20", effect_allele="T", other_allele="G")
        self.assertEqual(assess("rs12", r, rec), ("GRCh38", "1:10", "1:20"))
        self.assertEqual(assess("rs13", r, rec)[0], "id_mismatch")
        for other, result in [
            ("G", "complement_only"),
            ("C", "incompatible"),
            ("TA", "non_snv_vs_snv"),
            ("", "unassessed"),
        ]:
            self.assertEqual(
                alleles(rec, dict(r, other_allele=other), "GRCh38")[0], result
            )
        ps.append(placement("GRCh38", 21))
        self.assertEqual(assess("rs12", r, rec)[0], "excluded")

    def test_mapping_snapshot(self):
        data = read("results/chains8.csv")
        self.assertEqual(len(data), 62)
        self.assertTrue(all(x["before"] == x["after"] for x in data))
        self.assertEqual(
            [
                sum(int(x[k]) for x in data)
                for k in ["informative", "reciprocal", "discordant", "unmapped"]
            ],
            [2585705, 2584598, 200, 907],
        )
        direct = read("results/ref8.csv")
        self.assertEqual(len(direct), 283)
        self.assertTrue(all(len(x["sha256"]) == 64 for x in direct))
        t = [r for r in direct if r["id"] == "PGS004912"]
        self.assertEqual(
            Counter(r["allele_check"] for r in t),
            dict(compatible=171, incompatible=1, non_snv_vs_snv=8),
        )


class Survey(unittest.TestCase):
    def test_unreserved_unique(self):
        jobs = list(plan())
        inv, prior = frame()
        ids = {r["id"] for r in jobs}
        self.assertEqual(len(ids), len(jobs))
        self.assertFalse(ids.intersection(prior))
        self.assertTrue(
            all(inv[i]["partition"] in ["development", "unassigned"] for i in ids)
        )
        self.assertEqual(sum(int(r["declared"]) for r in jobs), 69027700)
        self.assertEqual(len({r["publication"] for r in jobs}), 16)

    def test_counts(self):
        rows = read("results/wave8.csv")
        self.assertEqual([r["id"] for r in rows], [r["id"] for r in plan()])
        self.assertEqual(
            {r["id"] for r in rows if r["review"] == "yes"},
            {r["id"] for r in read("results/recheck8.csv")},
        )
        total = read("results/coverage8.csv")[-1]
        self.assertEqual((total["compared"], total["reserved"]), ("2078", "1005"))
        for field in ["original", "harmonized"]:
            k = "original_rows" if field == "original" else "GRCh37_rows"
            self.assertEqual(
                int(total[field + "_observed"]), 31447350 + sum(int(r[k]) for r in rows)
            )
            self.assertGreaterEqual(int(total[field + "_observed"]), 100000000)

    def test_screen(self):
        entries = read("results/prior8.csv")
        self.assertEqual(len(entries), len(SCREEN))
        self.assertEqual(
            Counter(r["decision"] for r in entries), dict(retain=13, link=5, exclude=3)
        )
        for key, n in [("A", 7), ("B", 16)]:
            self.assertEqual(sum(key in r["query"] for r in entries), n)

    def test_moments(self):
        data = list(summarize())
        self.assertEqual(len(data), 12)
        for r in read("results/ld8.csv"):
            self.assertAlmostEqual(
                float(r["rms"]), float(r["expected_rms"]), delta=0.012
            )
            self.assertAlmostEqual(
                float(r["corr"]), float(r["expected_corr"]), delta=0.002
            )
        self.assertEqual(
            [d["median"] for d in data if d["phase"] == "independent"], [180, 57, 3]
        )
        for a, b in zip(data[4:8], data[8:], strict=True):
            self.assertEqual(a["expected_corr"], b["expected_corr"])
            self.assertEqual(a["expected_rms"], b["expected_rms"])


class TailTests(unittest.TestCase):
    def test_reference(self):
        rows = read("results/tails8.csv")
        self.assertEqual(
            [float(r["expected_exits_per_1000"]) for r in rows],
            [186.68308, 62.01916, 3.73413],
        )

    def test_discrete_ties(self):
        try:
            import numpy as np
        except ModuleNotFoundError:
            self.skipTest("requires NumPy")
        from tails8 import tail, decile

        self.assertAlmostEqual(tail([2], [0.1], 0), 0)
        self.assertAlmostEqual(tail([-2], [0.1], 0), 0)
        # 0.04 above the threshold and 0.24 exactly tied.
        np.testing.assert_allclose(
            decile(np.arange(3), np.array([0.72, 0.24, 0.04])), [0, 0.25, 1]
        )
        from ld8 import covariance

        sites = [("1", 10), ("1", 10), ("2", 10)]
        c = covariance(np.array([0.2, 0.3, 0.4]), [1, -1, 1], sites, 10)
        self.assertAlmostEqual(c[0, 1], -0.12)
        self.assertEqual(c[0, 2], 0)
        self.assertAlmostEqual(c[1, 1], 0.42)


class Kit(unittest.TestCase):
    def setUp(self):
        self.k = trusted_kit()
        data, self.sha = self.k.dataset()
        self.c = data["cases"][0]
        self.entry = dict(
            self.k.template(self.c, self.sha),
            method="kit-replay",
            verdict="reproduced",
            observed=self.k.classify(self.c),
            evidence_ids=["m1"],
            evidence_summary="Replayed the synthetic case for testing.",
            limitations="Simulation only",
        )

    def test_materialized(self):
        site = Path("site")
        manifest = self.k.load(site / "manifest.json")
        for name, sha in manifest["files"].items():
            self.assertEqual(digest(site / name), sha)
        self.assertEqual(
            [self.k.load(site / r["input"]) for r in manifest["cases"]], list(cases())
        )
        self.assertEqual(self.k.dataset()[0]["cases"], list(cases()))
        self.assertEqual(
            self.k.load(site / manifest["schema"]), schema(list(cases()), self.sha)
        )
        with (
            tempfile.TemporaryDirectory() as td,
            zipfile.ZipFile(site / manifest["download"]) as archive,
        ):
            self.assertEqual(
                sorted(archive.namelist()),
                sorted(
                    "scorecheck-kit/" + name
                    for name in [
                        "scorecheck.py",
                        "benchmark.json",
                        "README.md",
                        "finding.schema.json",
                        "LICENSE",
                    ]
                ),
            )
            for name in archive.namelist():
                self.assertEqual(
                    archive.read(name), (site / "kit" / Path(name).name).read_bytes()
                )
            archive.extractall(td)
            folder = Path(td) / "scorecheck-kit"
            (folder / "finding.json").write_text(json.dumps(self.entry))
            out = subprocess.check_output(
                [
                    sys.executable,
                    "-I",
                    "scorecheck.py",
                    "check",
                    "terms-01",
                    "finding.json",
                ],
                cwd=folder,
            )
            self.assertTrue(json.loads(out)["valid"])

    def test_disagreement_and_rejection(self):
        def check(**kw):
            return self.k.validate(dict(self.entry, **kw), self.c, self.sha)

        self.assertEqual(check()["matching"], 4)
        self.entry["observed"]["m1"] = "same"
        self.assertEqual(check(verdict="disputed")["disagreeing_ids"], ["m1"])
        for kw in [
            {},
            dict(verdict="disputed", evidence_ids=["m2"]),
            dict(benchmark_sha256="0" * 64),
            dict(private="x"),
            dict(observed={}),
            dict(evidence_ids=[[]]),
            dict(method="fake"),
            dict(limitations=""),
        ]:
            with self.assertRaises(ValueError):
                self.k.validate(
                    dict(self.entry, verdict="unresolved") | kw if kw else self.entry,
                    self.c,
                    self.sha,
                )
        with self.assertRaises(ValueError):
            self.k.unique([("x", 1), ("x", 2)])

    def test_proposed_diff(self):
        with tempfile.TemporaryDirectory() as td:

            def git(*args):
                return (
                    subprocess.check_output(
                        [
                            "git",
                            "-c",
                            "user.name=Test",
                            "-c",
                            "user.email=test@example.invalid",
                            "-c",
                            "commit.gpgSign=false",
                            *args,
                        ],
                        cwd=td,
                    )
                    .decode()
                    .strip()
                )

            git("init", "-q", "--object-format=sha1")
            git("commit", "--allow-empty", "-qm", "base")
            base = git("rev-parse", "HEAD")
            p = Path(td) / "findings"
            p.mkdir()
            (p / "case-1.json").write_text(json.dumps(self.entry))
            git("add", "findings")
            git("commit", "-qm", "finding")
            good = git("rev-parse", "HEAD")
            (p / "additional.json").write_text("{}")
            git("add", "findings")
            git("commit", "-qm", "extra")
            bad = git("rev-parse", "HEAD")
            git("checkout", "-q", base)
            self.assertEqual(review(good, td)["matching"], 4)
            with self.assertRaises(ValueError):
                review(bad, td)
