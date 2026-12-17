import json
import subprocess
import tempfile
import unittest
import sys
import gzip
import csv
import zlib
from unittest.mock import patch
from pathlib import Path
from collections import Counter
from expansion import read
from wave9 import frame, plan
from identity9 import spell, alternatives, matches
from validation9 import sample, estimate, interval, cdf
from check_pr8 import trusted_kit, review
from history9 import history


class Evidence(unittest.TestCase):
    def test_sampling(self):
        jobs = plan()
        inv, old = frame()
        ids = {r["id"] for r in jobs}
        self.assertEqual(len(ids), 40)
        self.assertFalse(ids.intersection(old))
        self.assertTrue(
            all(inv[i]["partition"] in ("development", "unassigned") for i in ids)
        )
        self.assertEqual(sum(int(r["declared"]) for r in jobs), 151643328)
        self.assertEqual(len({r["publication"] for r in jobs[:16]}), 16)

    def test_reconciliation(self):
        audited = read("results/wave9.csv")
        verified = read("results/recheck9.csv")
        totals = read("results/coverage9.csv")[-1]
        self.assertEqual([r["id"] for r in audited], [r["id"] for r in plan()])
        prior = read("results/coverage8.csv")[-1]
        for row, check in zip(audited, verified, strict=True):
            self.assertEqual(row["id"], check["id"])
            self.assertEqual(row["original_rows"], check["rows_each"])
            self.assertEqual(row["GRCh37_rows"], check["rows_each"])
            self.assertEqual(len(row["original_sha256"]), 64)
            self.assertEqual(len(row["GRCh37_sha256"]), 64)
        self.assertEqual(totals["compared"], "2118")
        self.assertEqual(totals["reserved"], "1005")
        self.assertEqual(
            int(totals["review"]),
            int(prior["review"]) + sum(r["review"] == "yes" for r in audited),
        )
        n = sum(int(r["rows_each"]) for r in verified)
        self.assertGreaterEqual(n + int(prior["original_observed"]), 250000000)
        for k in ("original_observed", "harmonized_observed"):
            self.assertEqual(int(totals[k]), n + int(prior[k]))
        pos = read("results/positions9.csv")
        self.assertEqual(len(pos), sum(int(r["position_spellings"]) for r in verified))
        self.assertEqual(
            {r["original"] for r in pos if r["id"] == "PGS004941"},
            {"72000000", "77000000"},
        )

    def test_sequence(self):
        self.assertEqual(spell("CT", 2, "", "T"), "CTT")
        self.assertIsNone(spell("CT", -1, "T", ""))
        self.assertIsNone(spell("CT", 3, "", "G"))
        self.assertIsNone(spell("CT", 0, "T", "C"))
        self.assertEqual(alternatives("GAAA", 0, ["G", "GA"]), {"GAA", "GAAAA"})
        self.assertEqual(
            matches(
                "GAAA",
                0,
                ["G", "GA"],
                [
                    ("shift", 2, 3, "A", ","),
                    ("bad", 2, 3, "G", ","),
                    ("ins", 4, 4, "", "A,"),
                    ("snv", 2, 3, "A", "T,"),
                ],
            ),
            {"shift", "ins"},
        )

    def test_targets(self):
        rows = read("results/identity9.csv")
        self.assertEqual(len(rows), 21)
        declared = [r for r in rows if r["declared"] == "1"]
        self.assertEqual(len(declared), 9)
        self.assertTrue(
            all(r["submitted_match"] == "0" and r["candidates"] for r in declared)
        )
        ncbi = read("results/candidates9.csv")
        self.assertEqual(
            {(r["row"], r["candidates"]) for r in declared},
            {(r["row"], r["candidate"]) for r in ncbi},
        )
        self.assertTrue(all(r["supported_length_changes"] for r in ncbi))
        self.assertEqual(sum("|" in r["supported_length_changes"] for r in ncbi), 5)
        negative = [r for r in read("results/shifted9.csv") if int(r["offset"])]
        self.assertEqual(len(negative), 72)
        self.assertEqual(sum(int(r["same_candidate"]) for r in negative), 0)

    def test_empty_positions(self):
        from recheck9 import publish_positions

        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / "out.csv"
            publish_positions(p, read("results/positions9.csv"))
            self.assertTrue(read(p))
            publish_positions(p, [])
            self.assertEqual(read(p), [])
            self.assertTrue(p.read_text().startswith("id,ordinal,"))

    def test_diagnostics(self):
        from recheck9 import same_position

        self.assertTrue(same_position("72000000", "7.2e+07"))
        for a, b in [
            ("12", "12.5"),
            ("1.1", "1.10"),
            ("0", "0.00"),
            ("NaN", "NaN"),
            ("2", "3"),
            ("", "0"),
        ]:
            self.assertFalse(same_position(a, b))
        controls = read("results/controls9.csv")
        self.assertEqual(len(controls), 171)
        self.assertTrue(
            all(
                r["submitted_match"] == "1" and r["other_matches"] == "0"
                for r in controls
            )
        )

    def test_literature(self):
        data = read("results/prior9.csv")
        self.assertEqual(len({r["accession"] for r in data}), 28)
        self.assertEqual(
            Counter(r["decision"] for r in data), dict(retain=16, exclude=5, link=7)
        )
        self.assertEqual(sum(len(r["query"]) for r in data), 34)


class Study(unittest.TestCase):
    def test_both_builds(self):
        from validation9 import screen

        with tempfile.TemporaryDirectory() as td:
            files = [Path(td) / f"{k}.gz" for k in (37, 38)]
            for label in (37, 38):
                for truth in (37, 38):
                    for k, path in zip((37, 38), files):
                        with gzip.open(path, "wt") as f:
                            f.write(
                                f"#HmPOS_build=GRCh{k}\n#genome_build=GRCh{label}\n#pgs_id=PGS000001\n#pgp_id=PGP000001\n#variants_number=20\nrsID\tchr_name\tchr_position\thm_source\thm_rsID\thm_chr\thm_pos\n"
                            )
                            for j in range(20):
                                f.write(
                                    f"rs{j + 1}\t1\t{truth + j}\tENSEMBL\trs{j + 1}\t1\t{k + j}\n"
                                )
                    self.assertEqual(
                        screen(*files, "PGS000001"),
                        "alert" if label != truth else "negative",
                    )
                    self.assertEqual(screen(*files, "PGS000002"), "abstain")

    def test_unreadable(self):
        from validation9 import screen

        for error in (csv.Error("malformed input"), zlib.error("compressed stream")):
            with patch("buildcheck.inspect", side_effect=error):
                self.assertEqual(screen("left", "right", "score"), "abstain")

    def test_intervals(self):
        self.assertEqual(interval(5, 5, 2), (2, 2))
        self.assertEqual(interval(1000, 120, 60), (413, 587))
        for N in range(1, 13):
            for n in range(1, N + 1):
                bounds = [interval(N, n, x) for x in range(n + 1)]
                for K in range(N + 1):
                    coverage = sum(
                        cdf(N, K, n, x) - cdf(N, K, n, x - 1)
                        for x, (a, b) in enumerate(bounds)
                        if a <= K <= b
                    )
                    self.assertGreaterEqual(coverage, 0.95 - 1e-12)

    def test_selection(self):
        frame = [dict(family=str(i), stratum="alert") for i in range(121)]
        draw = list(sample(frame, "sealed"))
        self.assertEqual(draw, list(sample(list(reversed(frame)), "sealed")))
        self.assertEqual(len(draw), 120)
        labels = {r["family"]: "unresolved" for r in draw}
        (result,) = estimate(draw, labels, frame=frame, seed="sealed")
        self.assertEqual(
            (result["conditional"], result["sample_lower"], result["sample_upper"]),
            (None, 0, 1),
        )
        self.assertEqual(
            (
                result["adjudicability"],
                result["population_lower95"],
                result["population_upper95"],
            ),
            (0, 0, 1),
        )
        with self.assertRaises(ValueError):
            estimate(
                draw,
                labels,
                frame=frame + [dict(family="other", stratum="abstain")],
                seed="sealed",
            )
        labels[draw[0]["family"]] = "conflict"
        labels[draw[1]["family"]] = "agreement"
        self.assertEqual(
            estimate(draw, labels, frame=frame, seed="sealed")[0]["conditional"], 0.5
        )
        with self.assertRaises(ValueError):
            estimate(draw, {}, frame=frame, seed="sealed")
        with self.assertRaises(ValueError):
            list(sample(frame + frame, "seed"))


class Contribution(unittest.TestCase):
    def test_cases(self):
        k = trusted_kit()
        cases = {r["id"]: r for r in k.dataset()[0]["cases"]}
        self.assertEqual(sum(len(c["rows"]) for c in cases.values()), 42)
        for name, expected in [
            (
                "position-text-01",
                "spelling identical changed spelling invalid invalid invalid invalid invalid",
            ),
            ("counts-01", "agree header inventory both unassessed agree"),
            (
                "edits-01",
                "equivalent different invalid equivalent different equivalent invalid",
            ),
            (
                "alleles-02",
                "unassessed complement_only compatible incompatible different_class compatible",
            ),
        ]:
            self.assertEqual(list(k.classify(cases[name]).values()), expected.split())

    def test_workflow(self):
        with tempfile.TemporaryDirectory() as tmp:

            def git(*args):
                return (
                    subprocess.check_output(
                        [
                            "git",
                            "-c",
                            "user.name=Fixture",
                            "-c",
                            "user.email=fixture@example.invalid",
                            "-c",
                            "commit.gpgSign=false",
                            *args,
                        ],
                        cwd=tmp,
                    )
                    .decode()
                    .strip()
                )

            git("init", "-q", "--object-format=sha1")
            git("commit", "-qm", "base", "--allow-empty")
            base = git("rev-parse", "HEAD")
            k = trusted_kit()
            data, sha = k.dataset()
            case = next(r for r in data["cases"] if r["id"] == "counts-01")
            labels = k.classify(case)
            labels["c2"] = "agree"
            entry = dict(
                k.template(case, sha),
                observed=labels,
                evidence_ids=["c2"],
                method="kit-replay",
                verdict="disputed",
                evidence_summary="Synthetic intentional disagreement with header precedence.",
                limitations="No external evidence.",
            )
            path = Path(tmp) / "findings/counts-01-test.json"
            path.parent.mkdir()
            path.write_text(json.dumps(entry))
            git("add", "findings")
            git("commit", "-qm", "fixture")
            head = git("rev-parse", "HEAD")
            receipt = review(head, tmp, base)
            script = Path("history9.py").resolve()
            args = [sys.executable, "-I", str(script), head, "--base", base]
            log = json.loads(
                subprocess.check_output(
                    [*args, "received", "--reason", "Synthetic CLI demonstration."],
                    cwd=tmp,
                )
            )
            replay = json.loads(
                subprocess.check_output([*args, "--expected-tip", log["tip"]], cwd=tmp)
            )
            self.assertEqual(log, replay)
            self.assertEqual(receipt["disagreeing_ids"], ["c2"])
            root = Path(tmp) / "history"
            reason = "Synthetic test only."
            initial = history(receipt, root, "received", reason)
            with self.assertRaises(ValueError):
                history(receipt, root, "received", reason)
            history(receipt, root, "needs-evidence", reason, initial["tip"])
            with self.assertRaises(ValueError):
                history(receipt, root, "supported", reason, initial["tip"])
            history(receipt, root, "unresolved", reason)
            with self.assertRaises(ValueError):
                history(receipt, root, "supported", reason)
            history(receipt, root, "reopened", reason)
            final = history(receipt, root, "not-supported", reason)
            self.assertEqual(len(final["events"]), 5)
            self.assertEqual(history(receipt, root, expected_tip=final["tip"]), final)
            first = next(root.rglob("000001.json"))
            first.write_text(first.read_text().replace("Synthetic", "Altered"))
            with self.assertRaises(ValueError):
                history(receipt, root)
