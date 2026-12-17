import csv
import tempfile
import unittest
from pathlib import Path

from benchmark import challenges
from build import prepare_report
from observatory import ARCHIVE, inspect_file, partitions
from prsqc import audit
from replay import replay


needs_archive = unittest.skipUnless(ARCHIVE.exists(), "Local pilot archive absent")


class Study(unittest.TestCase):
    @needs_archive
    def test_regression(self):
        self.assertEqual(replay(), (256, 273829))

    @needs_archive
    def test_split(self):
        candidates, seen = partitions()
        held = {i: p for i, (p, t) in candidates.items() if p not in seen}
        self.assertEqual(
            (len(candidates), len(held), len(set(held.values()))), (398, 95, 42)
        )
        with open("results/inventory.csv") as f:
            rows = list(csv.DictReader(f))
        self.assertEqual(len(set(r["id"] for r in rows)), 7037)
        for r in rows:
            if r["publication"] in set(held.values()):
                self.assertIn(r["partition"], ("reserved", "reserved_relative"))
        self.assertEqual(
            {r["id"]: r["publication"] for r in rows if r["partition"] == "reserved"},
            held,
        )

    def test_height_fixture(self):
        from height import run
        from prsqc import digest

        with open("results/height.csv") as f:
            table = list(csv.DictReader(f))
        self.assertEqual(len(table), 6)
        self.assertEqual(
            {r["registry_sha256"] for r in table}, {digest("registry.toml")}
        )
        if not Path("cache/height.gz").exists():
            self.skipTest("Optional pinned height files absent")
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)
            (out / "inventory.csv").write_bytes(
                Path("results/inventory.csv").read_bytes()
            )
            run(out=out)
            self.assertEqual(
                (out / "height.csv").read_bytes(),
                Path("results/height.csv").read_bytes(),
            )

    def test_challenges(self):
        data = {
            (m, n): (k, v, result, delta)
            for _, m, n, k, v, result, delta in challenges()
        }
        for n in [0, 1, 5, 10, 25, 50, 89, 90, 100]:
            self.assertEqual(
                data["flip", n], (100, n, "review" if n >= 90 else "below", False)
            )
        self.assertEqual(data["drop", 91], (9, 0, "sparse", True))
        self.assertEqual(data["swap", 100], (100, 100, "review", False))
        for mode in ("recode", "scale"):
            self.assertEqual(data[mode, 100], (100, 0, "below", False))
        self.assertEqual(data["position", 100], (0, 0, "sparse", False))

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.path = Path(tmp.name) / "test.tsv"
        self.source = Path("examples/score.tsv").read_text()

    def check_score(self, s, policy="primary", **opts):
        self.path.write_text(s)
        d = audit(
            self.path, "examples/reference.tsv", "Demo", "GRCh37", policy=policy, **opts
        )
        self.assertEqual(d["primary_n"] + sum(d["exclusions"].values()), d["observed"])
        return d

    def test_modes(self):
        s = self.source.replace("rsID", "hm_rsID")
        self.assertEqual(self.check_score(s)["primary_n"], 0)
        self.assertEqual(self.check_score(s, "generic")["primary_n"], 12)
        self.assertEqual(
            self.check_score(s.replace("hm_rsID", "ignored"), "coordinate")[
                "primary_n"
            ],
            12,
        )
        self.assertEqual(
            self.check_score(s.replace("test1\t", "other\t"), "coordinate")[
                "exclusions"
            ]["id_conflict"],
            1,
        )

    def test_duplicates(self):
        s = self.source + self.source.splitlines()[-1] + "\n"
        self.assertEqual(self.check_score(s)["primary_n"], 11)
        self.assertEqual(
            self.check_score(s, "coordinate")["exclusions"]["duplicate"], 2
        )

    def test_reject(self):
        for s in [
            self.source.replace("beta", "NR"),
            self.source.replace("-0.12", "NaN"),
            self.source.replace("rsID", "rsID\trsID"),
            self.source.replace("test1\t", "test1\t\t"),
        ]:
            with self.assertRaises(ValueError):
                self.check_score(s)
        self.assertEqual(
            self.check_score(self.source.replace("beta", "NR"), confirm_nr=True)[
                "primary_n"
            ],
            12,
        )

    def test_blind(self):
        d = self.check_score(self.source)
        b = prepare_report(d, True)
        self.assertEqual(b["result_id"], prepare_report(d)["result_id"])
        self.assertFalse(b["evidence"])
        self.assertFalse(
            {"primary_n", "direction", "primary_inverse", "exclusions"} & b.keys()
        )
        self.assertNotEqual(
            b["result_id"], prepare_report(dict(d, protocol="changed"))["result_id"]
        )

    def test_structure(self):
        self.path.write_text(
            self.source.replace("genome_build", "HmPOS_build").replace("-0.12", "NaN")
        )
        self.assertEqual(inspect_file(self.path, "DEMO", 12), (12, "nonfinite=12"))
