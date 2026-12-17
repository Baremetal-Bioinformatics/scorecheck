"""Check the score lookup data against the result tables."""

import json
import re
import unittest
from pathlib import Path

import lookup
from expansion import read

SITE = Path("site")


def flagged(checks, name):
    return {
        i for i, c in checks.items() if c.get(name, {}).get("status") == "needs review"
    }


class Lookup(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.index = json.loads((lookup.OUT / "index.json").read_text())
        cls.scores = {}
        for p in lookup.OUT.glob("PGS*.json"):
            shard = json.loads(p.read_text())
            assert all(i[:6] == p.stem for i in shard)
            cls.scores |= shard
        cls.checks = {i: m["checks"] for i, m in cls.scores.items() if m["checks"]}

    def test_every_score_once(self):
        inventory = {r["id"]: r for r in read("results/inventory.csv")}
        self.assertEqual(set(self.scores), set(inventory))
        self.assertEqual(set(self.index["scores"]), set(inventory))
        for i, m in self.scores.items():
            self.assertEqual(m["publication"], inventory[i]["publication"])
            self.assertEqual(m["variants"], int(inventory[i]["declared"]))
            self.assertIn(m["publication"], self.index["publications"])

    def test_results_match_tables(self):
        """Rebuild every result from results/ and compare."""
        fresh = lookup.assess({i: m["build"] for i, m in self.scores.items()})
        self.assertEqual(self.checks, json.loads(json.dumps(fresh)))
        for i, row in self.index["scores"].items():
            self.assertEqual(row[3], lookup.codes(self.checks.get(i, {})), i)

    def test_statuses(self):
        """Recount the results without using the build script."""
        files = [r for t in lookup.FILES for r in read(f"results/{t}.csv")]
        self.assertEqual(
            flagged(self.checks, "file"),
            {r["id"] for r in files if r["review"] == "yes"},
        )
        self.assertEqual(sum("file" in c for c in self.checks.values()), len(files))
        build = {r["id"]: r["call"] for r in read("results/assembly7.csv")}
        # Both state a GRCh37-family build and their positions match GRCh38.
        self.assertEqual(flagged(self.checks, "build"), {"PGS000340", "PGS003403"})
        for i, called in build.items():
            answered = self.checks[i]["build"]["status"] != "no answer"
            self.assertEqual(answered, called in ("GRCh37", "GRCh38"), i)
        self.assertEqual(
            flagged(self.checks, "direction"),
            {
                r["id"]
                for r in read("results/coordinates.csv")
                if r["primary"] == "review"
            },
        )

    def test_flags_are_explained(self):
        for i, checks in self.checks.items():
            for name, r in checks.items():
                self.assertTrue(Path(r["table"]).exists() and Path(r["log"]).exists())
                self.assertEqual(r["status"] == "needs review", "why" in r, (i, name))
                self.assertNotRegex(
                    r["summary"] + r.get("why", "") + r.get("note", ""),
                    r"(?i)\b(error|wrong|incorrect|mistake|fault|bad|fail\w*)\b",
                )

    def test_counts_on_pages(self):
        front = (SITE / "index.html").read_text()
        self.assertIn(f"context for {len(self.scores):,} scores", front)
        self.assertIn(f"results for {len(self.checks):,} of them", front)
        page = (SITE / "scores/index.html").read_text()
        for day in ("24 November 2026", "14 December 2026"):
            self.assertIn(day, page)
        self.assertEqual(self.index["catalog_release"], "2026-11-24")
        self.assertEqual(self.index["checked"], "2026-12-14")

    def test_kept_out_of_search(self):
        rules = re.findall(
            r"^(/\S*)\n  X-Robots-Tag: noindex$",
            (SITE / "_headers").read_text(),
            re.M,
        )
        self.assertEqual(rules, ["/scores/*"])

    def test_page_adds_text_safely(self):
        code = (SITE / "scores/lookup.js").read_text()
        self.assertNotRegex(
            code, r"innerHTML|outerHTML|insertAdjacentHTML|document\.write"
        )
        self.assertEqual(
            set(re.findall(r'(\w+): \["', code)) & set(lookup.CHECKS),
            set(lookup.CHECKS),
        )

    @unittest.skipUnless(
        all(Path(p).exists() for p in lookup.SOURCES), "Local Catalog metadata absent"
    )
    def test_rebuild(self):
        files = lookup.build()
        self.assertEqual(set(files), {p.name for p in lookup.OUT.iterdir()})
        for name, text in files.items():
            self.assertEqual((lookup.OUT / name).read_text(), text, name)


if __name__ == "__main__":
    unittest.main()
