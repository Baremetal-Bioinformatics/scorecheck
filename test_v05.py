import csv
import unittest
from collections import Counter

from audit5 import LIPIDS, assemble, band, coverage, panel
from build import prepare_report
from expansion import plan, read
from mapping5 import extract


class ExpansionTests(unittest.TestCase):
    def test_eligible(self):
        new = list(plan())
        self.assertEqual(len(new), 1109)
        self.assertTrue(
            all(
                x["partition"] in ["unassigned", "development"]
                and int(x["declared"]) <= 20000
                for x in new
            )
        )
        prior = {
            x["id"] for m in ("files", "large") for x in read("results/" + m + ".csv")
        }
        self.assertFalse(prior.intersection(r["id"] for r in new))

    def test_mapping(self):
        with self.assertRaises(ValueError):
            extract(dict(name="rsA", mappings=[]), "rsA")
        records = read("results/mapping5.csv")
        self.assertEqual(
            [r["rsID"] for r in records if r["coordinate_check"] == "conflict"],
            ["rs2046210"],
        )

    def test_blinded(self):
        with open("results/blind5.tsv") as f:
            rows = list(csv.DictReader(f, delimiter="\t"))
        self.assertEqual(Counter(r["label"] for r in rows), {"review": 12, "clear": 8})
        checks = {
            r["id"]: r
            for wave in ("files", "large")
            for r in read("results/" + wave + ".csv")
        }
        structural = {
            r["id"] for r in checks.values() if r["original_checks"] != "clear"
        }
        self.assertEqual(
            {
                r["id"]
                for r in rows
                if r["label"] == "review" and "special model" not in r["source_notes"]
            },
            structural,
        )

    def test_coverage(self):
        inv, reports = assemble()
        stats = list(coverage(inv, reports))
        for row in stats:
            self.assertEqual(
                row["inventory"],
                row["reserved"]
                + row["unselected"]
                + row["incomplete"]
                + row["compared"],
            )
            if row["upper_bound"].isdigit():
                self.assertEqual(row["unselected"], 0)
        self.assertEqual(stats[-1]["compared"], sum(r["compared"] for r in stats[:-1]))
        self.assertEqual(stats[-1]["selected"], 2006)
        self.assertEqual(
            [{k: str(v) for k, v in r.items()} for r in stats],
            read("results/coverage.csv"),
        )
        selection = panel(reports)
        self.assertEqual(selection, panel(dict(reversed(list(reports.items())))))
        ids = {r["id"] for r in selection}
        self.assertTrue(LIPIDS <= ids)
        for r in reports.values():
            if r["review"] == "yes" and r["comparison"] not in (
                "incomplete",
                "malformed",
            ):
                self.assertIn(r["id"], ids)
        for s in selection:
            r = reports[s["id"]]
            self.assertEqual(band(int(r["declared"])), s["band"])
            b = prepare_report(r, True)
            self.assertFalse(
                set(b) & {"original_checks", "review", "comparison", "reason", "rank"}
            )
            self.assertEqual(b["result_id"], prepare_report(r)["result_id"])

    def test_conflicting_positions(self):
        from collisions import split_loci

        row = dict(rsID="rs1", chr_name="6", chr_position="24", hm_chr="6", hm_pos="23")
        other = dict(row, rsID="rs2")
        self.assertFalse(split_loci([row, other, dict(other, hm_pos="")]))
        self.assertFalse(split_loci([row, dict(row, hm_pos="25")]))
        self.assertEqual(
            list(split_loci([row, dict(other, hm_pos="25")])), [("6", "24")]
        )

    def test_declared_count_discrepancy(self):
        rows = read("results/triad.csv")
        self.assertEqual({r["kind"] for r in rows}, {"original", "GRCh37", "GRCh38"})
        pair = next(r for r in read("results/expansion.csv") if r["id"] == "PGS019768")
        for r in rows:
            self.assertEqual(
                (r["declared"], r["observed"], r["missing_weight_rows"]),
                ("141", "40", "40"),
            )
            if r["kind"] != "GRCh38":
                self.assertEqual(r["sha256"], pair[r["kind"] + "_sha256"])
