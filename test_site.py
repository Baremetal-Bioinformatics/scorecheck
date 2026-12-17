"""Check what the public site would serve."""

import itertools
import json
import re
import unittest
import zipfile
from collections import Counter
from html.parser import HTMLParser
from pathlib import Path
from urllib.parse import urlsplit

from expansion import read

SITE = Path("site")
IGNORED = {
    line
    for line in (SITE / ".assetsignore").read_text().splitlines()
    if line and not line.startswith("#")
}
# Scores the written pages may name. Extend this on purpose, not by accident. The
# lookup data covers every Catalog score and has its own tests in test_lookup.py.
NAMED = {"PGS000718", "PGS004912"}


def served():
    for p in sorted(SITE.rglob("*")):
        parts = p.relative_to(SITE).parts
        if p.is_file() and p.name not in (".assetsignore", "_headers") and not IGNORED & set(parts):
            yield p


def texts():
    for p in served():
        if p.is_relative_to(SITE / "scores/data"):
            continue
        if p.suffix == ".zip":
            with zipfile.ZipFile(p) as z:
                for name in z.namelist():
                    yield f"{p}:{name}", z.read(name).decode()
        else:
            yield str(p), p.read_text()


class Links(HTMLParser):
    def __init__(self, page):
        super().__init__()
        self.ids, self.urls = set(), []
        self.feed(page.read_text())

    def handle_starttag(self, tag, attrs):
        a = dict(attrs)
        self.ids.add(a.get("id"))
        self.urls += [a[k] for k in ("href", "src") if a.get(k)]


class PublicSite(unittest.TestCase):
    def test_served_files(self):
        manifest = json.loads((SITE / "manifest.json").read_text())
        self.assertEqual(
            [p.name for p in served() if p.suffix == ".zip"], [manifest["download"]]
        )
        for name in manifest["files"]:
            self.assertIn(SITE / name, set(served()))

    def test_wording(self):
        for name, text in texts():
            with self.subTest(name):
                self.assertNotRegex(
                    text,
                    r"(?i)private (validation|repository|preview|research|review)"
                    r"|\bprivate, |noindex|analytics",
                )
                self.assertLessEqual(set(re.findall(r"PGS\d{6}", text)), NAMED)

    def test_links(self):
        for page in SITE.rglob("*.html"):
            links = Links(page)
            for url in links.urls:
                part = urlsplit(url)
                if part.scheme:
                    self.assertEqual(part.scheme, "https", url)
                elif part.path:
                    target = (page.parent / part.path).resolve()
                    self.assertIn(target, {p.resolve() for p in served()}, url)
                else:
                    self.assertIn(part.fragment, links.ids, url)
        for name in ("llms.txt", "kit/README.md"):
            for url in re.findall(r"\]\(([^)]+)\)", (SITE / name).read_text()):
                if not urlsplit(url).scheme:
                    self.assertTrue((SITE / name).parent.joinpath(url).exists(), url)

    def test_numbers(self):
        """The front page repeats figures from the result tables."""
        page = (SITE / "index.html").read_text()
        total = read("results/coverage9.csv")[-1]
        self.assertIn(f"{int(total['compared']):,} scores", page)
        self.assertIn(f"{int(total['original_observed']) // 10**6} million rows", page)
        self.assertIn(f"{total['review']} needed review", page)
        build = {r["id"]: r for r in read("results/assembly7.csv")}["PGS000718"]
        self.assertEqual(build["call"], "GRCh37")
        self.assertEqual(build["matches37"], build["informative"])
        self.assertIn(f"all {build['matches37']} positions", page)
        tests = [
            r for r in read("results/challenge11.csv") if r["positions"] in ("37", "38")
        ]
        for pair in itertools.product(("37", "38"), repeat=2):
            rows = [r for r in tests if (r["positions"], r["declared"]) == pair]
            expected = "negative" if pair[0] == pair[1] else "alert"
            counts = Counter(r["screen"] for r in rows)
            self.assertEqual(counts, {expected: 8, "abstain": 12}, pair)
        self.assertIn("in 20 scores to a known build", page)
        self.assertIn("expected answer for 8", page)
        self.assertIn("the other 12", page)


if __name__ == "__main__":
    unittest.main()
