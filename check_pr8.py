"""Validate a proposed finding from Git objects in a trusted base checkout."""

from pathlib import Path
import hashlib
import sys
import subprocess
import re
import json
import importlib.util
import tempfile


def trusted_kit():
    path = Path(__file__).resolve().parent / "site/kit/scorecheck.py"
    spec = importlib.util.spec_from_file_location("trusted_kit", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def review(head, repo=".", base="HEAD"):
    if not re.fullmatch("[0-9a-f]{40}", head):
        raise ValueError("Supply a full commit SHA")

    if base != "HEAD" and not re.fullmatch("[0-9a-f]{40}", base):
        raise ValueError("Invalid base")

    def git(*args):
        return subprocess.check_output(["git", *args], cwd=repo)

    # No contributor checkout, external diff, or worktree filters.
    base = git("rev-parse", "--verify", base + "^{commit}").decode().strip()
    diff = git(
        "diff",
        "--no-ext-diff",
        "--no-textconv",
        "--no-renames",
        "--raw",
        "--no-abbrev",
        "-z",
        base + "..." + head,
        "--",
    )
    match = re.fullmatch(
        rb":000000 100644 0{40} ([0-9a-f]{40}) A\x00findings/[a-z0-9][a-z0-9_-]{0,79}\.json\x00",
        diff,
    )
    if not match:
        raise ValueError("Expected exactly one new regular findings JSON")
    oid = match[1].decode()
    if int(git("cat-file", "-s", oid)) > 200000:
        raise ValueError("Oversized finding")
    kit = trusted_kit()
    data, sha = kit.dataset()
    with tempfile.TemporaryDirectory() as td:
        path = Path(td) / "finding.json"
        raw = git("cat-file", "blob", oid)
        path.write_bytes(raw)
        row = kit.load(path)
    if not isinstance(row, dict):
        raise ValueError("Expected finding object")
    for case in data["cases"]:
        if case["id"] == row.get("case"):
            return dict(
                base=base,
                head=head,
                finding_sha256=hashlib.sha256(raw).hexdigest(),
                benchmark=sha,
                method=row.get("method"),
                verdict=row.get("verdict"),
                **kit.validate(row, case, sha),
            )
    raise ValueError("Unknown case")


if __name__ == "__main__":
    try:
        print(json.dumps(review(sys.argv[1]), indent=2))
    except (
        ValueError,
        TypeError,
        IndexError,
        RecursionError,
        subprocess.CalledProcessError,
    ):
        raise SystemExit(
            "Finding check failed. Check the diff, schema and benchmark version."
        )
