"""Check saved first passes against data-only proposals in disposable local Git repos."""

import subprocess
from tempfile import TemporaryDirectory
from pathlib import Path
from check_pr8 import review, trusted_kit
from history9 import history
from audit5 import write
from freeze10 import verify
from prsqc import digest

PILOT = Path("cache/v10/pilot")
# First-pass digests received before the contributors opened the offline kit.
FIRST = {
    "alpha": "c5cea50b5647d7268908a270611d96e1ca273feac9296146dc769de0c29ac87f",
    "beta": "2c85cca1ad61e260d7fb226424b5d01f498520061617607eaf5635191e94beba",
    "gamma": "735c8eb331f089d2bd3b74e6c25dce035413477c9d2d915157a0ccc7688f231e",
}
ARCHIVE = "b13b9b96e148de6b415fa5472c886dcdb96004df6430fb8898151cf437f0429f"


def exercise(folder, expected):
    verify()
    if digest(Path("site/scorecheck-kit-1.0.zip")) != ARCHIVE:
        raise ValueError("Changed archive")
    kit = trusted_kit()
    path = folder / "predictions.json"
    if digest(path) != expected:
        raise ValueError("Changed first pass")
    supplied = kit.load(folder / "input.json")
    dataset, sha = kit.dataset()
    if supplied not in dataset["cases"]:
        raise ValueError("Input drift")
    predictions = kit.load(path)
    raw = folder / "finding.json"
    finding = kit.load(raw)
    if finding["observed"] != predictions or finding["method"] != "agent-assisted":
        raise ValueError("Inconsistent submission")
    grade = kit.validate(finding, supplied, sha)
    with TemporaryDirectory() as tmp:

        def git(*args):
            return subprocess.check_output(
                [
                    "git",
                    "-c",
                    "user.name=Simulation",
                    "-c",
                    "user.email=demo@example.invalid",
                    "-c",
                    "commit.gpgSign=false",
                    *args,
                ],
                cwd=tmp,
                text=True,
            ).strip()

        git("init", "-q", "--object-format=sha1")
        git("commit", "-qm", "base", "--allow-empty")
        base = git("rev-parse", "HEAD")
        out = Path(tmp) / "findings" / f"{supplied['id']}-pilot.json"
        out.parent.mkdir()
        out.write_bytes(raw.read_bytes())
        git("add", "findings")
        git("commit", "-qm", "local draft")
        receipt = review(git("rev-parse", "HEAD"), tmp, base)
        if (
            receipt["finding_sha256"] != digest(raw)
            or receipt["matching"] != grade["matching"]
        ):
            raise ValueError("Review mismatch")
        root = Path(tmp) / "history"
        log = history(receipt, root, "received", "Private pilot receipt only.")
        history(receipt, root, expected_tip=log["tip"])
    return dict(
        case=supplied["id"],
        rows=grade["rows"],
        matching=grade["matching"],
        method=finding["method"],
        verdict=finding["verdict"],
        receipt="verified",
        predictions_sha256=expected,
        finding_sha256=digest(raw),
        kit_sha256=ARCHIVE,
    )


if __name__ == "__main__":
    write(
        Path("results/pilot10.csv"), [exercise(PILOT / k, v) for k, v in FIRST.items()]
    )
