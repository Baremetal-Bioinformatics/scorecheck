"""Local maintainer history. No network, checkout, posting or score changes."""

import argparse
import hashlib
import json
import sys
import subprocess
from pathlib import Path
import importlib.util


def load_validator():
    path = Path(__file__).resolve().with_name("check_pr8.py")
    spec = importlib.util.spec_from_file_location("scorecheck_validator", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


validator = load_validator()

STATES = {
    "received": ("needs-evidence", "supported", "not-supported", "unresolved"),
    "needs-evidence": ("supported", "not-supported", "unresolved"),
    "supported": ("reopened",),
    "not-supported": ("reopened",),
    "unresolved": ("reopened",),
    "reopened": ("needs-evidence", "supported", "not-supported", "unresolved"),
}


def encode(event):
    return (
        json.dumps(event, sort_keys=True, separators=(",", ":"), allow_nan=False) + "\n"
    ).encode()


def fingerprint(obj):
    return hashlib.sha256(encode(obj)).hexdigest()


def build(receipt, previous, status, reason):
    if not previous:
        if status != "received":
            raise ValueError("First event must record receipt")
    elif status not in STATES[previous[-1]["status"]]:
        raise ValueError("Invalid disposition transition")
    if (
        not isinstance(reason, str)
        or not reason.isprintable()
        or not 15 <= len(reason.strip()) <= len(reason) <= 500
    ):
        raise ValueError("Provide a substantive, single-line rationale")
    return dict(
        version=1,
        number=len(previous) + 1,
        receipt=receipt,
        status=status,
        reason=reason,
        previous=fingerprint(previous[-1]) if previous else None,
    )


def history(receipt, root, status=None, reason=None, expected_tip=None):
    directory = (
        Path(root) / receipt["finding_sha256"] / receipt["head"] / receipt["base"]
    )
    events = []
    for path in sorted(directory.glob("*.json")):
        if path.is_symlink() or path.name != f"{len(events) + 1:06}.json":
            raise ValueError("Unexpected history entry")
        entry = validator.trusted_kit().load(path)
        expected = build(receipt, events, entry["status"], entry["reason"])
        if path.read_bytes() != encode(expected):
            raise ValueError("History mismatch")
        events.append(expected)
    if expected_tip and (not events or fingerprint(events[-1]) != expected_tip):
        raise ValueError("Tip mismatch")
    if status:
        event = build(receipt, events, status, reason)
        directory.mkdir(parents=True, exist_ok=True)
        with (directory / f"{len(events) + 1:06}.json").open("xb") as f:
            f.write(encode(event))
        events.append(event)
    return dict(events=events, tip=fingerprint(events[-1]) if events else None)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("head")
    ap.add_argument("status", choices=STATES, nargs="?")
    ap.add_argument("--reason")
    ap.add_argument(
        "--expected-tip", help="Check a previously saved digest before any addition"
    )
    ap.add_argument(
        "--base", default="HEAD", help="Original trusted review base SHA for replay"
    )
    args = ap.parse_intermixed_args()
    receipt = validator.review(args.head, base=args.base)
    root = Path("cache/v9/history")
    print(
        json.dumps(
            history(receipt, root, args.status, args.reason, args.expected_tip),
            indent=2,
        )
    )


if __name__ == "__main__":
    try:
        main()
    except (
        KeyError,
        ValueError,
        TypeError,
        OSError,
        subprocess.CalledProcessError,
        RecursionError,
    ):
        sys.exit(
            "History validation failed. Check the trusted base, finding, transition and reason."
        )
