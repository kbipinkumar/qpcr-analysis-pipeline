"""Fail if parser/threshold/QC modules changed without any accompanying test change."""

import argparse
from pathlib import Path
import subprocess
import sys
from typing import Iterable, List

WATCHED_PREFIXES = (
    "qpcr_pipeline/thresholds.py",
    "qpcr_pipeline/eds_params.py",
    "qpcr_pipeline/qc_metrics.py",
)


def is_watched_code(path: str) -> bool:
    p = path.replace("\\", "/")
    if p in WATCHED_PREFIXES:
        return True
    return p.startswith("qpcr_pipeline/") and "parser" in Path(p).name and p.endswith(".py")


def is_test_file(path: str) -> bool:
    p = path.replace("\\", "/")
    return p.startswith("tests/")


def check_changed_files(changed: Iterable[str]) -> int:
    files = [f.strip() for f in changed if f.strip()]
    watched = [f for f in files if is_watched_code(f)]
    if not watched:
        return 0
    if any(is_test_file(f) for f in files):
        return 0
    print(
        "ERROR: Parser/threshold/QC files changed without any test changes under tests/:\n"
        + "\n".join(f"  - {w}" for w in watched),
        file=sys.stderr,
    )
    return 1


def main(argv: List[str] = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base", required=True, help="Git base ref to diff against (e.g. origin/main)")
    args = parser.parse_args(argv)
    res = subprocess.run(
        ["git", "diff", "--name-only", f"{args.base}...HEAD"],
        capture_output=True, text=True, check=False,
    )
    if res.returncode != 0:
        res = subprocess.run(
            ["git", "diff", "--name-only", args.base, "HEAD"],
            capture_output=True, text=True, check=True,
        )
    return check_changed_files(res.stdout.splitlines())


if __name__ == "__main__":
    raise SystemExit(main())
