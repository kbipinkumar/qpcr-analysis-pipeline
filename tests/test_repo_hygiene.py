"""Repository hygiene checks to ensure run files and example data stay untracked."""

from pathlib import Path
import subprocess

import pytest


def test_no_run_files_or_example_data_tracked():
    repo_root = Path(__file__).resolve().parent.parent
    try:
        res = subprocess.run(
            ["git", "ls-files"],
            cwd=repo_root, capture_output=True, text=True, check=False,
        )
    except OSError:
        pytest.skip("git executable unavailable")

    if res.returncode != 0:
        pytest.skip("not inside a git repository")

    violations = []
    for raw_path in res.stdout.splitlines():
        rel = raw_path.strip()
        if not rel:
            continue
        lower_rel = rel.lower()
        parts = [p.lower() for p in Path(rel).parts]
        if lower_rel.endswith((".eds", ".rdml")) or "example data" in parts:
            violations.append(rel)

    assert not violations, f"Tracked run/example files are forbidden: {violations}"
