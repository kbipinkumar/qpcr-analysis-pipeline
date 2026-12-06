"""Tests for scripts/check_test_delta.py using temporary git repositories."""

import os
from pathlib import Path
import subprocess

from scripts.check_test_delta import main as check_main


def _git(cwd: Path, *args: str) -> None:
    env = dict(os.environ)
    env["GIT_AUTHOR_NAME"] = "Test"
    env["GIT_AUTHOR_EMAIL"] = "test@example.com"
    env["GIT_COMMITTER_NAME"] = "Test"
    env["GIT_COMMITTER_EMAIL"] = "test@example.com"
    subprocess.run(["git", *args], cwd=cwd, env=env, check=True, capture_output=True, text=True)


def test_check_test_delta_fails_without_test_change_and_passes_with_it(tmp_path, monkeypatch):
    _git(tmp_path, "init", "-b", "main")
    (tmp_path / "qpcr_pipeline").mkdir()
    (tmp_path / "tests").mkdir()
    (tmp_path / "qpcr_pipeline" / "eds_parser.py").write_text("x = 1\n", encoding="utf-8")
    (tmp_path / "tests" / "test_eds.py").write_text("def test_ok(): pass\n", encoding="utf-8")
    _git(tmp_path, "add", ".")
    _git(tmp_path, "commit", "-m", "base")

    # Modify parser without modifying tests -> should fail (exit 1)
    (tmp_path / "qpcr_pipeline" / "eds_parser.py").write_text("x = 2\n", encoding="utf-8")
    _git(tmp_path, "add", "qpcr_pipeline/eds_parser.py")
    _git(tmp_path, "commit", "-m", "parser only")

    monkeypatch.chdir(tmp_path)
    assert check_main(["--base", "HEAD~1"]) == 1

    # Add a test change -> diff against base should pass (exit 0)
    (tmp_path / "tests" / "test_eds.py").write_text("def test_ok(): assert True\n", encoding="utf-8")
    _git(tmp_path, "add", "tests/test_eds.py")
    _git(tmp_path, "commit", "-m", "with test")
    assert check_main(["--base", "HEAD~2"]) == 0
