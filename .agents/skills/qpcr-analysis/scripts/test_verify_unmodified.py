"""Unit tests for verify_unmodified.py covering all exit codes (0, 1, 2, 3)."""

import json
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parent))
import verify_unmodified as vu  # noqa: E402


class TestVerifyUnmodified(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.root = Path(self._tmp.name)
        self.pkg_dir = self.root / "site-packages" / "qpcr_pipeline"
        self.pkg_dir.mkdir(parents=True)
        (self.pkg_dir / "__init__.py").write_text("", encoding="utf-8")
        self.exp_path = self.root / "expected_release.json"

    def tearDown(self):
        self._tmp.cleanup()

    def test_exit_0_ok(self):
        self.exp_path.write_text(
            json.dumps({"version": "1.2.3", "tree_sha256": "abc123", "allow_editable": False}),
            encoding="utf-8",
        )
        code, msg = vu.check(
            self.pkg_dir,
            self.exp_path,
            hash_fn=lambda _p: "abc123",
            version="1.2.3",
            is_editable_fn=lambda: False,
        )
        self.assertEqual(code, 0)
        self.assertIn("1.2.3", msg)
        self.assertIn("abc123", msg)

    def test_exit_1_hash_mismatch(self):
        self.exp_path.write_text(
            json.dumps({"version": "1.2.3", "tree_sha256": "abc123", "allow_editable": False}),
            encoding="utf-8",
        )
        code, msg = vu.check(
            self.pkg_dir,
            self.exp_path,
            hash_fn=lambda _p: "tampered999",
            version="1.2.3",
            is_editable_fn=lambda: False,
        )
        self.assertEqual(code, 1)
        self.assertIn("mismatch", msg)

    def test_exit_2_todo_or_missing(self):
        code_missing, _ = vu.check(
            self.pkg_dir,
            self.exp_path,
            hash_fn=lambda _p: "abc123",
            version="1.2.3",
            is_editable_fn=lambda: False,
        )
        self.assertEqual(code_missing, 2)

        self.exp_path.write_text(
            json.dumps({"version": "TODO", "tree_sha256": "TODO", "allow_editable": False}),
            encoding="utf-8",
        )
        code_todo, _ = vu.check(
            self.pkg_dir,
            self.exp_path,
            hash_fn=lambda _p: "abc123",
            version="1.2.3",
            is_editable_fn=lambda: False,
        )
        self.assertEqual(code_todo, 2)

    def test_exit_3_editable_git_and_direct_url(self):
        self.exp_path.write_text(
            json.dumps({"version": "1.2.3", "tree_sha256": "abc123", "allow_editable": False}),
            encoding="utf-8",
        )
        # Case A: direct_url.json reports editable
        code_du, _ = vu.check(
            self.pkg_dir,
            self.exp_path,
            hash_fn=lambda _p: "abc123",
            version="1.2.3",
            is_editable_fn=lambda: True,
        )
        self.assertEqual(code_du, 3)

        # Case B: package_dir inside a .git work tree
        (self.root / "site-packages" / ".git").mkdir()
        code_git, _ = vu.check(
            self.pkg_dir,
            self.exp_path,
            hash_fn=lambda _p: "abc123",
            version="1.2.3",
            is_editable_fn=lambda: False,
        )
        self.assertEqual(code_git, 3)

        # Case C: allow_editable=True permits it
        self.exp_path.write_text(
            json.dumps({"version": "1.2.3", "tree_sha256": "abc123", "allow_editable": True}),
            encoding="utf-8",
        )
        code_allowed, _ = vu.check(
            self.pkg_dir,
            self.exp_path,
            hash_fn=lambda _p: "abc123",
            version="1.2.3",
            is_editable_fn=lambda: True,
        )
        self.assertEqual(code_allowed, 0)


if __name__ == "__main__":
    unittest.main()
