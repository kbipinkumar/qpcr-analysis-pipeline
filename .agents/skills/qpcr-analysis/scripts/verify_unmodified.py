"""Verify that the installed qpcr_pipeline package is an unmodified non-editable release."""

import argparse
import importlib.metadata
import json
from pathlib import Path
import sys
from typing import Callable, Optional, Tuple


DEFAULT_EXPECTED_PATH = Path(__file__).resolve().parent.parent / "expected_release.json"


def _is_inside_git_tree(package_dir: Path) -> bool:
    for parent in (package_dir, *package_dir.parents):
        if (parent / ".git").exists():
            return True
    return False


def _default_direct_url_editable() -> bool:
    try:
        dist = importlib.metadata.distribution("qpcr-analysis-pipeline")
        raw = dist.read_text("direct_url.json")
        if not raw:
            return False
        data = json.loads(raw)
        return bool((data.get("dir_info") or {}).get("editable"))
    except Exception:
        return False


def check(
    package_dir: Path,
    expected_path: Path = DEFAULT_EXPECTED_PATH,
    *,
    hash_fn: Optional[Callable[[Path], str]] = None,
    version: Optional[str] = None,
    is_editable_fn: Optional[Callable[[], bool]] = None,
) -> Tuple[int, str]:
    """Check package integrity against expected_release.json.

    Exit codes:
      0: OK
      1: hash or version mismatch
      2: expected_release.json missing or contains TODO values
      3: editable or git-checkout install detected (unless allow_editable is true)
    """
    if not expected_path.is_file():
        return 2, f"ERROR: expected release file not found: {expected_path}"
    try:
        expected = json.loads(expected_path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        return 2, f"ERROR: failed to read {expected_path}: {exc}"

    exp_version = expected.get("version")
    exp_hash = expected.get("tree_sha256")
    allow_editable = bool(expected.get("allow_editable", False))

    if (
        not exp_version
        or not exp_hash
        or str(exp_version).strip() == "TODO"
        or str(exp_hash).strip() == "TODO"
    ):
        return 2, f"ERROR: expected_release.json has TODO or empty fields: {expected_path}"

    editable_check = is_editable_fn if is_editable_fn is not None else _default_direct_url_editable
    if not allow_editable and (_is_inside_git_tree(package_dir) or editable_check()):
        return 3, f"ERROR: editable or git-checkout install detected at {package_dir}"

    if hash_fn is None:
        from qpcr_pipeline.provenance import compute_source_hash

        actual_hash = compute_source_hash(package_dir)["tree_sha256"]
    else:
        actual_hash = hash_fn(package_dir)

    if version is None:
        try:
            actual_version = importlib.metadata.version("qpcr-analysis-pipeline")
        except importlib.metadata.PackageNotFoundError:
            actual_version = "unknown"
    else:
        actual_version = version

    if actual_hash != exp_hash or actual_version != exp_version:
        return (
            1,
            f"ERROR: release mismatch: expected version={exp_version!r} hash={exp_hash!r}, "
            f"got version={actual_version!r} hash={actual_hash!r}",
        )

    return 0, f"OK: qpcr-analysis-pipeline {actual_version} tree_sha256={actual_hash}"


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description="Verify installed qpcr_pipeline release integrity.")
    parser.add_argument(
        "--expected",
        type=Path,
        default=DEFAULT_EXPECTED_PATH,
        help="Path to expected_release.json",
    )
    parser.add_argument(
        "--print-hash",
        action="store_true",
        help="Print current installed version and tree_sha256 and exit 0.",
    )
    args = parser.parse_args(argv)

    import qpcr_pipeline
    from qpcr_pipeline.provenance import compute_source_hash

    pkg_dir = Path(qpcr_pipeline.__file__).resolve().parent
    if args.print_hash:
        tree_hash = compute_source_hash(pkg_dir)["tree_sha256"]
        try:
            ver = importlib.metadata.version("qpcr-analysis-pipeline")
        except importlib.metadata.PackageNotFoundError:
            ver = "unknown"
        print(json.dumps({"version": ver, "tree_sha256": tree_hash}, indent=2))
        return 0

    code, msg = check(pkg_dir, args.expected)
    print(msg)
    return code


if __name__ == "__main__":
    sys.exit(main())
