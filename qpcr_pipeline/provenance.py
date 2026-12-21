"""Run provenance collection, hashing, and footer formatting."""

from dataclasses import asdict
from datetime import datetime, timezone
import hashlib
import importlib.metadata
import json
import logging
import os
from pathlib import Path
import platform
import re
import subprocess
from typing import Any, Dict, List, Optional

import qpcr_pipeline
from qpcr_pipeline.thresholds import DEFAULT_THRESHOLDS, QCThresholds

logger = logging.getLogger("qpcr_pipeline")

PACKAGE_NAME = "qpcr-analysis-pipeline"
ENV_PACKAGES = ("numpy", "pandas", "matplotlib", "openpyxl", "python-pptx", "pillow", "scipy")


def sha256_file(path: Path, chunk_size: int = 65536) -> str:
    """Compute hex SHA-256 digest of a file using chunked reads."""
    h = hashlib.sha256()
    with path.open("rb") as fh:
        while True:
            chunk = fh.read(chunk_size)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def _pkg_version(name: str, fallback: Optional[str] = None) -> Optional[str]:
    try:
        return importlib.metadata.version(name)
    except importlib.metadata.PackageNotFoundError:
        return fallback


def compute_source_hash(root: Path) -> Dict[str, Any]:
    """Return deterministic per-file SHA-256 map and tree SHA-256 over *.py under root."""
    files: Dict[str, str] = {}
    root_abs = root.resolve()
    candidates = []
    for p in root_abs.rglob("*.py"):
        rel = p.relative_to(root_abs)
        if "__pycache__" in rel.parts or rel.as_posix() == "_version.py" or not p.is_file():
            continue
        candidates.append((rel.as_posix(), p))

    candidates.sort(key=lambda item: item[0])
    tree_hasher = hashlib.sha256()
    for rel_posix, path in candidates:
        f_sha = sha256_file(path)
        files[rel_posix] = f_sha
        tree_hasher.update(f"{rel_posix}\0{f_sha}\n".encode("utf-8"))

    return {"files": files, "tree_sha256": tree_hasher.hexdigest()}


def _parse_git_describe_version(desc: Optional[str]) -> Optional[str]:
    """Convert `git describe --tags --long --dirty` output into a PEP 440 version string."""
    if not desc:
        return None
    m = re.match(r"^v?(.+?)-(\d+)-g([0-9a-f]+)(-dirty)?$", desc.strip())
    if not m:
        return None
    base, dist_s, sha, dirty = m.groups()
    dist = int(dist_s)
    if dist == 0:
        return f"{base}+dirty" if dirty else base
    suffix = f"g{sha}.dirty" if dirty else f"g{sha}"
    return f"{base}.post{dist}+{suffix}"


def get_pipeline_info() -> Dict[str, Any]:
    """Return pipeline package name, version, source hash, and git state (never raises)."""
    fallback_version = _pkg_version(PACKAGE_NAME, fallback=getattr(qpcr_pipeline, "__version__", "0.0.0.dev0"))
    pkg_dir = Path(qpcr_pipeline.__file__).resolve().parent
    repo_root = Path(__file__).resolve().parent.parent
    git_commit: Optional[str] = None
    git_dirty: Optional[bool] = None
    git_tag: Optional[str] = None
    git_describe: Optional[str] = None
    git_diff_sha256: Optional[str] = None
    git_reason: Optional[str] = None

    try:
        git_env = dict(os.environ)
        git_env["GIT_CEILING_DIRECTORIES"] = str(repo_root.parent)
        rev = subprocess.run(
            ["git", "rev-parse", "HEAD"],
            cwd=repo_root, env=git_env, capture_output=True, text=True, check=False,
        )
        if rev.returncode != 0:
            git_reason = (rev.stderr or rev.stdout or "not a git repository").strip()
        else:
            git_commit = rev.stdout.strip()
            st = subprocess.run(
                ["git", "status", "--porcelain"],
                cwd=repo_root, env=git_env, capture_output=True, text=True, check=False,
            )
            if st.returncode == 0:
                git_dirty = bool(st.stdout.strip())
                if git_dirty:
                    diff_res = subprocess.run(
                        ["git", "diff", "HEAD"],
                        cwd=repo_root, env=git_env, capture_output=True, check=False,
                    )
                    if diff_res.returncode == 0:
                        git_diff_sha256 = hashlib.sha256(diff_res.stdout).hexdigest()
            else:
                git_reason = (st.stderr or "git status failed").strip()

            desc_res = subprocess.run(
                ["git", "describe", "--tags", "--always", "--dirty", "--long"],
                cwd=repo_root, env=git_env, capture_output=True, text=True, check=False,
            )
            if desc_res.returncode == 0:
                git_describe = desc_res.stdout.strip() or None

            tag_res = subprocess.run(
                ["git", "describe", "--tags", "--exact-match"],
                cwd=repo_root, env=git_env, capture_output=True, text=True, check=False,
            )
            if tag_res.returncode == 0:
                git_tag = tag_res.stdout.strip() or None
    except (OSError, subprocess.SubprocessError) as exc:
        git_reason = f"git unavailable: {exc}"

    version = _parse_git_describe_version(git_describe) or fallback_version
    return {
        "name": PACKAGE_NAME,
        "version": version,
        "source": compute_source_hash(pkg_dir),
        "git_commit": git_commit,
        "git_tag": git_tag,
        "git_describe": git_describe,
        "git_dirty": git_dirty,
        "git_diff_sha256": git_diff_sha256,
        "git_reason": git_reason,
    }


def get_environment_info(include_pdflatex: bool, include_typst: bool = False) -> Dict[str, Any]:
    """Collect Python, OS, dependency versions, and optional pdflatex/typst versions."""
    pdflatex_ver: Optional[str] = None
    if include_pdflatex:
        try:
            res = subprocess.run(
                ["pdflatex", "--version"],
                capture_output=True, text=True, check=False,
            )
            lines = [ln.strip() for ln in (res.stdout or "").splitlines() if ln.strip()]
            pdflatex_ver = lines[0] if lines else None
        except (OSError, subprocess.SubprocessError):
            pdflatex_ver = None

    typst_ver: Optional[str] = None
    if include_typst:
        try:
            res = subprocess.run(
                ["typst", "--version"],
                capture_output=True, text=True, check=False,
            )
            lines = [ln.strip() for ln in (res.stdout or "").splitlines() if ln.strip()]
            typst_ver = lines[0] if lines else None
        except (OSError, subprocess.SubprocessError):
            typst_ver = None

    return {
        "python": platform.python_version(),
        "platform": platform.platform(),
        "packages": {pkg: _pkg_version(pkg) for pkg in ENV_PACKAGES},
        "pdflatex": pdflatex_ver,
        "typst": typst_ver,
    }


def describe_input(path: Optional[Path]) -> Dict[str, Any]:
    """Describe an input file's path, SHA-256, size, and resolution status."""
    if path is None:
        return {"path": None, "sha256": None, "size_bytes": None, "status": "not_provided"}
    if not path.exists():
        return {"path": str(path), "sha256": None, "size_bytes": None, "status": "not_found"}
    return {
        "path": str(path),
        "sha256": sha256_file(path),
        "size_bytes": path.stat().st_size,
        "status": "used",
    }


def format_provenance_footer(pipeline_info: Dict[str, Any], input_sha256: str) -> str:
    """Build the single-line human-readable provenance footer string."""
    commit = pipeline_info.get("git_commit")
    if commit:
        dirty = "-dirty" if pipeline_info.get("git_dirty") else ""
        commit_tag = f"{commit[:7]}{dirty}"
    else:
        commit_tag = "no-git"
    src_sha = (pipeline_info.get("source") or {}).get("tree_sha256", "")
    return (
        f"Generated by {pipeline_info['name']} v{pipeline_info['version']} "
        f"({commit_tag}) — src {src_sha[:8]} — input SHA-256 {input_sha256[:12]} — see provenance.json"
    )


def build_provenance(
    pipeline_info: Dict[str, Any],
    environment_info: Dict[str, Any],
    argv: List[str],
    resolved_args: Dict[str, Any],
    stage: str,
    operator: str,
    operator_source: str,
    inputs: Dict[str, Dict[str, Any]],
    warnings: List[str],
    stale_files: List[str],
    out_root: Path,
    written_files: List[Path],
    thresholds: QCThresholds = DEFAULT_THRESHOLDS,
    n_cycles: Optional[int] = None,
    status: str = "complete",
    error: Optional[Dict[str, str]] = None,
    timestamp_utc: Optional[str] = None,
    analysis_params: Optional[Dict[str, Any]] = None,
    run_file_metadata_sources: Optional[Dict[str, str]] = None,
    cq_source_counts: Optional[Dict[str, int]] = None,
    omitted_wells_excluded: Optional[int] = None,
    classification_params: Optional[Dict[str, Any]] = None,
    layout_params: Optional[Dict[str, Any]] = None,
    crossvalidation: Optional[Dict[str, Any]] = None,
    telemetry: Optional[Dict[str, Any]] = None,
    task_values: Optional[Dict[str, int]] = None,
    sample_type_values: Optional[Dict[str, int]] = None,
    curve_id_sources: Optional[Dict[str, str]] = None,
) -> Dict[str, Any]:
    """Assemble the schema_version=3 provenance dictionary."""
    out_resolved = out_root.resolve()
    prov_resolved = (out_resolved / "provenance.json").resolve()
    warnings_out = list(warnings)
    seen = set()
    output_entries = []
    for p in written_files:
        rp = p.resolve()
        if rp == prov_resolved or rp in seen:
            continue
        seen.add(rp)
        rel_path = rp.relative_to(out_resolved).as_posix()
        if not rp.exists():
            msg = f"Expected output file missing when writing provenance: {rel_path}"
            logger.warning(msg)
            warnings_out.append(msg)
            output_entries.append({
                "path": rel_path,
                "sha256": None,
                "size_bytes": None,
                "status": "missing",
            })
            continue
        output_entries.append({
            "path": rel_path,
            "sha256": sha256_file(rp),
            "size_bytes": rp.stat().st_size,
            "status": "written",
        })
    output_entries.sort(key=lambda e: e["path"])

    inputs_out = dict(inputs)
    if run_file_metadata_sources is not None:
        inputs_out["run_file_metadata_sources"] = dict(run_file_metadata_sources)
        assumptions = sorted(
            k for k, src in run_file_metadata_sources.items()
            if src in ("cli", "design_doc", "assumed") or str(src).startswith("assumed:")
        )
        derived_fields = sorted(
            k for k, src in run_file_metadata_sources.items()
            if str(src).startswith("derived:")
        )
    else:
        assumptions = []
        derived_fields = []

    derived_out: Dict[str, Any] = {
        "n_cycles": n_cycles,
        "delta_cq_bound_basis": "n_cycles" if n_cycles is not None else "undetermined_cq_default",
    }
    if cq_source_counts is not None:
        derived_out["cq_source_counts"] = dict(cq_source_counts)
    if omitted_wells_excluded is not None:
        derived_out["omitted_wells_excluded"] = int(omitted_wells_excluded)
    if task_values is not None:
        derived_out["task_values"] = dict(task_values)
    if sample_type_values is not None:
        derived_out["sample_type_values"] = dict(sample_type_values)
    if curve_id_sources is not None:
        derived_out["curve_id_sources"] = dict(curve_id_sources)

    prov = {
        "schema_version": 8,
        "status": status,
        "error": error,
        "pipeline": pipeline_info,
        "environment": environment_info,
        "run": {
            "timestamp_utc": timestamp_utc or datetime.now(timezone.utc).isoformat(),
            "argv": argv,
            "args": resolved_args,
            "stage": stage,
            "operator": {"value": operator, "source": operator_source},
        },
        "inputs": inputs_out,
        "assumptions": assumptions,
        "derived_fields": derived_fields,
        "derived": derived_out,
        "thresholds": asdict(thresholds),
        "warnings": warnings_out,
        "stale_files": list(stale_files),
        "outputs": output_entries,
    }
    if analysis_params is not None:
        prov["analysis_params"] = analysis_params
    if classification_params is not None:
        prov["classification_params"] = classification_params
    if layout_params is not None:
        prov["layout_params"] = layout_params
    if crossvalidation is not None:
        prov["crossvalidation"] = crossvalidation
    if telemetry is not None:
        prov["telemetry"] = telemetry
    return prov


def serialize_provenance(data: Dict[str, Any]) -> str:
    """Serialize provenance dict with sorted keys and 2-space indentation."""
    return json.dumps(data, indent=2, sort_keys=True) + "\n"
