"""Atomic file writing and preflight writability checks."""

import math
import os
from pathlib import Path
import re
import stat
import tempfile
import threading
from typing import Any, Dict, Iterable, List, Optional, Tuple

from qpcr_pipeline.errors import InputError

_UMASK_LOCK = threading.Lock()

STAGE_CHECK_DIRS: Dict[str, Tuple[str, ...]] = {
    "analyze": ("csv",),
    "plots": ("csv", "png", "svg"),
    "pptx": ("csv", "png", "svg", "pptx"),
    "reports": ("csv", "markdown", "latex", "typst", "pdf", "png", "svg", "pptx"),
    "all": ("csv", "markdown", "latex", "typst", "pdf", "png", "svg", "pptx"),
}


def _default_file_mode() -> int:
    """Return standard 0o666 file mode masked by the process umask."""
    with _UMASK_LOCK:
        umask = os.umask(0o022)
        os.umask(umask)
    return 0o666 & ~umask


def atomic_write_text(target: Path, content: str) -> None:
    """Write UTF-8 text atomically via a temporary file in the same directory."""
    tmp_path: Optional[Path] = None
    try:
        target.parent.mkdir(parents=True, exist_ok=True)
        target_mode = stat.S_IMODE(target.stat().st_mode) if target.exists() else _default_file_mode()
        tmp_fd, tmp_name = tempfile.mkstemp(prefix=f".{target.name}.", suffix=".tmp", dir=target.parent)
        tmp_path = Path(tmp_name)
    except PermissionError as exc:
        if tmp_path is not None:
            tmp_path.unlink(missing_ok=True)
        raise InputError(f"Cannot write to output directory '{target.parent}': {exc}") from exc

    try:
        with os.fdopen(tmp_fd, "w", encoding="utf-8", newline="") as fh:
            fh.write(content)
        os.chmod(tmp_path, target_mode)
        os.replace(tmp_path, target)
    except PermissionError as exc:
        tmp_path.unlink(missing_ok=True)
        raise InputError(f"Cannot overwrite locked file '{target}': {exc}; close it in Excel and rerun.") from exc
    except OSError:
        tmp_path.unlink(missing_ok=True)
        raise


_UNSAFE_FILENAME_RE = re.compile(r'[<>:"/\\|?*\x00-\x1f]')


def safe_filename_part(name: str) -> str:
    """Sanitize a dynamic label (e.g. oligo name) for safe filenames on Windows and Linux."""
    cleaned = _UNSAFE_FILENAME_RE.sub("_", str(name)).rstrip(". ")
    return cleaned or "unnamed"


def format_meta_value(val: Any, default: str = "not recorded") -> str:
    """Format a metadata value for display, returning ``default`` when None or blank."""
    if val is None:
        return default
    if isinstance(val, float) and math.isnan(val):
        return default
    s = str(val).strip()
    return s if s else default


def format_temp_label(temp: Any, unit: str = "°C") -> str:
    """Format an annealing temperature for display, returning 'n/a' when missing/NaN."""
    if temp is None:
        return "n/a"
    try:
        f = float(temp)
    except (TypeError, ValueError):
        return "n/a"
    if math.isnan(f):
        return "n/a"
    val = int(f) if f.is_integer() else f
    return f"{val} {unit}".strip() if unit else str(val)


def unique_temps_sorted(values: Iterable[Any]) -> List[float]:
    """Return sorted unique finite temperatures, with a single trailing NaN if any NaN is present."""
    finite: List[float] = []
    has_nan = False
    for v in values:
        if v is None:
            has_nan = True
            continue
        f = float(v)
        if math.isnan(f):
            has_nan = True
        elif f not in finite:
            finite.append(f)
    finite.sort()
    if has_nan:
        finite.append(float("nan"))
    return finite


def preflight_output_dirs(dirs: Dict[str, Path], stage: str, pdf_engine: Optional[str] = None) -> None:
    """Probe existing files in stage output directories for write locks before generating anything."""
    dir_keys = STAGE_CHECK_DIRS.get(stage, tuple(dirs.keys()))
    if pdf_engine == "typst":
        dir_keys = tuple(k for k in dir_keys if k != "latex")
    elif pdf_engine == "pdflatex":
        dir_keys = tuple(k for k in dir_keys if k != "typst")
    locked: List[str] = []
    for key in dir_keys:
        d = dirs.get(key)
        if d is None or not d.exists():
            continue
        for p in sorted(d.rglob("*")):
            if not p.is_file() or p.name == "provenance.json":
                continue
            try:
                with open(p, "ab"):
                    pass
            except PermissionError:
                locked.append(str(p))

    if locked:
        raise InputError(
            f"Cannot overwrite locked output file(s): {', '.join(locked)}; "
            "close the program holding them and rerun."
        )
