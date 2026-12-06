"""Optional qslib telemetry extraction for QuantStudio .eds files."""

import importlib
import importlib.metadata
import logging
from pathlib import Path
from typing import Any, Dict, List, Optional

from qpcr_pipeline.errors import InputError

logger = logging.getLogger("qpcr_pipeline")


def _to_iso_or_str(val: Any) -> Optional[str]:
    if val is None:
        return None
    if hasattr(val, "isoformat"):
        return val.isoformat()
    return str(val)


def _float_or_none(val: Any) -> Optional[float]:
    if val is None:
        return None
    try:
        f = float(val)
        return None if f != f else f
    except (TypeError, ValueError):
        return None


def _qslib_version(mod: Any) -> Optional[str]:
    ver = getattr(mod, "__version__", None)
    if ver:
        return str(ver)
    try:
        return importlib.metadata.version("qslib")
    except importlib.metadata.PackageNotFoundError:
        return None


def extract_telemetry(eds_path: Path, meta: Dict[str, Any]) -> Dict[str, Any]:
    """Extract instrument telemetry from an .eds file via optional qslib."""
    if eds_path.suffix.lower() != ".eds":
        raise InputError("--telemetry on requires an .eds input file.")

    try:
        qslib = importlib.import_module("qslib")
    except ImportError as exc:
        raise InputError(
            "Telemetry requires the optional 'qslib' package (pip install -e .[telemetry])."
        ) from exc

    exp_cls = getattr(qslib, "Experiment", None)
    if exp_cls is None or not hasattr(exp_cls, "from_file"):
        raise InputError("Installed 'qslib' module does not expose Experiment.from_file.")

    try:
        exp = exp_cls.from_file(str(eds_path))
    except Exception as exc:
        raise InputError(f"qslib failed to load '{eds_path.name}': {exc}") from exc

    warnings_out: List[str] = []

    def _warn(msg: str) -> None:
        logger.warning("%s", msg)
        warnings_out.append(msg)

    result: Dict[str, Any] = {
        "qslib_version": _qslib_version(qslib),
        "activestarttime": _to_iso_or_str(getattr(exp, "activestarttime", None)),
        "activeendtime": _to_iso_or_str(getattr(exp, "activeendtime", None)),
        "duration_seconds": None,
        "cover_temp_c": None,
        "meta_lid_temp_c": _float_or_none(meta.get("lid_temp_c")),
        "cover_vs_meta_lid_delta_c": None,
        "sample_temp_c": None,
        "block_temp_c": None,
        "max_abs_sample_block_diff_c": None,
        "stages": [],
        "event_count": None,
        "filter_data_rows": None,
        "filter_sets": [],
        "warnings": warnings_out,
    }

    temps = getattr(exp, "temperatures", None)
    if temps is None or not hasattr(temps, "columns"):
        _warn("qslib Experiment.temperatures missing or invalid; skipping temperature telemetry.")
    else:
        cols = set(temps.columns)
        if ("time", "seconds") in cols and len(temps) > 0:
            sec_s = temps[("time", "seconds")].dropna()
            if len(sec_s) > 0:
                result["duration_seconds"] = round(float(sec_s.max() - sec_s.min()), 3)
        else:
            _warn("qslib temperatures missing ('time', 'seconds'); duration skipped.")

        if ("other", "cover") in cols and len(temps) > 0:
            cov = temps[("other", "cover")].dropna()
            if len(cov) > 0:
                cov_med = float(cov.median())
                result["cover_temp_c"] = {
                    "min": round(float(cov.min()), 3),
                    "max": round(float(cov.max()), 3),
                    "median": round(cov_med, 3),
                }
                if result["meta_lid_temp_c"] is not None:
                    result["cover_vs_meta_lid_delta_c"] = round(abs(cov_med - result["meta_lid_temp_c"]), 3)
        else:
            _warn("qslib temperatures missing ('other', 'cover'); cover temperature skipped.")

        has_samp = ("sample", "avg") in cols and len(temps) > 0
        has_blk = ("block", "avg") in cols and len(temps) > 0
        if has_samp:
            samp = temps[("sample", "avg")].dropna()
            if len(samp) > 0:
                result["sample_temp_c"] = {"min": round(float(samp.min()), 3), "max": round(float(samp.max()), 3)}
        if has_blk:
            blk = temps[("block", "avg")].dropna()
            if len(blk) > 0:
                result["block_temp_c"] = {"min": round(float(blk.min()), 3), "max": round(float(blk.max()), 3)}
        if has_samp and has_blk:
            diff = (temps[("sample", "avg")] - temps[("block", "avg")]).abs().dropna()
            if len(diff) > 0:
                result["max_abs_sample_block_diff_c"] = round(float(diff.max()), 3)
        elif not has_samp or not has_blk:
            _warn("qslib temperatures missing ('sample', 'avg') or ('block', 'avg'); block tracking skipped.")

    stages = getattr(exp, "stages", None)
    req_stage_cols = {"stage_index", "stage_name", "start_seconds", "end_seconds"}
    if stages is None or not hasattr(stages, "columns"):
        _warn("qslib Experiment.stages missing or invalid; skipping stage telemetry.")
    elif not req_stage_cols.issubset(set(stages.columns)):
        _warn("qslib Experiment.stages missing expected columns; skipping stage telemetry.")
    else:
        rows = stages.to_dicts() if hasattr(stages, "to_dicts") else []
        for r in rows:
            s_sec = _float_or_none(r.get("start_seconds"))
            e_sec = _float_or_none(r.get("end_seconds"))
            dur = round(e_sec - s_sec, 3) if (s_sec is not None and e_sec is not None) else None
            result["stages"].append({
                "stage_index": r.get("stage_index"),
                "stage_name": r.get("stage_name"),
                "start_seconds": s_sec,
                "end_seconds": e_sec,
                "duration_seconds": dur,
            })

    events = getattr(exp, "events", None)
    if events is None:
        _warn("qslib Experiment.events missing; event count skipped.")
    else:
        result["event_count"] = int(len(events))

    fdata = getattr(exp, "filter_data", None)
    if fdata is None:
        _warn("qslib Experiment.filter_data missing; filter data telemetry skipped.")
    else:
        result["filter_data_rows"] = int(len(fdata))
        idx = getattr(fdata, "index", None)
        if idx is not None and hasattr(idx, "names") and "filter_set" in idx.names:
            fsets = idx.get_level_values("filter_set").unique().tolist()
            result["filter_sets"] = sorted(str(x) for x in fsets)

    return result
