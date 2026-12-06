"""Parse Applied Biosystems QuantStudio .eds archives (Spec v2.0.0 JSON & v1.3.x XML/text)."""

import json
import logging
from pathlib import Path
import re
from typing import Any, Dict, List, Optional, Set, Tuple
import zipfile

import numpy as np

from qpcr_pipeline.eds_params import DEFAULT_EDS_PARAMS, EdsAnalysisParams
from qpcr_pipeline.eds_v1_heuristic import _compute_well_heuristic_cq, _compute_well_melt
from qpcr_pipeline.eds_v1_parser import _epoch_ms_to_iso, _finalize_sources, _parse_eds_v1
from qpcr_pipeline.eds_v1_vendor import (
    _parse_float,
    _parse_num_series,
    _parse_v1_analysis_txt,
    _parse_v1_melt_txt,
    _summarize_cq_crosscheck,
)
from qpcr_pipeline.errors import InputError
from qpcr_pipeline.thresholds import DEFAULT_THRESHOLDS, QCThresholds

logger = logging.getLogger("qpcr_pipeline")

_BLOCK_TYPE_GEOMETRY: Dict[str, Tuple[int, int]] = {
    "48": (6, 8),
    "96": (8, 12),
    "384": (16, 24),
    "1536": (32, 48),
}


def derive_eds_n_cycles(analysis: Dict) -> Optional[int]:
    """Derive maximum cycle count from QuantStudio v2 amplification arrays."""
    max_len = 0
    for wr in analysis.get("wellResults", []):
        for rr in wr.get("reactionResults", []):
            amp = rr.get("amplificationResult", {})
            arr = amp.get("deltaRn") if "deltaRn" in amp else amp.get("rn", [])
            if arr is not None:
                max_len = max(max_len, len(arr))
    return max_len if max_len > 0 else None


def _derive_v2_plate_geometry(plate: Dict[str, Any], summary: Dict[str, Any], eds_path: Path) -> Tuple[int, int]:
    rows = plate.get("rows")
    cols = plate.get("columns")
    if isinstance(rows, int) and isinstance(cols, int) and rows > 0 and cols > 0:
        return rows, cols
    block = str(summary.get("blockType") or "").strip()
    m = re.match(r"^(\d+)-well$", block, re.IGNORECASE)
    if m and m.group(1) in _BLOCK_TYPE_GEOMETRY:
        return _BLOCK_TYPE_GEOMETRY[m.group(1)]
    raise InputError(
        f"Cannot determine plate geometry in {eds_path.name}: "
        "missing setup/plate_setup.json rows/columns and recognised summary.json blockType."
    )


def _parse_eds_v2(
    zf: zipfile.ZipFile,
    names: Set[str],
    eds_path: Path,
    default_temp: Optional[float],
    thresholds: QCThresholds,
    cq_source: str = "auto",
) -> Tuple[Dict, List[Dict]]:
    summary = json.loads(zf.read("summary.json"))
    run_sum = json.loads(zf.read("run/run_summary.json")) if "run/run_summary.json" in names else {}
    run_method = json.loads(zf.read("setup/run_method.json")) if "setup/run_method.json" in names else {}
    plate = json.loads(zf.read("setup/plate_setup.json")) if "setup/plate_setup.json" in names else {}
    analysis = json.loads(zf.read("primary/analysis_result.json")) if "primary/analysis_result.json" in names else {}
    multi = json.loads(zf.read("primary/multicomponent_data.json")) if "primary/multicomponent_data.json" in names else {}

    n_rows, n_cols = _derive_v2_plate_geometry(plate, summary, eds_path)
    warnings: List[str] = []
    msg = "EDS v2 structure is unverified against a real file."
    logger.warning(msg)
    warnings.append(msg)

    n_cycles = derive_eds_n_cycles(analysis)
    if n_cycles is None:
        msg = "Could not derive n_cycles from primary/analysis_result.json amplification arrays."
        logger.warning(msg)
        warnings.append(msg)

    inst_type = str(summary.get("instrumentType") or "").strip()
    block_type = str(summary.get("blockType") or "").strip()
    if inst_type and block_type:
        instrument: Optional[str] = f"{inst_type} ({block_type})"
    elif inst_type:
        instrument = inst_type
    else:
        instrument = None

    lid_raw = run_method.get("coverTemperature")
    lid_temp_c = str(lid_raw).strip() if lid_raw is not None and str(lid_raw).strip() else None
    vol_raw = run_method.get("sampleVolume")
    sample_volume = str(vol_raw).strip() if vol_raw is not None and str(vol_raw).strip() else None
    stages_raw = run_method.get("stages")
    if isinstance(stages_raw, list) and stages_raw:
        thermal_protocol: Optional[str] = json.dumps(stages_raw)
    elif isinstance(stages_raw, str) and stages_raw.strip():
        thermal_protocol = stages_raw.strip()
    else:
        thermal_protocol = None

    meta: Dict[str, Any] = {
        "source_type": "eds",
        "eds_spec_version": str(summary.get("specVersion") or "").strip() or None,
        "experiment_id": str(summary.get("experimentName") or "").strip() or None,
        "run_id": str(summary.get("runStatus") or "").strip() or None,
        "experimenter_id": None,
        "instrument": instrument,
        "date_made": str(run_sum.get("startTime") or "").strip() or None,
        "date_updated": str(run_sum.get("endTime") or "").strip() or None,
        "plate_format": block_type or f"{n_rows}x{n_cols} ({n_rows * n_cols}-well)",
        "software": None,
        "bg_method": None,
        "cq_method": "Cq reported by instrument software",
        "cq_source": "vendor",
        "cq_source_requested": cq_source,
        "thermal_protocol": thermal_protocol,
        "lid_temp_c": lid_temp_c,
        "sample_volume": sample_volume,
        "passive_reference": str(plate.get("passiveReference") or "").strip() or None,
        "instrument_serial": None,
        "firmware": None,
        "row_temp_map": {},
        "n_cycles": n_cycles,
        "warnings": warnings,
    }
    sources = {
        "source_type": "derived:eds_v2_json",
        "eds_spec_version": "file:summary.json#specVersion",
        "experiment_id": "file:summary.json#experimentName",
        "run_id": "file:summary.json#runStatus",
        "experimenter_id": "not_parsed",
        "instrument": "file:summary.json#instrumentType+blockType" if (inst_type and block_type) else "file:summary.json#instrumentType",
        "date_made": "file:run/run_summary.json#startTime",
        "date_updated": "file:run/run_summary.json#endTime",
        "plate_format": "file:summary.json#blockType" if block_type else "derived:rows*columns",
        "software": "not_parsed",
        "bg_method": "not_parsed",
        "cq_method": "derived:v2_analysis_result_json_cq",
        "cq_source": "file:primary/analysis_result.json#cq",
        "cq_source_requested": "cli",
        "thermal_protocol": "file:setup/run_method.json#stages",
        "lid_temp_c": "file:setup/run_method.json#coverTemperature",
        "sample_volume": "file:setup/run_method.json#sampleVolume",
        "passive_reference": "file:setup/plate_setup.json#passiveReference",
        "instrument_serial": "not_parsed",
        "firmware": "not_parsed",
        "n_cycles": "derived:max(len(deltaRn))",
        "annealing_temp_c": "cli" if default_temp is not None else "not_recorded",
    }
    meta["_sources"] = _finalize_sources(meta, sources)
    for key in (
        "experiment_id", "run_id", "instrument", "date_made", "date_updated",
        "thermal_protocol", "lid_temp_c", "sample_volume", "passive_reference",
    ):
        if meta.get(key) is None:
            msg = f"Metadata field '{key}' not recorded in .eds archive."
            logger.warning(msg)
            warnings.append(msg)

    anneal_temp = float(default_temp) if default_temp is not None else np.nan
    setup_by_idx = {w["index"]: w for w in plate.get("wells", [])}
    bubble_by_idx = {w["wellIndex"]: bool(w.get("bubbleFound")) for w in multi.get("wellData", [])}

    wells: List[Dict] = []
    for wr in analysis.get("wellResults", []):
        idx = wr["wellIndex"]
        row_ch = chr(65 + idx // n_cols)
        col_idx = (idx % n_cols) + 1
        well = f"{row_ch}{col_idx}"
        sw = setup_by_idx.get(idx, {})
        sample = sw.get("sampleName") or "Unknown"

        for rr in wr.get("reactionResults", []):
            target = rr.get("targetName") or "Target"
            amp = rr.get("amplificationResult", {})
            melt = rr.get("meltResult", {})
            raw_cq = amp.get("cq")
            cq = float(raw_cq) if (raw_cq is not None and float(raw_cq) > 0) else np.nan
            drn = np.array(amp.get("deltaRn") if "deltaRn" in amp else amp.get("rn", []), dtype=float)
            cycs = np.arange(1, len(drn) + 1, dtype=float)
            tmps = np.array(melt.get("derivativeRnTemperatures", []), dtype=float)
            dflt = np.array(melt.get("derivativeRn", []), dtype=float)
            peaks = melt.get("peaks", [])
            tm_peak = (
                float(peaks[0]["temperature"])
                if peaks
                else (float(tmps[np.argmax(dflt)]) if len(dflt) else np.nan)
            )

            wells.append({
                "Reaction_ID": idx + 1,
                "Well": well,
                "Row": row_ch,
                "Column": col_idx,
                "Oligo_Combination": target,
                "Annealing_Temp_C": anneal_temp,
                "Template": sample,
                "Cq": cq,
                "Cq_Adj": thresholds.undetermined_cq if np.isnan(cq) else cq,
                "Cq_Source": "vendor",
                "Amplified": not np.isnan(cq),
                "Max_RFU": float(np.max(drn)) if len(drn) else np.nan,
                "End_RFU": float(drn[-1]) if len(drn) else np.nan,
                "Min_RFU": float(np.min(drn)) if len(drn) else np.nan,
                "Tm_C": tm_peak,
                "Melt_Peak_dFdT": float(np.max(dflt)) if len(dflt) else np.nan,
                "Bubble_Found": bool(bubble_by_idx.get(idx)),
                "cycs": cycs,
                "fls": drn,
                "tmps": tmps,
                "dflt": dflt,
            })

    return meta, wells


def parse_eds(
    eds_path: Path,
    default_temp: Optional[float] = None,
    thresholds: Optional[QCThresholds] = None,
    params: Optional[EdsAnalysisParams] = None,
    cq_source: str = "auto",
) -> Tuple[Dict, List[Dict]]:
    """Extract metadata and per-well amplification/melt data from QuantStudio .eds (v1 or v2)."""
    if thresholds is None:
        thresholds = DEFAULT_THRESHOLDS
    if params is None:
        params = DEFAULT_EDS_PARAMS
    with zipfile.ZipFile(eds_path, "r") as zf:
        names = set(zf.namelist())
        if "apldbio/sds/experiment.xml" in names:
            return _parse_eds_v1(
                zf, eds_path, default_temp=default_temp, thresholds=thresholds,
                params=params, cq_source=cq_source,
            )
        if "summary.json" not in names:
            raise ValueError(f"Unsupported .eds version in {eds_path.name}")
        return _parse_eds_v2(zf, names, eds_path, default_temp=default_temp, thresholds=thresholds, cq_source=cq_source)


__all__ = [
    "DEFAULT_EDS_PARAMS",
    "EdsAnalysisParams",
    "derive_eds_n_cycles",
    "parse_eds",
    "_compute_well_heuristic_cq",
    "_compute_well_melt",
    "_epoch_ms_to_iso",
    "_parse_eds_v1",
    "_parse_float",
    "_parse_num_series",
    "_parse_v1_analysis_txt",
    "_parse_v1_melt_txt",
    "_summarize_cq_crosscheck",
]
