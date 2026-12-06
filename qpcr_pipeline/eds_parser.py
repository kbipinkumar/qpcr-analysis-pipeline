"""Parse Applied Biosystems QuantStudio .eds archives (Spec v2.0.0 JSON & v1.3.x XML/text)."""

import json
import logging
from pathlib import Path
from typing import Dict, List, Optional, Set, Tuple
import zipfile

import numpy as np

from qpcr_pipeline.eds_params import DEFAULT_EDS_PARAMS, EdsAnalysisParams
from qpcr_pipeline.eds_v1_parser import _epoch_ms_to_iso, _parse_eds_v1, _parse_num_series
from qpcr_pipeline.thresholds import DEFAULT_THRESHOLDS, QCThresholds

logger = logging.getLogger("qpcr_pipeline")


def derive_eds_n_cycles(analysis: Dict) -> Optional[int]:
    """Derive maximum cycle count from QuantStudio v2 amplification arrays."""
    max_len = 0
    for wr in analysis.get("wellResults", []):
        for rr in wr.get("reactionResults", []):
            amp = rr.get("amplificationResult", {})
            arr = amp.get("deltaRn", amp.get("rn", []))
            if arr is not None:
                max_len = max(max_len, len(arr))
    return max_len if max_len > 0 else None


def _parse_eds_v2(
    zf: zipfile.ZipFile,
    names: Set[str],
    eds_path: Path,
    default_temp: float,
    thresholds: QCThresholds,
) -> Tuple[Dict, List[Dict]]:
    summary = json.loads(zf.read("summary.json"))
    run_sum = json.loads(zf.read("run/run_summary.json")) if "run/run_summary.json" in names else {}
    plate = json.loads(zf.read("setup/plate_setup.json")) if "setup/plate_setup.json" in names else {}
    analysis = json.loads(zf.read("primary/analysis_result.json")) if "primary/analysis_result.json" in names else {}
    multi = json.loads(zf.read("primary/multicomponent_data.json")) if "primary/multicomponent_data.json" in names else {}

    warnings: List[str] = []
    n_cycles = derive_eds_n_cycles(analysis)
    if n_cycles is None:
        msg = "Could not derive n_cycles from v2 primary/analysis_result.json amplification arrays."
        logger.warning(msg)
        warnings.append(msg)

    meta = {
        "source_type": "eds",
        "eds_spec_version": "2.0.0",
        "experiment_id": summary.get("experimentName", eds_path.stem),
        "run_id": summary.get("runStatus", ""),
        "instrument": f"{summary.get('instrumentType', '')} ({summary.get('blockType', '')})".strip(),
        "date_made": str(run_sum.get("startTime", "")),
        "date_updated": str(run_sum.get("endTime", "")),
        "plate_format": summary.get("blockType", "384-well"),
        "software": "QuantStudio Design & Analysis v2",
        "bg_method": "QuantStudio Baseline",
        "cq_method": "Relative Threshold / Ct",
        "thermal_protocol": eds_path.name,
        "lid_temp_c": "105",
        "row_temp_map": {},
        "n_cycles": n_cycles,
        "warnings": warnings,
    }

    n_cols = 24 if "384" in meta["plate_format"] else 12
    setup_by_idx = {w["index"]: w for w in plate.get("wells", [])}
    bubble_by_idx = {w["wellIndex"]: w.get("bubbleFound", False) for w in multi.get("wellData", [])}

    wells: List[Dict] = []
    for wr in analysis.get("wellResults", []):
        idx = wr["wellIndex"]
        row_ch = chr(65 + idx // n_cols)
        col_idx = (idx % n_cols) + 1
        well = f"{row_ch}{col_idx}"
        sw = setup_by_idx.get(idx, {})
        sample = sw.get("sampleName", "Unknown")

        for rr in wr.get("reactionResults", []):
            target = rr.get("targetName", "Target")
            amp = rr.get("amplificationResult", {})
            melt = rr.get("meltResult", {})
            raw_cq = amp.get("cq", -1.0)
            cq = float(raw_cq) if (raw_cq is not None and float(raw_cq) > 0) else np.nan
            drn = np.array(amp.get("deltaRn", amp.get("rn", [])), dtype=float)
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
                "Annealing_Temp_C": default_temp,
                "Template": sample,
                "Cq": cq,
                "Cq_Adj": thresholds.undetermined_cq if np.isnan(cq) else cq,
                "Amplified": not np.isnan(cq),
                "Max_RFU": float(np.max(drn)) if len(drn) else np.nan,
                "End_RFU": float(drn[-1]) if len(drn) else np.nan,
                "Min_RFU": float(np.min(drn)) if len(drn) else np.nan,
                "Tm_C": tm_peak,
                "Melt_Peak_dFdT": float(np.max(dflt)) if len(dflt) else np.nan,
                "Bubble_Found": bubble_by_idx.get(idx, False),
                "cycs": cycs,
                "fls": drn,
                "tmps": tmps,
                "dflt": dflt,
            })

    return meta, wells


def parse_eds(
    eds_path: Path,
    default_temp: float = 62.0,
    thresholds: Optional[QCThresholds] = None,
    params: Optional[EdsAnalysisParams] = None,
) -> Tuple[Dict, List[Dict]]:
    """Extract metadata and per-well amplification/melt data from QuantStudio .eds (v1 or v2)."""
    if thresholds is None:
        thresholds = DEFAULT_THRESHOLDS
    if params is None:
        params = DEFAULT_EDS_PARAMS
    with zipfile.ZipFile(eds_path, "r") as zf:
        names = set(zf.namelist())
        if "apldbio/sds/experiment.xml" in names:
            return _parse_eds_v1(zf, eds_path, default_temp=default_temp, thresholds=thresholds, params=params)
        if "summary.json" not in names:
            raise ValueError(f"Unsupported .eds version in {eds_path.name}")
        return _parse_eds_v2(zf, names, eds_path, default_temp=default_temp, thresholds=thresholds)


__all__ = [
    "DEFAULT_EDS_PARAMS",
    "EdsAnalysisParams",
    "derive_eds_n_cycles",
    "parse_eds",
    "_epoch_ms_to_iso",
    "_parse_eds_v1",
    "_parse_num_series",
]
