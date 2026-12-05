"""Parse Applied Biosystems QuantStudio / ViiA7 .eds archives (Spec v2.0.0 JSON & v1.3.x XML/text)."""

from datetime import datetime, timezone
import json
import logging
from pathlib import Path
from typing import Dict, List, Optional, Set, Tuple
import xml.etree.ElementTree as ET
import zipfile

import numpy as np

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


def _parse_float(val: str) -> float:
    s = (val or "").strip()
    if not s or s.lower() in ("undetermined", "na", "nan"):
        return np.nan
    try:
        num = float(s)
        return num if np.isfinite(num) else np.nan
    except ValueError:
        return np.nan


def _format_epoch_ms(raw: Optional[str]) -> str:
    s = (raw or "").strip()
    if not s or s == "0":
        return ""
    try:
        ms = int(s)
        return datetime.fromtimestamp(ms / 1000.0, tz=timezone.utc).strftime("%Y-%m-%d %H:%M:%S UTC")
    except (ValueError, OSError):
        return s


def _parse_num_series(cells: List[str]) -> List[float]:
    """Parse tab-delimited numeric cells, stripping trailing blanks while preserving interior NaNs."""
    trimmed = list(cells)
    while trimmed and not trimmed[-1].strip():
        trimmed.pop()
    return [_parse_float(x) for x in trimmed]
def _parse_manifest(text: str) -> Dict[str, str]:
    info: Dict[str, str] = {}
    for line in text.splitlines():
        if ":" in line:
            k, v = line.split(":", 1)
            info[k.strip()] = v.strip()
    return info


def _parse_v1_analysis_txt(text: str) -> List[Dict]:
    """Parse apldbio/sds/analysis_result.txt into per-well records."""
    records: List[Dict] = []
    cur: Optional[Dict] = None
    for line in text.splitlines():
        if not line.strip():
            continue
        parts = line.split("\t")
        head = parts[0].strip()
        if head.isdigit():
            cq = _parse_float(parts[4] if len(parts) > 4 else "")
            if not np.isnan(cq) and cq <= 0:
                cq = np.nan
            cur = {
                "well_idx": int(head),
                "sample": (parts[1].strip() if len(parts) > 1 else "") or "Unknown",
                "target": (parts[2].strip() if len(parts) > 2 else "") or "Target",
                "cq": cq,
                "rn": [],
                "drn": [],
            }
            records.append(cur)
        elif cur is not None and head == "Rn values":
            cur["rn"] = _parse_num_series(parts[1:])
        elif cur is not None and head == "Delta Rn values":
            cur["drn"] = _parse_num_series(parts[1:])
    return records


def _parse_v1_melt_txt(text: str) -> Dict[Tuple[int, str], Dict]:
    """Parse apldbio/sds/meltcuve_result.txt keyed by (well_idx, target)."""
    melt_map: Dict[Tuple[int, str], Dict] = {}
    cur: Optional[Dict] = None
    for line in text.splitlines():
        if not line.strip():
            continue
        parts = line.split("\t")
        head = parts[0].strip()
        if head.isdigit():
            tm_vals = [_parse_float(x) for x in parts[4:] if not np.isnan(_parse_float(x))]
            cur = {
                "well_idx": int(head),
                "target": (parts[2].strip() if len(parts) > 2 else "") or "Target",
                "tm": tm_vals[0] if tm_vals else np.nan,
                "tmps": [],
                "dflt": [],
            }
            melt_map[(cur["well_idx"], cur["target"])] = cur
        elif cur is not None and head == "Delta Rn Sample Temperatures":
            cur["tmps"] = _parse_num_series(parts[1:])
        elif cur is not None and head == "Delta Rn values":
            cur["dflt"] = _parse_num_series(parts[1:])
    return melt_map


def _parse_v1_tcprotocol(zf: zipfile.ZipFile, names: Set[str], warnings: List[str]) -> Dict[str, str]:
    info = {"protocol": "", "operator": "", "lid_temp_c": "", "annealing_temp_c": "60.0", "n_cycles": ""}
    if "apldbio/sds/tcprotocol.xml" not in names:
        msg = "tcprotocol.xml missing from v1.x .eds; using default lid/annealing settings."
        logger.warning(msg)
        warnings.append(msg)
        return info

    tc = ET.fromstring(zf.read("apldbio/sds/tcprotocol.xml"))
    info["protocol"] = (tc.findtext("ProtocolName") or "").strip()
    info["operator"] = (tc.findtext("UserName") or "").strip()
    info["lid_temp_c"] = (tc.findtext("CoverTemperature") or "").strip()

    anneal = None
    total_reps = 0
    for st in tc.findall("TCStage"):
        if (st.findtext("StageFlag") or "").strip() == "CYCLING":
            rep_txt = (st.findtext("NumOfRepetitions") or "").strip()
            if rep_txt.isdigit():
                total_reps += int(rep_txt)
            for step in st.findall("TCStep"):
                if (step.findtext("CollectionFlag") or "").strip() == "1":
                    t_val = _parse_float(step.findtext("Temperature") or "")
                    if not np.isnan(t_val):
                        anneal = t_val
    info["n_cycles"] = str(total_reps) if total_reps > 0 else ""
    if anneal is not None:
        info["annealing_temp_c"] = f"{anneal:g}"
    else:
        msg = "No cycling collection temperature found in tcprotocol.xml; defaulting annealing temp to 60.0 °C."
        logger.warning(msg)
        warnings.append(msg)
    return info


def _parse_eds_v1(
    zf: zipfile.ZipFile, names: Set[str], eds_path: Path, thresholds: QCThresholds,
) -> Tuple[Dict, List[Dict]]:
    if "apldbio/sds/analysis_result.txt" not in names:
        raise ValueError(f"Unsupported or unanalyzed v1.x .eds in {eds_path.name} (missing apldbio/sds/analysis_result.txt)")

    warnings: List[str] = []
    exp = ET.fromstring(zf.read("apldbio/sds/experiment.xml"))
    manifest = _parse_manifest(zf.read("apldbio/sds/Manifest.mf").decode("utf-8", errors="replace")) if "apldbio/sds/Manifest.mf" in names else {}
    tc_info = _parse_v1_tcprotocol(zf, names, warnings)

    n_rows, n_cols = 16, 24
    if "apldbio/sds/plate_setup.xml" in names:
        ps = ET.fromstring(zf.read("apldbio/sds/plate_setup.xml"))
        r_txt, c_txt = (ps.findtext("Rows") or "").strip(), (ps.findtext("Columns") or "").strip()
        if r_txt.isdigit() and c_txt.isdigit():
            n_rows, n_cols = int(r_txt), int(c_txt)
        else:
            msg = "plate_setup.xml missing Rows/Columns; defaulting plate format to 16x24 (384-well)."
            logger.warning(msg)
            warnings.append(msg)

    records = _parse_v1_analysis_txt(zf.read("apldbio/sds/analysis_result.txt").decode("utf-8", errors="replace"))
    melt_map: Dict[Tuple[int, str], Dict] = {}
    if "apldbio/sds/meltcuve_result.txt" in names:
        melt_map = _parse_v1_melt_txt(zf.read("apldbio/sds/meltcuve_result.txt").decode("utf-8", errors="replace"))
    else:
        msg = "meltcuve_result.txt missing from v1.x .eds; melt curve data will be unavailable."
        logger.warning(msg)
        warnings.append(msg)

    anneal_temp = float(tc_info["annealing_temp_c"])
    wells: List[Dict] = []
    max_cyc = 0
    for rec in records:
        idx = rec["well_idx"]
        row_ch = chr(65 + idx // n_cols)
        col_idx = (idx % n_cols) + 1
        well = f"{row_ch}{col_idx}"
        drn = np.array(rec["drn"] or rec["rn"], dtype=float)
        cycs = np.arange(1, len(drn) + 1, dtype=float)
        max_cyc = max(max_cyc, len(cycs))

        m = melt_map.get((idx, rec["target"]))
        tmps = np.array(m["tmps"], dtype=float) if m else np.array([], dtype=float)
        dflt = np.array(m["dflt"], dtype=float) if m else np.array([], dtype=float)
        tm_peak = m["tm"] if m else np.nan
        if np.isnan(tm_peak) and len(dflt) and len(tmps) == len(dflt):
            tm_peak = float(tmps[int(np.argmax(dflt))])

        cq = rec["cq"]
        wells.append({
            "Reaction_ID": idx + 1,
            "Well": well,
            "Row": row_ch,
            "Column": col_idx,
            "Oligo_Combination": rec["target"],
            "Annealing_Temp_C": anneal_temp,
            "Template": rec["sample"],
            "Cq": cq,
            "Cq_Adj": thresholds.undetermined_cq if np.isnan(cq) else cq,
            "Amplified": not np.isnan(cq),
            "Max_RFU": float(np.nanmax(drn)) if len(drn) and np.any(~np.isnan(drn)) else np.nan,
            "End_RFU": float(drn[-1]) if len(drn) else np.nan,
            "Min_RFU": float(np.nanmin(drn)) if len(drn) and np.any(~np.isnan(drn)) else np.nan,
            "Tm_C": tm_peak,
            "Melt_Peak_dFdT": float(np.nanmax(dflt)) if len(dflt) and np.any(~np.isnan(dflt)) else np.nan,
            "Bubble_Found": False,
            "cycs": cycs,
            "fls": drn,
            "tmps": tmps,
            "dflt": dflt,
        })

    if max_cyc > 0:
        n_cycles: Optional[int] = max_cyc
    elif tc_info["n_cycles"].isdigit():
        n_cycles = int(tc_info["n_cycles"])
        msg = "Amplification arrays empty in v1.x .eds; derived n_cycles from tcprotocol.xml."
        logger.warning(msg)
        warnings.append(msg)
    else:
        n_cycles = None
    sw_title = manifest.get("Implementation-Title", "Applied Biosystems SDS")
    sw_ver = manifest.get("Implementation-Version", manifest.get("Specification-Version", ""))
    meta = {
        "source_type": "eds",
        "eds_spec_version": manifest.get("Specification-Version", "1.3"),
        "experiment_id": (exp.findtext("Name") or eds_path.stem).strip(),
        "run_id": (exp.findtext("RunState") or "").strip(),
        "experimenter_id": tc_info["operator"],
        "instrument": sw_title,
        "date_made": _format_epoch_ms(exp.findtext("RunStartTime") or exp.findtext("CreatedTime")),
        "date_updated": _format_epoch_ms(exp.findtext("RunEndTime") or exp.findtext("ModifiedTime")),
        "plate_format": f"{n_rows}x{n_cols} ({n_rows * n_cols}-well)",
        "software": f"{sw_title} {sw_ver}".strip(),
        "bg_method": "SDS Baseline",
        "cq_method": "Ct",
        "thermal_protocol": tc_info["protocol"] or eds_path.name,
        "lid_temp_c": tc_info["lid_temp_c"] or "105",
        "row_temp_map": {},
        "n_cycles": n_cycles,
        "warnings": warnings,
    }
    return meta, wells


def _parse_eds_v2(
    zf: zipfile.ZipFile, names: Set[str], eds_path: Path, thresholds: QCThresholds,
) -> Tuple[Dict, List[Dict]]:
    summary = json.loads(zf.read("summary.json"))
    run_sum = json.loads(zf.read("run/run_summary.json")) if "run/run_summary.json" in names else {}
    plate = json.loads(zf.read("setup/plate_setup.json")) if "setup/plate_setup.json" in names else {}
    analysis = json.loads(zf.read("primary/analysis_result.json")) if "primary/analysis_result.json" in names else {}
    multi = json.loads(zf.read("primary/multicomponent_data.json")) if "primary/multicomponent_data.json" in names else {}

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
        "n_cycles": derive_eds_n_cycles(analysis),
        "warnings": [],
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
            tm_peak = float(peaks[0]["temperature"]) if peaks else (float(tmps[np.argmax(dflt)]) if len(dflt) else np.nan)

            wells.append({
                "Reaction_ID": idx + 1,
                "Well": well,
                "Row": row_ch,
                "Column": col_idx,
                "Oligo_Combination": target,
                "Annealing_Temp_C": 60.0,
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


def parse_eds(eds_path: Path, thresholds: QCThresholds = DEFAULT_THRESHOLDS) -> Tuple[Dict, List[Dict]]:
    """Extract metadata and per-well amplification/melt data from QuantStudio .eds (v1.3.x or v2.0.0)."""
    with zipfile.ZipFile(eds_path, "r") as zf:
        names = set(zf.namelist())
        if "summary.json" in names:
            return _parse_eds_v2(zf, names, eds_path, thresholds)
        if "apldbio/sds/experiment.xml" in names:
            return _parse_eds_v1(zf, names, eds_path, thresholds)
        raise ValueError(f"Unsupported .eds version in {eds_path.name} (missing summary.json and apldbio/sds/experiment.xml)")
