"""Parse Applied Biosystems QuantStudio / SDS v1.3.x .eds archives."""

from datetime import datetime, timezone
import json
import logging
from pathlib import Path
from typing import Dict, List, Optional, Set, Tuple
import xml.etree.ElementTree as ET
import zipfile

import numpy as np

from qpcr_pipeline.eds_params import DEFAULT_EDS_PARAMS, EdsAnalysisParams
from qpcr_pipeline.thresholds import DEFAULT_THRESHOLDS, QCThresholds

logger = logging.getLogger("qpcr_pipeline")


def _epoch_ms_to_iso(ms_str: str) -> str:
    try:
        ms = int(ms_str)
        return datetime.fromtimestamp(ms / 1000.0, tz=timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    except Exception:
        return ms_str


def _parse_float(val: str) -> float:
    s = (val or "").strip()
    if not s or s.lower() in ("undetermined", "na", "nan"):
        return np.nan
    try:
        num = float(s)
        return num if np.isfinite(num) else np.nan
    except ValueError:
        return np.nan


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
    info = {"protocol": "", "operator": "", "lid_temp_c": "", "annealing_temp_c": "60.0", "n_cycles": "", "stages": ""}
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
    stages = []
    for st in tc.findall("TCStage"):
        stages.append(f"{st.findtext('StageFlag')} x{st.findtext('NumOfRepetitions')}")
        if (st.findtext("StageFlag") or "").strip() == "CYCLING":
            rep_txt = (st.findtext("NumOfRepetitions") or "").strip()
            if rep_txt.isdigit():
                total_reps += int(rep_txt)
            for step in st.findall("TCStep"):
                if (step.findtext("CollectionFlag") or "").strip() == "1":
                    t_val = _parse_float(step.findtext("Temperature") or "")
                    if not np.isnan(t_val):
                        anneal = t_val
    info["stages"] = " | ".join(stages)
    info["n_cycles"] = str(total_reps) if total_reps > 0 else ""
    if anneal is not None:
        info["annealing_temp_c"] = f"{anneal:g}"
    else:
        msg = "No cycling collection temperature found in tcprotocol.xml; defaulting annealing temp to 60.0 °C."
        logger.warning(msg)
        warnings.append(msg)
    return info


def _parse_eds_v1_mc(
    zf: zipfile.ZipFile,
    names: Set[str],
    eds_path: Path,
    default_temp: float,
    thresholds: QCThresholds,
    params: EdsAnalysisParams,
    manifest: Dict[str, str],
    warnings: List[str],
) -> Tuple[Dict, List[Dict]]:
    """Parse QuantStudio / SDS v1.3.2 .eds via multicomponentdata.xml."""
    exp_xml = ET.fromstring(zf.read("apldbio/sds/experiment.xml"))
    ps_xml = ET.fromstring(zf.read("apldbio/sds/plate_setup.xml"))
    mc_xml = ET.fromstring(zf.read("apldbio/sds/multicomponentdata.xml"))

    n_rows = int(ps_xml.findtext("Rows", "16"))
    n_cols = int(ps_xml.findtext("Columns", "24"))
    plate_kind = ps_xml.findtext("PlateKind/Name") or f"{n_rows}x{n_cols} ({n_rows * n_cols}-well)"

    lid_temp = "105"
    tc_summary = ""
    tc_operator = ""
    if "apldbio/sds/tcprotocol.xml" in names:
        tc_xml = ET.fromstring(zf.read("apldbio/sds/tcprotocol.xml"))
        lid_temp = tc_xml.findtext("CoverTemperature", "105")
        tc_operator = (tc_xml.findtext("UserName") or "").strip()
        stages = []
        for st in tc_xml.findall("TCStage"):
            stages.append(f"{st.findtext('StageFlag')} x{st.findtext('NumOfRepetitions')}")
        tc_summary = " | ".join(stages)
    else:
        msg = "tcprotocol.xml missing from v1.x .eds; using default lid settings."
        logger.warning(msg)
        warnings.append(msg)

    meta = {
        "source_type": "eds",
        "eds_spec_version": manifest.get("Specification-Version", "1.3.x"),
        "experiment_id": exp_xml.findtext("Name") or eds_path.stem,
        "run_id": exp_xml.findtext("RunState") or "COMPLETE",
        "experimenter_id": exp_xml.findtext("Operator") or tc_operator or "",
        "instrument": "Applied Biosystems QuantStudio 5 (EDS v1.3.2)",
        "date_made": _epoch_ms_to_iso(exp_xml.findtext("RunStartTime", "")),
        "date_updated": _epoch_ms_to_iso(exp_xml.findtext("RunEndTime", "")),
        "plate_format": plate_kind,
        "software": "QuantStudio v1.x / Appletini (Raw Multicomponent)",
        "bg_method": (
            f"{params.rox_dye_name}-normalised Rn (floor {params.rox_floor}); "
            f"linear baseline from cycle {params.baseline_start_idx + 1} with adaptive end "
            f"(scan >= {params.baseline_scan_start_cycle}, min end {params.baseline_min_end_cycle}, "
            f"{params.baseline_consec_points} consecutive pts > "
            f"max({params.baseline_step_min_delta}, {params.baseline_step_sd_mult}*SD) "
            f"with SD >= {params.baseline_min_res_sd}, end rise > {params.baseline_end_rise_min}, "
            f"fallback SD {params.baseline_fallback_res_sd})"
        ),
        "cq_method": (
            f"Threshold crossing: max({params.threshold_floor}, {params.threshold_sd_mult}*residual_SD), "
            f"final dRn >= thr, max(dRn) >= {params.min_peak_drn}, "
            f"search-back {params.cq_search_back_cycles} cycles"
        ),
        "thermal_protocol": tc_summary or eds_path.name,
        "lid_temp_c": lid_temp,
        "row_temp_map": {},
        "n_cycles": int(np.sum(np.array(json.loads(mc_xml.findtext("TCStageFlags", "[]")), dtype=int) == 3)),
        "warnings": warnings,
    }

    samples: Dict[int, str] = {}
    targets: Dict[int, str] = {}
    reporters: Dict[int, str] = {}
    for fm in ps_xml.findall("FeatureMap"):
        fid = fm.findtext("Feature/Id")
        for fv in fm.findall("FeatureValue"):
            idx = int(fv.findtext("Index"))
            if fid == "sample":
                samples[idx] = fv.findtext("FeatureItem/Sample/Name") or "Unknown"
            elif fid == "detector-task":
                targets[idx] = fv.findtext("FeatureItem/DetectorTaskList/DetectorTask/Detector/Name") or "Target"
                reporters[idx] = fv.findtext("FeatureItem/DetectorTaskList/DetectorTask/Detector/Reporter") or "VIC"

    flags = np.array(json.loads(mc_xml.findtext("TCStageFlags", "[]")), dtype=int)
    n_pts = len(flags)
    amp_mask = flags == 3
    melt_mask = flags == 4
    temps_all = np.fromstring(mc_xml.findtext("SampleTemperatures", ""), sep=" ")

    dye_lists = {}
    for dd in mc_xml.findall("DyeData"):
        w_idx = int(dd.attrib["WellIndex"])
        txt = (dd.findtext("DyeList") or "[]").strip("[] ")
        dye_lists[w_idx] = [d.strip() for d in txt.split(",") if d.strip()]

    sig_data = {}
    for sd in mc_xml.findall("SignalData"):
        w_idx = int(sd.attrib["WellIndex"])
        sig_data[w_idx] = [np.array(json.loads(cd.text), dtype=float) for cd in sd]

    mw_lo, mw_hi = thresholds.melt_window_c
    wells: List[Dict] = []
    for idx in sorted(samples):
        row_ch = chr(65 + idx // n_cols)
        col_idx = (idx % n_cols) + 1
        well = f"{row_ch}{col_idx}"
        dyes = dye_lists.get(idx, ["ROX", "VIC"])
        arrays = sig_data.get(idx, [])
        if not arrays:
            continue

        rep_name = reporters.get(idx, "VIC")
        rep_i = dyes.index(rep_name) if rep_name in dyes else (1 if len(arrays) > 1 else 0)
        rox_i = dyes.index(params.rox_dye_name) if params.rox_dye_name in dyes else None

        rep_arr = arrays[rep_i]
        rox_arr = arrays[rox_i] if rox_i is not None else np.ones_like(rep_arr)

        rep_amp = rep_arr[amp_mask]
        rox_amp = rox_arr[amp_mask]
        rn_amp = rep_amp / np.maximum(rox_amp, params.rox_floor)
        cycs = np.arange(1, len(rn_amp) + 1, dtype=float)

        b_start = params.baseline_start_idx
        n_consec = params.baseline_consec_points
        b_end = max(params.baseline_min_end_cycle, len(rn_amp) - 1)
        for k in range(min(params.baseline_scan_start_cycle, len(rn_amp) - (n_consec + 1)), len(rn_amp) - n_consec):
            m_k, b_k = np.polyfit(cycs[b_start:k], rn_amp[b_start:k], 1)
            res_k = rn_amp[b_start:k] - (m_k * cycs[b_start:k] + b_k)
            res_sd_k = max(params.baseline_min_res_sd, float(np.std(res_k, ddof=1)))
            pred_next = m_k * cycs[k:k + n_consec] + b_k
            if (
                np.all(rn_amp[k:k + n_consec] - pred_next > max(params.baseline_step_min_delta, params.baseline_step_sd_mult * res_sd_k))
                and (rn_amp[-1] - (m_k * cycs[-1] + b_k) > params.baseline_end_rise_min)
            ):
                b_end = k
                break

        m_fit, b_fit = np.polyfit(cycs[b_start:b_end], rn_amp[b_start:b_end], 1)
        drn = rn_amp - (m_fit * cycs + b_fit)
        res_sd = float(np.std(drn[b_start:b_end], ddof=1)) if b_end > b_start + 1 else params.baseline_fallback_res_sd

        thr = max(params.threshold_floor, params.threshold_sd_mult * res_sd)
        cq = np.nan
        if len(drn) and drn[-1] >= thr and float(np.max(drn)) >= params.min_peak_drn:
            search_start = max(b_start, b_end - params.cq_search_back_cycles)
            above = np.where(drn[search_start:] >= thr)[0]
            if len(above):
                i = int(above[0]) + search_start
                if i > 0 and drn[i] > drn[i - 1]:
                    cq = float(cycs[i - 1] + (thr - drn[i - 1]) / (drn[i] - drn[i - 1]))

        if np.any(melt_mask):
            if len(temps_all) >= (idx + 1) * n_pts:
                tmps = temps_all[idx * n_pts:(idx + 1) * n_pts][melt_mask]
            else:
                tmps = np.linspace(60.0, 95.0, int(np.sum(melt_mask)))
            m_raw = rep_arr[melt_mask]
            order = np.argsort(tmps)
            tmps = tmps[order]
            m_raw = m_raw[order]
            if len(m_raw) > params.melt_smooth_min_points:
                win = params.melt_smooth_window
                kernel = np.ones(win) / win
                m_smooth = np.convolve(np.pad(m_raw, win // 2, mode="edge"), kernel, mode="valid")
            else:
                m_smooth = m_raw
            dflt = -np.gradient(m_smooth, tmps) if len(tmps) > 1 else np.zeros_like(tmps)
            mask_melt = (tmps >= mw_lo) & (tmps <= mw_hi)
            if np.any(mask_melt):
                sub_t, sub_d = tmps[mask_melt], dflt[mask_melt]
                p_i = int(np.argmax(sub_d))
                tm_peak, melt_h = float(sub_t[p_i]), float(sub_d[p_i])
            else:
                p_i = int(np.argmax(dflt))
                tm_peak, melt_h = float(tmps[p_i]), float(dflt[p_i])
        else:
            tmps, dflt, tm_peak, melt_h = np.array([]), np.array([]), np.nan, np.nan

        wells.append({
            "Reaction_ID": idx + 1,
            "Well": well,
            "Row": row_ch,
            "Column": col_idx,
            "Fluor": rep_name,
            "Oligo_Combination": targets.get(idx, "Target"),
            "Annealing_Temp_C": default_temp,
            "Template": samples[idx],
            "Cq": cq,
            "Cq_Adj": thresholds.undetermined_cq if np.isnan(cq) else cq,
            "Amplified": not np.isnan(cq),
            "Max_RFU": float(np.max(drn)) if len(drn) else np.nan,
            "End_RFU": float(drn[-1]) if len(drn) else np.nan,
            "Min_RFU": float(np.min(drn)) if len(drn) else np.nan,
            "ROX_Median": float(np.median(rox_amp)) if len(rox_amp) else np.nan,
            "Tm_C": tm_peak,
            "Melt_Peak_dFdT": melt_h,
            "cycs": cycs,
            "fls": drn,
            "tmps": tmps,
            "dflt": dflt,
        })

    return meta, wells


def _parse_eds_v1_txt(
    zf: zipfile.ZipFile,
    names: Set[str],
    eds_path: Path,
    thresholds: QCThresholds,
    manifest: Dict[str, str],
    warnings: List[str],
) -> Tuple[Dict, List[Dict]]:
    """Parse QuantStudio / SDS v1.3.x .eds via analysis_result.txt / meltcuve_result.txt."""
    exp = ET.fromstring(zf.read("apldbio/sds/experiment.xml"))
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
            "cycs": cycs,
            "fls": drn,
            "tmps": tmps,
            "dflt": dflt,
        })

    n_cycles = int(tc_info["n_cycles"]) if tc_info["n_cycles"].isdigit() else (max_cyc or None)
    sw_title = manifest.get("Implementation-Title", "QuantStudio")
    sw_ver = manifest.get("Implementation-Version", "")
    meta = {
        "source_type": "eds",
        "eds_spec_version": manifest.get("Specification-Version", "1.3.x"),
        "experiment_id": exp.findtext("Name") or eds_path.stem,
        "run_id": exp.findtext("RunState") or "COMPLETE",
        "experimenter_id": exp.findtext("Operator") or tc_info["operator"] or "",
        "instrument": "Applied Biosystems QuantStudio (EDS v1.3.x)",
        "date_made": _epoch_ms_to_iso(exp.findtext("RunStartTime") or exp.findtext("CreatedTime") or ""),
        "date_updated": _epoch_ms_to_iso(exp.findtext("RunEndTime") or exp.findtext("ModifiedTime") or ""),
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


def _parse_eds_v1(
    zf: zipfile.ZipFile,
    eds_path: Path,
    default_temp: float = 62.0,
    thresholds: Optional[QCThresholds] = None,
    params: Optional[EdsAnalysisParams] = None,
) -> Tuple[Dict, List[Dict]]:
    """Parse QuantStudio / SDS v1.3.x .eds (multicomponentdata.xml or analysis_result.txt)."""
    if thresholds is None:
        thresholds = DEFAULT_THRESHOLDS
    if params is None:
        params = DEFAULT_EDS_PARAMS
    names = set(zf.namelist())
    warnings: List[str] = []
    manifest = (
        _parse_manifest(zf.read("apldbio/sds/Manifest.mf").decode("utf-8", errors="replace"))
        if "apldbio/sds/Manifest.mf" in names
        else {}
    )
    if "apldbio/sds/multicomponentdata.xml" in names:
        return _parse_eds_v1_mc(zf, names, eds_path, default_temp, thresholds, params, manifest, warnings)
    if "apldbio/sds/analysis_result.txt" in names:
        return _parse_eds_v1_txt(zf, names, eds_path, thresholds, manifest, warnings)
    raise ValueError(
        f"Unsupported or unanalyzed v1.x .eds in {eds_path.name} "
        "(missing apldbio/sds/multicomponentdata.xml and apldbio/sds/analysis_result.txt)"
    )
