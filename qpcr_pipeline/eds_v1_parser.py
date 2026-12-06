"""Parse Applied Biosystems QuantStudio / SDS v1.3.x .eds archives."""

from datetime import datetime, timezone
import json
import logging
from pathlib import Path
from typing import Any, Dict, List, Optional, Set, Tuple
import xml.etree.ElementTree as ET
import zipfile

import numpy as np

from qpcr_pipeline.eds_params import DEFAULT_EDS_PARAMS, EdsAnalysisParams
from qpcr_pipeline.errors import InputError
from qpcr_pipeline.thresholds import DEFAULT_THRESHOLDS, QCThresholds

logger = logging.getLogger("qpcr_pipeline")


def _epoch_ms_to_iso(ms_str: Optional[str]) -> Optional[str]:
    s = (ms_str or "").strip()
    if not s or s == "0":
        return None
    try:
        ms = int(s)
        return datetime.fromtimestamp(ms / 1000.0, tz=timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    except (ValueError, OverflowError, OSError, TypeError):
        logger.warning("Invalid epoch timestamp %r; returning None.", ms_str)
        return None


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


def _parse_v1_plate_geometry(zf: zipfile.ZipFile, names: Set[str], eds_path: Path) -> Tuple[ET.Element, int, int]:
    if "apldbio/sds/plate_setup.xml" not in names:
        raise InputError(f"Missing apldbio/sds/plate_setup.xml in {eds_path.name}")
    ps_xml = ET.fromstring(zf.read("apldbio/sds/plate_setup.xml"))
    r_txt = (ps_xml.findtext("Rows") or "").strip()
    c_txt = (ps_xml.findtext("Columns") or "").strip()
    if not (r_txt.isdigit() and c_txt.isdigit() and int(r_txt) > 0 and int(c_txt) > 0):
        raise InputError(f"Missing or invalid Rows/Columns in apldbio/sds/plate_setup.xml ({eds_path.name})")
    return ps_xml, int(r_txt), int(c_txt)


def _parse_v1_tcprotocol(zf: zipfile.ZipFile, names: Set[str], warnings: List[str]) -> Dict[str, Any]:
    info: Dict[str, Any] = {
        "protocol": None, "operator": None, "lid_temp_c": None, "sample_volume": None,
        "annealing_temp_c": None, "n_cycles": None,
    }
    if "apldbio/sds/tcprotocol.xml" not in names:
        msg = "tcprotocol.xml missing from v1.x .eds; protocol/lid/annealing metadata unavailable."
        logger.warning(msg)
        warnings.append(msg)
        return info

    tc = ET.fromstring(zf.read("apldbio/sds/tcprotocol.xml"))
    proto_name = (tc.findtext("ProtocolName") or "").strip()
    info["operator"] = (tc.findtext("UserName") or "").strip() or None
    info["lid_temp_c"] = (tc.findtext("CoverTemperature") or "").strip() or None
    info["sample_volume"] = (tc.findtext("SampleVolume") or "").strip() or None

    # Unambiguous annealing temp rule: exactly one distinct finite Temperature across
    # TCStep[CollectionFlag=1] elements inside TCStage[StageFlag=CYCLING] stages.
    collection_temps: Set[float] = set()
    total_reps = 0
    stages = []
    for st in tc.findall("TCStage"):
        flag = (st.findtext("StageFlag") or "").strip()
        reps = (st.findtext("NumOfRepetitions") or "").strip()
        if flag or reps:
            stages.append(f"{flag} x{reps}".strip())
        if flag == "CYCLING":
            if reps.isdigit():
                total_reps += int(reps)
            for step in st.findall("TCStep"):
                if (step.findtext("CollectionFlag") or "").strip() == "1":
                    t_val = _parse_float(step.findtext("Temperature") or "")
                    if not np.isnan(t_val):
                        collection_temps.add(float(t_val))

    stages_str = " | ".join(stages)
    if proto_name and stages_str:
        info["protocol"] = f"{proto_name}: {stages_str}"
    elif proto_name or stages_str:
        info["protocol"] = proto_name or stages_str
    info["n_cycles"] = total_reps if total_reps > 0 else None

    if len(collection_temps) == 1:
        info["annealing_temp_c"] = next(iter(collection_temps))
    elif len(collection_temps) > 1:
        msg = f"Multiple cycling collection temperatures {sorted(collection_temps)} in tcprotocol.xml; Annealing_Temp_C set to NaN."
        logger.warning(msg)
        warnings.append(msg)
    return info


def _finalize_sources(meta: Dict[str, Any], sources: Dict[str, str]) -> Dict[str, str]:
    """Ensure every metadata key with value None is marked 'not_recorded' unless 'not_parsed'."""
    return {
        k: (v if v == "not_parsed" else ("not_recorded" if meta.get(k) is None else v))
        for k, v in sources.items()
    }


def _warn_missing_meta(meta: Dict[str, Any], warnings: List[str]) -> None:
    for key in ("eds_spec_version", "experiment_id", "run_id", "experimenter_id", "instrument", "software", "date_made", "date_updated", "thermal_protocol", "lid_temp_c"):
        if meta.get(key) is None:
            msg = f"Metadata field '{key}' not recorded in .eds archive."
            logger.warning(msg)
            warnings.append(msg)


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
                "cq": cq, "rn": [], "drn": [],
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
                "tm": tm_vals[0] if tm_vals else np.nan, "tmps": [], "dflt": [],
            }
            melt_map[(cur["well_idx"], cur["target"])] = cur
        elif cur is not None and head == "Delta Rn Sample Temperatures":
            cur["tmps"] = _parse_num_series(parts[1:])
        elif cur is not None and head == "Delta Rn values":
            cur["dflt"] = _parse_num_series(parts[1:])
    return melt_map


def _summarize_cq_crosscheck(
    wells: List[Dict], params: EdsAnalysisParams, warnings: List[str],
) -> None:
    counts = {"vendor": 0, "heuristic": 0}
    diffs: List[float] = []
    one_only = 0
    discrepant: List[str] = []
    for w in wells:
        src = w.get("Cq_Source")
        if src in counts:
            counts[src] += 1
        if "Cq_Vendor" in w and "Cq_Heuristic" in w:
            cv, ch = w["Cq_Vendor"], w["Cq_Heuristic"]
            v_ok, h_ok = not np.isnan(cv), not np.isnan(ch)
            if v_ok != h_ok:
                one_only += 1
                if params.cq_crosscheck_tolerance is not None:
                    discrepant.append(w["Well"])
            elif v_ok and h_ok:
                d = abs(float(cv) - float(ch))
                diffs.append(d)
                if params.cq_crosscheck_tolerance is not None and d > params.cq_crosscheck_tolerance:
                    discrepant.append(f"{w['Well']} (|{cv:.2f}-{ch:.2f}|={d:.2f})")
    msg = f"EDS v1 Cq source counts: vendor={counts['vendor']}, heuristic={counts['heuristic']}"
    if diffs or one_only:
        max_d = max(diffs) if diffs else 0.0
        msg += f"; cross-check max_abs_diff={max_d:.4f}, single_method_only={one_only}"
    logger.info(msg)
    if discrepant:
        wmsg = f"Cq vendor/heuristic discrepancy (tol={params.cq_crosscheck_tolerance}): {', '.join(discrepant)}"
        logger.warning(wmsg)
        warnings.append(wmsg)


def _parse_eds_v1_mc(
    zf: zipfile.ZipFile, names: Set[str], eds_path: Path, default_temp: Optional[float],
    thresholds: QCThresholds, params: EdsAnalysisParams, manifest: Dict[str, str], warnings: List[str],
    cq_source: str = "auto",
) -> Tuple[Dict, List[Dict]]:
    """Parse QuantStudio / SDS v1.3.2 .eds via multicomponentdata.xml."""
    exp_xml = ET.fromstring(zf.read("apldbio/sds/experiment.xml"))
    ps_xml, n_rows, n_cols = _parse_v1_plate_geometry(zf, names, eds_path)
    mc_xml = ET.fromstring(zf.read("apldbio/sds/multicomponentdata.xml"))
    tc_info = _parse_v1_tcprotocol(zf, names, warnings)

    sw_str = f"{manifest.get('Implementation-Title', '').strip()} {manifest.get('Implementation-Version', '').strip()}".strip() or None
    plate_kind = (ps_xml.findtext("PlateKind/Name") or "").strip() or f"{n_rows}x{n_cols} ({n_rows * n_cols}-well)"
    flags = np.array(json.loads(mc_xml.findtext("TCStageFlags") or "[]"), dtype=int)

    final_raw = (exp_xml.findtext("FinalAnalysisCompleted") or "").strip().lower()
    is_final = True if final_raw == "true" else (False if final_raw == "false" else None)
    vendor_by_key: Dict[Tuple[int, str], float] = {}
    has_vendor_file = "apldbio/sds/analysis_result.txt" in names
    if has_vendor_file:
        for rec in _parse_v1_analysis_txt(zf.read("apldbio/sds/analysis_result.txt").decode("utf-8", errors="replace")):
            vendor_by_key[(rec["well_idx"], rec["target"])] = rec["cq"]
    use_vendor = (cq_source == "vendor") or (cq_source == "auto" and has_vendor_file and is_final is True)
    effective_cq_method = (
        "Ct reported by instrument software (analysis_result.txt)"
        if use_vendor
        else (
            f"Threshold crossing: max({params.threshold_floor}, {params.threshold_sd_mult}*residual_SD), "
            f"final dRn >= thr, max(dRn) >= {params.min_peak_drn}, search-back {params.cq_search_back_cycles} cycles"
        )
    )

    meta = {
        "source_type": "eds",
        "eds_spec_version": (manifest.get("Specification-Version") or "").strip() or None,
        "experiment_id": (exp_xml.findtext("Name") or "").strip() or None,
        "run_id": (exp_xml.findtext("RunState") or "").strip() or None,
        "experimenter_id": (exp_xml.findtext("Operator") or "").strip() or tc_info["operator"],
        "instrument": (exp_xml.findtext("InstrumentTypeId") or "").strip() or None,
        "date_made": _epoch_ms_to_iso(exp_xml.findtext("RunStartTime") or exp_xml.findtext("CreatedTime")),
        "date_updated": _epoch_ms_to_iso(exp_xml.findtext("RunEndTime") or exp_xml.findtext("ModifiedTime")),
        "plate_format": plate_kind,
        "software": sw_str,
        "bg_method": (
            f"{params.rox_dye_name}-normalised Rn (floor {params.rox_floor}); "
            f"linear baseline from cycle {params.baseline_start_idx + 1} with adaptive end "
            f"(scan >= {params.baseline_scan_start_cycle}, min end {params.baseline_min_end_cycle}, "
            f"{params.baseline_consec_points} consecutive pts > max({params.baseline_step_min_delta}, "
            f"{params.baseline_step_sd_mult}*SD) with SD >= {params.baseline_min_res_sd}, "
            f"end rise > {params.baseline_end_rise_min}, fallback SD {params.baseline_fallback_res_sd})"
        ),
        "cq_method": effective_cq_method,
        "cq_source": cq_source,
        "thermal_protocol": tc_info["protocol"],
        "lid_temp_c": tc_info["lid_temp_c"],
        "sample_volume": tc_info["sample_volume"],
        "passive_reference": (ps_xml.findtext("PassiveReferenceDye") or "").strip() or None,
        "instrument_serial": None,
        "firmware": None,
        "row_temp_map": {},
        "n_cycles": int(np.sum(flags == 3)) if len(flags) else None,
        "warnings": warnings,
    }
    exp_op = (exp_xml.findtext("Operator") or "").strip()
    start_raw = exp_xml.findtext("RunStartTime")
    end_raw = exp_xml.findtext("RunEndTime")
    plate_kind_raw = (ps_xml.findtext("PlateKind/Name") or "").strip()
    sources = {
        "source_type": "derived:eds_v1_multicomponent",
        "eds_spec_version": "file:apldbio/sds/Manifest.mf#Specification-Version",
        "experiment_id": "file:apldbio/sds/experiment.xml#Name",
        "run_id": "file:apldbio/sds/experiment.xml#RunState",
        "experimenter_id": "file:apldbio/sds/experiment.xml#Operator" if exp_op else "file:apldbio/sds/tcprotocol.xml#UserName",
        "instrument": "file:apldbio/sds/experiment.xml#InstrumentTypeId",
        "date_made": "file:apldbio/sds/experiment.xml#RunStartTime" if start_raw else "file:apldbio/sds/experiment.xml#CreatedTime",
        "date_updated": "file:apldbio/sds/experiment.xml#RunEndTime" if end_raw else "file:apldbio/sds/experiment.xml#ModifiedTime",
        "plate_format": "file:apldbio/sds/plate_setup.xml#PlateKind/Name" if plate_kind_raw else "derived:Rows*Columns",
        "software": "file:apldbio/sds/Manifest.mf#Implementation-Title+Implementation-Version",
        "bg_method": "not_recorded" if use_vendor else "derived:EdsAnalysisParams",
        "cq_method": "file:apldbio/sds/analysis_result.txt#Ct" if use_vendor else "derived:EdsAnalysisParams",
        "cq_source": "cli",
        "thermal_protocol": "file:apldbio/sds/tcprotocol.xml#ProtocolName+TCStage",
        "lid_temp_c": "file:apldbio/sds/tcprotocol.xml#CoverTemperature",
        "sample_volume": "file:apldbio/sds/tcprotocol.xml#SampleVolume",
        "passive_reference": "file:apldbio/sds/plate_setup.xml#PassiveReferenceDye",
        "instrument_serial": "not_parsed",
        "firmware": "not_parsed",
        "n_cycles": "derived:sum(TCStageFlags==3)",
        "annealing_temp_c": "cli" if default_temp is not None else (
            "file:apldbio/sds/tcprotocol.xml#TCStage[CYCLING]/TCStep[CollectionFlag=1]/Temperature"
            if tc_info["annealing_temp_c"] is not None else "not_recorded"
        ),
    }
    meta["_sources"] = _finalize_sources(meta, sources)
    _warn_missing_meta(meta, warnings)

    samples: Dict[int, str] = {}
    targets: Dict[int, str] = {}
    reporters: Dict[int, str] = {}
    multiplex_wells: List[str] = []
    for fm in ps_xml.findall("FeatureMap"):
        fid = fm.findtext("Feature/Id")
        for fv in fm.findall("FeatureValue"):
            idx = int(fv.findtext("Index"))
            if fid == "sample":
                samples[idx] = (fv.findtext("FeatureItem/Sample/Name") or "").strip() or "Unknown"
            elif fid == "detector-task":
                dt_list = fv.findall("FeatureItem/DetectorTaskList/DetectorTask")
                if len(dt_list) > 1:
                    multiplex_wells.append(f"{chr(65 + idx // n_cols)}{(idx % n_cols) + 1}")
                targets[idx] = (fv.findtext("FeatureItem/DetectorTaskList/DetectorTask/Detector/Name") or "").strip() or "Target"
                rep = (fv.findtext("FeatureItem/DetectorTaskList/DetectorTask/Detector/Reporter") or "").strip()
                if rep:
                    reporters[idx] = rep

    n_pts = len(flags)
    amp_mask, melt_mask = flags == 3, flags == 4
    temps_all = np.fromstring(mc_xml.findtext("SampleTemperatures") or "", sep=" ")
    dye_lists = {
        int(dd.attrib["WellIndex"]): [d.strip() for d in (dd.findtext("DyeList") or "").strip("[] ").split(",") if d.strip()]
        for dd in mc_xml.findall("DyeData")
    }
    sig_data = {
        int(sd.attrib["WellIndex"]): [np.array(json.loads(cd.text), dtype=float) for cd in sd]
        for sd in mc_xml.findall("SignalData")
    }

    anneal_temp = float(default_temp) if default_temp is not None else (
        float(tc_info["annealing_temp_c"]) if tc_info["annealing_temp_c"] is not None else np.nan
    )
    mw_lo, mw_hi = thresholds.melt_window_c
    skipped_rep_wells: List[str] = []
    unnorm_rox_wells: List[str] = []
    missing_melt_wells: List[str] = []
    missing_vendor_wells: List[str] = []
    wells: List[Dict] = []

    for idx in sorted(samples):
        row_ch, col_idx = chr(65 + idx // n_cols), (idx % n_cols) + 1
        well = f"{row_ch}{col_idx}"
        arrays = sig_data.get(idx, [])
        if not arrays:
            continue
        dyes = dye_lists.get(idx, [])
        rep_name = reporters.get(idx)
        if not rep_name or not dyes or rep_name not in dyes:
            skipped_rep_wells.append(well)
            continue

        rep_arr = arrays[dyes.index(rep_name)]
        rox_i = dyes.index(params.rox_dye_name) if params.rox_dye_name in dyes else None
        rep_amp = rep_arr[amp_mask]
        if rox_i is not None:
            rox_amp = arrays[rox_i][amp_mask]
            rn_amp = rep_amp / np.maximum(rox_amp, params.rox_floor)
            rox_norm, rox_med = True, (float(np.median(rox_amp)) if len(rox_amp) else np.nan)
        else:
            rn_amp = rep_amp.copy()
            rox_norm, rox_med = False, np.nan
            unnorm_rox_wells.append(well)

        cycs = np.arange(1, len(rn_amp) + 1, dtype=float)
        b_start, n_consec = params.baseline_start_idx, params.baseline_consec_points
        b_end = max(params.baseline_min_end_cycle, len(rn_amp) - 1)
        for k in range(min(params.baseline_scan_start_cycle, len(rn_amp) - (n_consec + 1)), len(rn_amp) - n_consec):
            m_k, b_k = np.polyfit(cycs[b_start:k], rn_amp[b_start:k], 1)
            res_k = rn_amp[b_start:k] - (m_k * cycs[b_start:k] + b_k)
            res_sd_k = max(params.baseline_min_res_sd, float(np.std(res_k, ddof=1)))
            pred_next = m_k * cycs[k:k + n_consec] + b_k
            if np.all(rn_amp[k:k + n_consec] - pred_next > max(params.baseline_step_min_delta, params.baseline_step_sd_mult * res_sd_k)) and (rn_amp[-1] - (m_k * cycs[-1] + b_k) > params.baseline_end_rise_min):
                b_end = k
                break

        m_fit, b_fit = np.polyfit(cycs[b_start:b_end], rn_amp[b_start:b_end], 1)
        drn = rn_amp - (m_fit * cycs + b_fit)
        res_sd = float(np.std(drn[b_start:b_end], ddof=1)) if b_end > b_start + 1 else params.baseline_fallback_res_sd
        thr = max(params.threshold_floor, params.threshold_sd_mult * res_sd)
        cq_heur = np.nan
        if len(drn) and drn[-1] >= thr and float(np.max(drn)) >= params.min_peak_drn:
            search_start = max(b_start, b_end - params.cq_search_back_cycles)
            above = np.where(drn[search_start:] >= thr)[0]
            if len(above):
                i = int(above[0]) + search_start
                if i > 0 and drn[i] > drn[i - 1]:
                    cq_heur = float(cycs[i - 1] + (thr - drn[i - 1]) / (drn[i] - drn[i - 1]))

        target_name = targets.get(idx, "") or "Target"
        has_v_well = (idx, target_name) in vendor_by_key
        cq_vendor = vendor_by_key[(idx, target_name)] if has_v_well else np.nan
        if use_vendor and has_v_well:
            cq, well_cq_src = cq_vendor, "vendor"
        elif cq_source == "vendor":
            raise InputError(
                f"cq_source='vendor' requested but well {well} ({target_name}) has no exact match in analysis_result.txt"
            )
        else:
            cq, well_cq_src = cq_heur, "heuristic"
            if use_vendor:
                missing_vendor_wells.append(well)

        if np.any(melt_mask) and len(temps_all) >= (idx + 1) * n_pts:
            tmps = temps_all[idx * n_pts:(idx + 1) * n_pts][melt_mask]
            m_raw = rep_arr[melt_mask]
            order = np.argsort(tmps)
            tmps, m_raw = tmps[order], m_raw[order]
            if len(m_raw) > params.melt_smooth_min_points:
                win = params.melt_smooth_window
                m_smooth = np.convolve(np.pad(m_raw, win // 2, mode="edge"), np.ones(win) / win, mode="valid")
            else:
                m_smooth = m_raw
            dflt = -np.gradient(m_smooth, tmps) if len(tmps) > 1 else np.zeros_like(tmps)
            mask_melt = (tmps >= mw_lo) & (tmps <= mw_hi)
            sub_t, sub_d = (tmps[mask_melt], dflt[mask_melt]) if np.any(mask_melt) else (tmps, dflt)
            p_i = int(np.argmax(sub_d))
            tm_peak, melt_h = float(sub_t[p_i]), float(sub_d[p_i])
        else:
            tmps, dflt, tm_peak, melt_h = np.array([], dtype=float), np.array([], dtype=float), np.nan, np.nan
            if np.any(melt_mask):
                missing_melt_wells.append(well)

        well_rec = {
            "Reaction_ID": idx + 1, "Well": well, "Row": row_ch, "Column": col_idx,
            "Fluor": rep_name, "Oligo_Combination": target_name,
            "Annealing_Temp_C": anneal_temp, "Template": samples[idx],
            "Cq": cq, "Cq_Adj": thresholds.undetermined_cq if np.isnan(cq) else cq,
            "Cq_Source": well_cq_src,
            "Amplified": not np.isnan(cq),
            "Max_RFU": float(np.max(drn)) if len(drn) else np.nan,
            "End_RFU": float(drn[-1]) if len(drn) else np.nan,
            "Min_RFU": float(np.min(drn)) if len(drn) else np.nan,
            "ROX_Normalised": rox_norm, "ROX_Median": rox_med,
            "Tm_C": tm_peak, "Melt_Peak_dFdT": melt_h,
            "cycs": cycs, "fls": drn, "tmps": tmps, "dflt": dflt,
        }
        if has_v_well:
            well_rec["Cq_Vendor"] = cq_vendor
            well_rec["Cq_Heuristic"] = cq_heur
        wells.append(well_rec)

    for lst, desc in (
        (multiplex_wells, "Multiplex wells with >1 DetectorTask (only the first detector is analysed)"),
        (skipped_rep_wells, "Skipped wells with missing/unmatched reporter dye"),
        (unnorm_rox_wells, f"Wells without {params.rox_dye_name} dye (unnormalised Rn used)"),
        (missing_melt_wells, "Wells missing melt SampleTemperatures (melt data set to empty/NaN)"),
        (missing_vendor_wells, "Wells without exact vendor (well, target) match in analysis_result.txt (heuristic Cq used)"),
    ):
        if lst:
            msg = f"{desc}: {', '.join(lst)}"
            logger.warning(msg)
            warnings.append(msg)
    _summarize_cq_crosscheck(wells, params, warnings)
    return meta, wells


def _parse_eds_v1_txt(
    zf: zipfile.ZipFile, names: Set[str], eds_path: Path, default_temp: Optional[float],
    thresholds: QCThresholds, manifest: Dict[str, str], warnings: List[str],
    cq_source: str = "auto",
) -> Tuple[Dict, List[Dict]]:
    """Parse QuantStudio / SDS v1.3.x .eds via analysis_result.txt / meltcuve_result.txt."""
    exp = ET.fromstring(zf.read("apldbio/sds/experiment.xml"))
    ps_xml, n_rows, n_cols = _parse_v1_plate_geometry(zf, names, eds_path)
    tc_info = _parse_v1_tcprotocol(zf, names, warnings)
    records = _parse_v1_analysis_txt(zf.read("apldbio/sds/analysis_result.txt").decode("utf-8", errors="replace"))
    melt_map: Dict[Tuple[int, str], Dict] = {}
    if "apldbio/sds/meltcuve_result.txt" in names:
        melt_map = _parse_v1_melt_txt(zf.read("apldbio/sds/meltcuve_result.txt").decode("utf-8", errors="replace"))
    else:
        msg = "meltcuve_result.txt missing from v1.x .eds; melt curve data will be unavailable."
        logger.warning(msg)
        warnings.append(msg)

    anneal_temp = float(default_temp) if default_temp is not None else (
        float(tc_info["annealing_temp_c"]) if tc_info["annealing_temp_c"] is not None else np.nan
    )
    wells: List[Dict] = []
    max_cyc = 0
    for rec in records:
        idx = rec["well_idx"]
        row_ch, col_idx = chr(65 + idx // n_cols), (idx % n_cols) + 1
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
            "Reaction_ID": idx + 1, "Well": f"{row_ch}{col_idx}", "Row": row_ch, "Column": col_idx,
            "Oligo_Combination": rec["target"], "Annealing_Temp_C": anneal_temp, "Template": rec["sample"],
            "Cq": cq, "Cq_Adj": thresholds.undetermined_cq if np.isnan(cq) else cq,
            "Cq_Source": "vendor",
            "Amplified": not np.isnan(cq),
            "Max_RFU": float(np.nanmax(drn)) if len(drn) and np.any(~np.isnan(drn)) else np.nan,
            "End_RFU": float(drn[-1]) if len(drn) else np.nan,
            "Min_RFU": float(np.nanmin(drn)) if len(drn) and np.any(~np.isnan(drn)) else np.nan,
            "Tm_C": tm_peak,
            "Melt_Peak_dFdT": float(np.nanmax(dflt)) if len(dflt) and np.any(~np.isnan(dflt)) else np.nan,
            "cycs": cycs, "fls": drn, "tmps": tmps, "dflt": dflt,
        })

    sw_str = f"{manifest.get('Implementation-Title', '').strip()} {manifest.get('Implementation-Version', '').strip()}".strip() or None
    meta = {
        "source_type": "eds",
        "eds_spec_version": (manifest.get("Specification-Version") or "").strip() or None,
        "experiment_id": (exp.findtext("Name") or "").strip() or None,
        "run_id": (exp.findtext("RunState") or "").strip() or None,
        "experimenter_id": (exp.findtext("Operator") or "").strip() or tc_info["operator"],
        "instrument": (exp.findtext("InstrumentTypeId") or "").strip() or None,
        "date_made": _epoch_ms_to_iso(exp.findtext("RunStartTime") or exp.findtext("CreatedTime")),
        "date_updated": _epoch_ms_to_iso(exp.findtext("RunEndTime") or exp.findtext("ModifiedTime")),
        "plate_format": f"{n_rows}x{n_cols} ({n_rows * n_cols}-well)",
        "software": sw_str,
        "bg_method": None,
        "cq_method": "Ct reported by instrument software",
        "cq_source": cq_source,
        "thermal_protocol": tc_info["protocol"],
        "lid_temp_c": tc_info["lid_temp_c"],
        "sample_volume": tc_info["sample_volume"],
        "passive_reference": (ps_xml.findtext("PassiveReferenceDye") or "").strip() or None,
        "instrument_serial": None,
        "firmware": None,
        "row_temp_map": {},
        "n_cycles": tc_info["n_cycles"] or (max_cyc or None),
        "warnings": warnings,
    }
    exp_op = (exp.findtext("Operator") or "").strip()
    start_raw = exp.findtext("RunStartTime")
    end_raw = exp.findtext("RunEndTime")
    sources = {
        "source_type": "derived:eds_v1_analysis_txt",
        "eds_spec_version": "file:apldbio/sds/Manifest.mf#Specification-Version",
        "experiment_id": "file:apldbio/sds/experiment.xml#Name",
        "run_id": "file:apldbio/sds/experiment.xml#RunState",
        "experimenter_id": "file:apldbio/sds/experiment.xml#Operator" if exp_op else "file:apldbio/sds/tcprotocol.xml#UserName",
        "instrument": "file:apldbio/sds/experiment.xml#InstrumentTypeId",
        "date_made": "file:apldbio/sds/experiment.xml#RunStartTime" if start_raw else "file:apldbio/sds/experiment.xml#CreatedTime",
        "date_updated": "file:apldbio/sds/experiment.xml#RunEndTime" if end_raw else "file:apldbio/sds/experiment.xml#ModifiedTime",
        "plate_format": "derived:Rows*Columns",
        "software": "file:apldbio/sds/Manifest.mf#Implementation-Title+Implementation-Version",
        "bg_method": "not_recorded",
        "cq_method": "derived:v1_analysis_result_txt_ct",
        "cq_source": "cli",
        "thermal_protocol": "file:apldbio/sds/tcprotocol.xml#ProtocolName+TCStage",
        "lid_temp_c": "file:apldbio/sds/tcprotocol.xml#CoverTemperature",
        "sample_volume": "file:apldbio/sds/tcprotocol.xml#SampleVolume",
        "passive_reference": "file:apldbio/sds/plate_setup.xml#PassiveReferenceDye",
        "instrument_serial": "not_parsed",
        "firmware": "not_parsed",
        "n_cycles": "file:apldbio/sds/tcprotocol.xml#TCStage[CYCLING]/NumOfRepetitions" if tc_info["n_cycles"] else "derived:max(len(cycs))",
        "annealing_temp_c": "cli" if default_temp is not None else (
            "file:apldbio/sds/tcprotocol.xml#TCStage[CYCLING]/TCStep[CollectionFlag=1]/Temperature"
            if tc_info["annealing_temp_c"] is not None else "not_recorded"
        ),
    }
    meta["_sources"] = _finalize_sources(meta, sources)
    _warn_missing_meta(meta, warnings)
    return meta, wells


def _parse_eds_v1(
    zf: zipfile.ZipFile, eds_path: Path, default_temp: Optional[float] = None,
    thresholds: Optional[QCThresholds] = None, params: Optional[EdsAnalysisParams] = None,
    cq_source: str = "auto",
) -> Tuple[Dict, List[Dict]]:
    """Parse QuantStudio / SDS v1.3.x .eds (multicomponentdata.xml or analysis_result.txt)."""
    if thresholds is None:
        thresholds = DEFAULT_THRESHOLDS
    if params is None:
        params = DEFAULT_EDS_PARAMS
    if cq_source not in ("auto", "vendor", "heuristic"):
        raise ValueError(f"Invalid cq_source {cq_source!r}; expected 'auto', 'vendor', or 'heuristic'")
    names = set(zf.namelist())
    warnings: List[str] = []
    manifest = (
        _parse_manifest(zf.read("apldbio/sds/Manifest.mf").decode("utf-8", errors="replace"))
        if "apldbio/sds/Manifest.mf" in names
        else {}
    )
    if cq_source == "vendor" and "apldbio/sds/analysis_result.txt" not in names:
        raise InputError(f"cq_source='vendor' requested for {eds_path.name} but apldbio/sds/analysis_result.txt is missing")
    if cq_source == "heuristic" and "apldbio/sds/multicomponentdata.xml" not in names:
        raise InputError(f"cq_source='heuristic' requested for {eds_path.name} but apldbio/sds/multicomponentdata.xml is missing")
    if "apldbio/sds/multicomponentdata.xml" in names:
        return _parse_eds_v1_mc(zf, names, eds_path, default_temp, thresholds, params, manifest, warnings, cq_source=cq_source)
    if "apldbio/sds/analysis_result.txt" in names:
        return _parse_eds_v1_txt(zf, names, eds_path, default_temp, thresholds, manifest, warnings, cq_source=cq_source)
    raise ValueError(
        f"Unsupported or unanalyzed v1.x .eds in {eds_path.name} "
        "(missing apldbio/sds/multicomponentdata.xml and apldbio/sds/analysis_result.txt)"
    )
