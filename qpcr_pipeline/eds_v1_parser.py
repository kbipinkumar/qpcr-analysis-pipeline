"""Parse Applied Biosystems QuantStudio / SDS v1.3.x .eds archives."""

import json
import logging
from pathlib import Path
from typing import Any, Dict, List, Optional, Set, Tuple
import xml.etree.ElementTree as ET
import zipfile

import numpy as np

from qpcr_pipeline.control_roles import deprecated_vendor_task, log_role_diagnostics, map_control_role
from qpcr_pipeline.eds_params import DEFAULT_EDS_PARAMS, EdsAnalysisParams
from qpcr_pipeline.eds_v1_heuristic import _compute_well_heuristic_cq, _compute_well_melt
from qpcr_pipeline.eds_v1_vendor import (
    _build_v1_meta,
    _epoch_ms_to_iso,
    _finalize_sources,
    _parse_float,
    _parse_num_series,
    _parse_v1_analysis_txt,
    _parse_v1_melt_txt,
    _parse_v1_txt_wells,
    _summarize_cq_crosscheck,
    _warn_missing_meta,
)
from qpcr_pipeline.errors import InputError
from qpcr_pipeline.thresholds import DEFAULT_THRESHOLDS, QCThresholds

logger = logging.getLogger("qpcr_pipeline")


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

    plate_kind_raw = (ps_xml.findtext("PlateKind/Name") or "").strip()
    plate_kind = plate_kind_raw or f"{n_rows}x{n_cols} ({n_rows * n_cols}-well)"
    flags = np.array(json.loads(mc_xml.findtext("TCStageFlags") or "[]"), dtype=int)

    final_raw = (exp_xml.findtext("FinalAnalysisCompleted") or "").strip().lower()
    is_final = True if final_raw == "true" else (False if final_raw == "false" else None)
    vendor_by_key: Dict[Tuple[int, str], float] = {}
    vendor_task_by_key: Dict[Tuple[int, str], Optional[str]] = {}
    vendor_qty_by_key: Dict[Tuple[int, str], float] = {}
    has_vendor_file = "apldbio/sds/analysis_result.txt" in names
    if has_vendor_file:
        txt = zf.read("apldbio/sds/analysis_result.txt").decode("utf-8", errors="replace")
        for rec in _parse_v1_analysis_txt(txt, warnings=warnings):
            if rec.get("has_ct", True):
                vendor_by_key[(rec["well_idx"], rec["target"])] = rec["cq"]
            vendor_task_by_key[(rec["well_idx"], rec["target"])] = rec.get("task")
            raw_qty = rec.get("qty")
            if raw_qty is not None and not np.isnan(raw_qty):
                vendor_qty_by_key[(rec["well_idx"], rec["target"])] = float(raw_qty)
    use_vendor = (cq_source == "vendor") or (cq_source == "auto" and has_vendor_file and is_final is True)
    effective_cq_method = (
        "Ct reported by instrument software (analysis_result.txt)"
        if use_vendor
        else (
            f"Threshold crossing: max({params.threshold_floor}, {params.threshold_sd_mult}*residual_SD), "
            f"final dRn >= thr, max(dRn) >= {params.min_peak_drn}, search-back {params.cq_search_back_cycles} cycles"
        )
    )

    samples: Dict[int, str] = {}
    targets: Dict[int, str] = {}
    reporters: Dict[int, str] = {}
    tasks: Dict[int, Optional[str]] = {}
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
                t_raw = (fv.findtext("FeatureItem/DetectorTaskList/DetectorTask/Task") or "").strip()
                if t_raw:
                    tasks[idx] = t_raw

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

    unmapped_task: Set[str] = set()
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
        cycs, drn, cq_heur, rox_norm, rox_med = _compute_well_heuristic_cq(rep_arr, arrays, dyes, amp_mask, params)
        if not rox_norm:
            unnorm_rox_wells.append(well)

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

        tmps, dflt, tm_peak, melt_h, melt_missing = _compute_well_melt(
            rep_arr, temps_all, idx, n_pts, melt_mask, mw_lo, mw_hi, params,
        )
        if melt_missing:
            missing_melt_wells.append(well)

        raw_task = (str(vendor_task_by_key.get((idx, target_name)) or "").strip() or None) if has_vendor_file else None
        raw_sample_type = None
        ctrl_role, ctrl_src, ctrl_basis = map_control_role(
            raw_task, raw_sample_type, unmapped_task_out=unmapped_task, well_id=well,
        )
        raw_qty = vendor_qty_by_key.get((idx, target_name)) if has_vendor_file else None
        conc = float(raw_qty) if raw_qty is not None else np.nan
        well_rec = {
            "Reaction_ID": idx + 1, "Well": well, "Row": row_ch, "Column": col_idx,
            "Fluor": rep_name, "Oligo_Combination": target_name,
            "Annealing_Temp_C": anneal_temp, "Template": samples[idx],
            "Task": raw_task, "Sample_Type": raw_sample_type,
            "Control_Role": ctrl_role, "Control_Role_Source": ctrl_src, "Control_Role_Basis": ctrl_basis,
            "Concentration": conc,
            "Conc_Unit": None,
            "Conc_Source": "file:eds_v1_analysis_txt" if not np.isnan(conc) else "not_recorded",
            "Curve_ID": None,
            "Vendor_Task": deprecated_vendor_task(raw_task, raw_sample_type),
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

    log_role_diagnostics(unmapped_task, set(), [], warnings_out=warnings)
    v_cnt = sum(1 for w in wells if w.get("Cq_Source") == "vendor")
    h_cnt = sum(1 for w in wells if w.get("Cq_Source") == "heuristic")
    effective_cq_source = (
        "mixed" if (v_cnt > 0 and h_cnt > 0)
        else ("vendor" if v_cnt > 0 else ("heuristic" if h_cnt > 0 else cq_source))
    )

    bg_method_desc = (
        f"{params.rox_dye_name}-normalised Rn (floor {params.rox_floor}); "
        f"linear baseline from cycle {params.baseline_start_idx + 1} with adaptive end "
        f"(scan >= {params.baseline_scan_start_cycle}, min end {params.baseline_min_end_cycle}, "
        f"{params.baseline_consec_points} consecutive pts > max({params.baseline_step_min_delta}, "
        f"{params.baseline_step_sd_mult}*SD) with SD >= {params.baseline_min_res_sd}, "
        f"end rise > {params.baseline_end_rise_min}, fallback SD {params.baseline_fallback_res_sd})"
    )
    meta = _build_v1_meta(
        exp_xml, ps_xml, tc_info, manifest, n_rows, n_cols, default_temp, warnings,
        plate_format=plate_kind,
        plate_format_src="file:apldbio/sds/plate_setup.xml#PlateKind/Name" if plate_kind_raw else "derived:Rows*Columns",
        bg_method=bg_method_desc,
        bg_method_src="not_recorded" if use_vendor else "derived:EdsAnalysisParams",
        cq_method=effective_cq_method,
        cq_method_src="file:apldbio/sds/analysis_result.txt#Ct" if use_vendor else "derived:EdsAnalysisParams",
        cq_source=effective_cq_source,
        cq_source_src="derived:well_cq_sources",
        cq_source_requested=cq_source,
        n_cycles=int(np.sum(flags == 3)) if len(flags) else None,
        n_cycles_src="derived:sum(TCStageFlags==3)",
        source_type_src="derived:eds_v1_multicomponent",
    )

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
    if any(w.get("Task") is not None for w in wells):
        meta["_sources"]["task"] = "file:apldbio/sds/analysis_result.txt#Task"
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
    anneal_temp = float(default_temp) if default_temp is not None else (
        float(tc_info["annealing_temp_c"]) if tc_info["annealing_temp_c"] is not None else np.nan
    )
    wells, max_cyc = _parse_v1_txt_wells(zf, names, eds_path, n_cols, anneal_temp, thresholds, warnings, cq_source)
    meta = _build_v1_meta(
        exp, ps_xml, tc_info, manifest, n_rows, n_cols, default_temp, warnings,
        plate_format=f"{n_rows}x{n_cols} ({n_rows * n_cols}-well)",
        plate_format_src="derived:Rows*Columns",
        bg_method=None,
        bg_method_src="not_recorded",
        cq_method="Ct reported by instrument software",
        cq_method_src="derived:v1_analysis_result_txt_ct",
        cq_source="vendor",
        cq_source_src="file:apldbio/sds/analysis_result.txt#Ct",
        cq_source_requested=cq_source,
        n_cycles=tc_info["n_cycles"] or (max_cyc or None),
        n_cycles_src="file:apldbio/sds/tcprotocol.xml#TCStage[CYCLING]/NumOfRepetitions" if tc_info["n_cycles"] else "derived:max(len(cycs))",
        source_type_src="derived:eds_v1_analysis_txt",
    )
    if any(w.get("Task") is not None for w in wells):
        meta["_sources"]["task"] = "file:apldbio/sds/analysis_result.txt#Task"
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
