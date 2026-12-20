"""Parse Applied Biosystems QuantStudio .eds archives (Spec v2.0.0 JSON)."""

import json
import logging
from pathlib import Path
import re
from typing import Any, Dict, List, Optional, Set, Tuple
import zipfile

import numpy as np

from qpcr_pipeline.control_roles import deprecated_vendor_task, log_role_diagnostics, map_control_role
from qpcr_pipeline.eds_v1_parser import _epoch_ms_to_iso, _finalize_sources, _parse_manifest
from qpcr_pipeline.errors import InputError
from qpcr_pipeline.thresholds import QCThresholds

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
            arr = amp.get("deltaRn")
            if arr is None:
                arr = amp.get("rn")
            if arr is not None:
                max_len = max(max_len, len(arr))
    return max_len if max_len > 0 else None


def _derive_v2_plate_geometry(plate: Dict[str, Any], summary: Dict[str, Any], eds_path: Path) -> Tuple[int, int]:
    rows = plate.get("rows")
    cols = plate.get("columns")
    if isinstance(rows, int) and isinstance(cols, int) and rows > 0 and cols > 0:
        return rows, cols
    block = str(summary.get("blockType") or plate.get("blockType") or "").strip()
    m = re.match(r"^(?:(\d+)-well|BLOCK_(\d+)W)$", block, re.IGNORECASE)
    well_cnt = (m.group(1) or m.group(2)) if m else None
    if well_cnt and well_cnt in _BLOCK_TYPE_GEOMETRY:
        return _BLOCK_TYPE_GEOMETRY[well_cnt]
    raise InputError(
        f"Cannot determine plate geometry in {eds_path.name}: "
        "missing setup/plate_setup.json rows/columns and recognised blockType."
    )


def _parse_v2_timestamp(val: Any) -> Optional[str]:
    if val is None or isinstance(val, bool):
        return None
    if isinstance(val, (int, float)):
        return _epoch_ms_to_iso(str(int(val)))
    s = str(val).strip()
    if not s:
        return None
    if s.isdigit():
        return _epoch_ms_to_iso(s)
    return s


def _extract_step_temp(obj: Any) -> Optional[float]:
    if not isinstance(obj, dict):
        return None
    for key in ("temperature", "targetTemperature"):
        val = obj.get(key)
        if isinstance(val, (int, float)) and not isinstance(val, bool) and np.isfinite(float(val)):
            return float(val)
    return None


def _summarize_v2_stages(stages_raw: Any, warnings: List[str]) -> Tuple[Optional[str], Optional[float]]:
    if isinstance(stages_raw, str):
        return stages_raw.strip() or None, None
    if not isinstance(stages_raw, list) or not stages_raw:
        return None, None
    parts: List[str] = []
    quant_temps: Set[float] = set()
    for st in stages_raw:
        if not isinstance(st, dict):
            parts.append(str(st))
            continue
        stype = str(st.get("type") or "").strip()
        rep = st.get("repeat")
        steps = st.get("steps") if isinstance(st.get("steps"), list) else []
        has_quant, has_melt = False, False
        for step in steps:
            if not isinstance(step, dict):
                continue
            sub_items = [step]
            segs = step.get("segments")
            if isinstance(segs, list):
                sub_items.extend(seg for seg in segs if isinstance(seg, dict))
            for item in sub_items:
                hold = item.get("hold") if isinstance(item.get("hold"), dict) else {}
                ramp = item.get("ramp") if isinstance(item.get("ramp"), dict) else {}
                h_cp = hold.get("collectionProfile") if isinstance(hold.get("collectionProfile"), dict) else {}
                r_cp = ramp.get("collectionProfile") if isinstance(ramp.get("collectionProfile"), dict) else {}
                i_cp = item.get("collectionProfile") if isinstance(item.get("collectionProfile"), dict) else {}
                proc = str(h_cp.get("processing") or i_cp.get("processing") or "").strip().upper()
                if proc == "QUANT":
                    has_quant = True
                    t_val = _extract_step_temp(ramp)
                    if t_val is None:
                        t_val = _extract_step_temp(hold)
                    if t_val is None:
                        t_val = _extract_step_temp(item)
                    if t_val is not None:
                        quant_temps.add(t_val)
                if str(r_cp.get("collectionMode") or i_cp.get("collectionMode") or "").strip().upper() == "CONTINUOUS":
                    has_melt = True
        label = stype or ("MELT" if has_melt else ("PCR" if has_quant else "STAGE"))
        parts.append(f"{label} x{rep}" if isinstance(rep, int) and rep > 0 else label)
    anneal_temp: Optional[float] = None
    if len(quant_temps) == 1:
        anneal_temp = next(iter(quant_temps))
    elif len(quant_temps) > 1:
        msg = f"Multiple QUANT collection temperatures {sorted(quant_temps)} in setup/run_method.json; Annealing_Temp_C set to NaN."
        logger.warning(msg)
        warnings.append(msg)
    return (" | ".join(parts) or None), anneal_temp


def _parse_eds_v2(
    zf: zipfile.ZipFile,
    names: Set[str],
    eds_path: Path,
    default_temp: Optional[float],
    thresholds: QCThresholds,
    cq_source: str = "auto",
) -> Tuple[Dict, List[Dict]]:
    summary = json.loads(zf.read("summary.json"))
    manifest = _parse_manifest(zf.read("Manifest.mf").decode("utf-8", errors="replace")) if "Manifest.mf" in names else {}
    run_sum = json.loads(zf.read("run/run_summary.json")) if "run/run_summary.json" in names else {}
    run_method = json.loads(zf.read("setup/run_method.json")) if "setup/run_method.json" in names else {}
    plate = json.loads(zf.read("setup/plate_setup.json")) if "setup/plate_setup.json" in names else {}
    analysis = json.loads(zf.read("primary/analysis_result.json")) if "primary/analysis_result.json" in names else {}
    multi = json.loads(zf.read("primary/multicomponent_data.json")) if "primary/multicomponent_data.json" in names else {}

    n_rows, n_cols = _derive_v2_plate_geometry(plate, summary, eds_path)
    warnings: List[str] = []

    n_cycles = derive_eds_n_cycles(analysis)
    if n_cycles is None:
        msg = "Could not derive n_cycles from primary/analysis_result.json amplification arrays."
        logger.warning(msg)
        warnings.append(msg)

    inst_type = str(summary.get("instrumentType") or "").strip()
    block_type = str(summary.get("blockType") or plate.get("blockType") or "").strip()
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
    thermal_protocol, anneal_from_stages = _summarize_v2_stages(run_method.get("stages"), warnings)

    file_api_str = f"{manifest.get('Implementation-Title', '').strip()} {manifest.get('Implementation-Version', '').strip()}".strip() or None
    spec_ver = (manifest.get("Specification-Version") or "").strip() or str(summary.get("specVersion") or "").strip() or None
    exp_name = str(summary.get("name") or summary.get("experimentName") or "").strip() or None
    start_raw = run_sum.get("startTime") if run_sum.get("startTime") is not None else summary.get("createdTime")
    end_raw = run_sum.get("endTime") if run_sum.get("endTime") is not None else summary.get("modifiedTime")
    primary_an = (summary.get("analysis") or {}).get("primary") if isinstance(summary.get("analysis"), dict) else {}
    primary_an = primary_an if isinstance(primary_an, dict) else {}
    an_ver = str(primary_an.get("version") or "").strip() or None
    raw_algos = primary_an.get("algorithms")
    an_algos = [
        f"{str(a.get('name') or '').strip()} {str(a.get('version') or '').strip()}".strip()
        for a in raw_algos
        if isinstance(a, dict) and (a.get("name") or a.get("version"))
    ] if isinstance(raw_algos, list) else []
    reg_label = str(summary.get("regulatoryLabel") or "").strip() or None
    fw_str = str(run_sum.get("firmwareVersion") or "").strip() or None
    primary_id = str(primary_an.get("id") or "").strip()
    sw_parts: List[str] = []
    if primary_id and an_ver:
        sw_parts.append(f"{primary_id} {an_ver}")
    elif an_ver:
        sw_parts.append(an_ver)
    if an_algos:
        sw_parts.append(", ".join(an_algos))
    if fw_str:
        sw_parts.append(f"FW {fw_str}")
    software_str: Optional[str] = "; ".join(sw_parts) if sw_parts else file_api_str
    if sw_parts:
        software_src = "file:summary.json#analysis.primary+run/run_summary.json#firmwareVersion"
    elif file_api_str:
        software_src = "file:Manifest.mf#Implementation-Title+Implementation-Version"
    else:
        software_src = "not_recorded"

    b_starts: List[int] = []
    b_ends: List[int] = []
    for wr in analysis.get("wellResults", []):
        for rr in wr.get("reactionResults", []):
            amp = rr.get("amplificationResult") or {}
            bs = amp.get("ctBaselineStart") if amp.get("ctBaselineStart") is not None else amp.get("baselineStart")
            be = amp.get("ctBaselineEnd") if amp.get("ctBaselineEnd") is not None else amp.get("baselineEnd")
            if isinstance(bs, (int, float)) and not isinstance(bs, bool) and np.isfinite(float(bs)):
                b_starts.append(int(bs))
            if isinstance(be, (int, float)) and not isinstance(be, bool) and np.isfinite(float(be)):
                b_ends.append(int(be))
    if b_starts and b_ends:
        bg_method_str: Optional[str] = f"Auto/Per-well baseline (cycles {min(b_starts)}–{max(b_ends)})"
        bg_method_src = "file:primary/analysis_result.json#ctBaselineStart,ctBaselineEnd"
    else:
        bg_method_str = None
        bg_method_src = "not_recorded"

    meta: Dict[str, Any] = {
        "source_type": "eds",
        "eds_spec_version": spec_ver,
        "experiment_id": exp_name,
        "run_id": str(summary.get("runStatus") or "").strip() or None,
        "experimenter_id": None,
        "instrument": instrument,
        "date_made": _parse_v2_timestamp(start_raw),
        "date_updated": _parse_v2_timestamp(end_raw),
        "plate_format": f"{n_rows}x{n_cols} ({n_rows * n_cols}-well)",
        "block_type": block_type or None,
        "software": software_str,
        "file_api": file_api_str,
        "analysis_version": an_ver,
        "analysis_algorithms": an_algos or None,
        "regulatory_label": reg_label,
        "bg_method": bg_method_str,
        "cq_method": "Cq reported by instrument software",
        "cq_source": "vendor",
        "cq_source_requested": cq_source,
        "thermal_protocol": thermal_protocol,
        "lid_temp_c": lid_temp_c,
        "sample_volume": sample_volume,
        "passive_reference": str(plate.get("passiveReference") or "").strip() or None,
        "instrument_serial": str(run_sum.get("instrumentSerialNumber") or "").strip() or None,
        "firmware": str(run_sum.get("firmwareVersion") or "").strip() or None,
        "row_temp_map": {},
        "n_cycles": n_cycles,
        "warnings": warnings,
    }
    sources = {
        "source_type": "derived:eds_v2_json",
        "eds_spec_version": "file:Manifest.mf#Specification-Version" if manifest.get("Specification-Version") else "file:summary.json#specVersion",
        "experiment_id": "file:summary.json#name" if summary.get("name") else "file:summary.json#experimentName",
        "run_id": "file:summary.json#runStatus",
        "experimenter_id": "not_recorded",
        "instrument": "file:summary.json#instrumentType+blockType" if (inst_type and block_type) else "file:summary.json#instrumentType",
        "date_made": "file:run/run_summary.json#startTime" if run_sum.get("startTime") is not None else "file:summary.json#createdTime",
        "date_updated": "file:run/run_summary.json#endTime" if run_sum.get("endTime") is not None else "file:summary.json#modifiedTime",
        "plate_format": "derived:blockType" if block_type else "derived:rows*columns",
        "block_type": "file:summary.json#blockType" if summary.get("blockType") else "file:setup/plate_setup.json#blockType",
        "software": software_src,
        "file_api": "file:Manifest.mf#Implementation-Title+Implementation-Version",
        "analysis_version": "file:summary.json#analysis.primary.version",
        "analysis_algorithms": "file:summary.json#analysis.primary.algorithms",
        "regulatory_label": "file:summary.json#regulatoryLabel",
        "bg_method": bg_method_src,
        "cq_method": "derived:v2_analysis_result_json_cq",
        "cq_source": "file:primary/analysis_result.json#cq",
        "cq_source_requested": "recorded:cli_arg",
        "thermal_protocol": "file:setup/run_method.json#stages",
        "lid_temp_c": "file:setup/run_method.json#coverTemperature",
        "sample_volume": "file:setup/run_method.json#sampleVolume",
        "passive_reference": "file:setup/plate_setup.json#passiveReference",
        "instrument_serial": "file:run/run_summary.json#instrumentSerialNumber",
        "firmware": "file:run/run_summary.json#firmwareVersion",
        "n_cycles": "derived:max(len(deltaRn))",
        "annealing_temp_c": "cli" if default_temp is not None else (
            "derived:run_method.json stages" if anneal_from_stages is not None else "not_recorded"
        ),
    }
    meta["_sources"] = _finalize_sources(meta, sources)
    for key in (
        "experiment_id", "run_id", "instrument", "date_made", "date_updated",
        "thermal_protocol", "lid_temp_c", "sample_volume", "passive_reference",
        "instrument_serial", "firmware",
    ):
        if meta.get(key) is None:
            msg = f"Metadata field '{key}' not recorded in .eds archive."
            logger.warning(msg)
            warnings.append(msg)

    anneal_temp = float(default_temp) if default_temp is not None else (
        float(anneal_from_stages) if anneal_from_stages is not None else np.nan
    )
    setup_by_idx = {w["index"]: w for w in plate.get("wells", [])}
    setup_task_by_key: Dict[Tuple[int, str], Optional[str]] = {}
    setup_qty_by_key: Dict[Tuple[int, str], float] = {}
    for w in plate.get("wells", []):
        w_idx = w.get("index")
        if w_idx is None:
            continue
        for ta in w.get("targetAssignments") or []:
            if isinstance(ta, dict) and ta.get("targetName"):
                t_name_key = str(ta["targetName"])
                t_val = str(ta.get("task") or "").strip() or None
                if t_val is not None:
                    setup_task_by_key[(w_idx, t_name_key)] = t_val
                q_raw = ta.get("quantity")
                if isinstance(q_raw, (int, float)) and not isinstance(q_raw, bool) and np.isfinite(q_raw) and q_raw > 0:
                    setup_qty_by_key[(w_idx, t_name_key)] = float(q_raw)
                elif q_raw is not None and str(q_raw).strip() != "":
                    s_name = str(w.get("sampleName") or "").strip() or f"well_index={w_idx}"
                    msg = f"Invalid or non-positive quantity {q_raw!r} in plate_setup.json for sample '{s_name}' (target '{t_name_key}'); treating as missing."
                    logger.warning(msg)
                    warnings.append(msg)
    sample_type_by_name: Dict[str, Optional[str]] = {}
    dup_sample_names: Set[str] = set()
    for s in plate.get("samples", []):
        if isinstance(s, dict) and s.get("name"):
            sname = str(s["name"]).strip()
            stype = str(s.get("type") or "").strip() or None
            if sname in sample_type_by_name:
                dup_sample_names.add(sname)
                sample_type_by_name[sname] = None
            else:
                sample_type_by_name[sname] = stype
    if dup_sample_names:
        msg = f"Duplicate sample names in plate_setup.json ({', '.join(sorted(dup_sample_names))}); Sample_Type set to None."
        logger.warning(msg)
        warnings.append(msg)
    unmapped_task: Set[str] = set()
    unmapped_stype: Set[str] = set()
    role_conflicts: List[str] = []
    used_rr_task = False
    used_ta_task = False
    target_reporter = {
        str(t["name"]): str(t.get("reporter") or "").strip() or None
        for t in plate.get("targets", [])
        if isinstance(t, dict) and t.get("name")
    }
    passive_ref = str(plate.get("passiveReference") or "").strip() or None
    rox_med_by_idx: Dict[int, float] = {}
    if passive_ref:
        for mw in multi.get("wellData", []):
            w_idx = mw.get("wellIndex")
            if w_idx is None:
                continue
            for dd in mw.get("dyeData", []):
                if str(dd.get("dyeName") or "").strip() == passive_ref:
                    fl_arr = np.array(dd.get("fluorescences") or [], dtype=float)
                    if len(fl_arr) and np.any(np.isfinite(fl_arr)):
                        rox_med_by_idx[w_idx] = float(np.nanmedian(fl_arr))
                    break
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
            raw_arr = amp.get("deltaRn")
            if raw_arr is None:
                raw_arr = amp.get("rn")
            drn = np.array(raw_arr if raw_arr is not None else [], dtype=float)
            cycs = np.arange(1, len(drn) + 1, dtype=float)
            tmps = np.array(melt.get("derivativeRnTemperatures") or [], dtype=float)
            dflt = np.array(melt.get("derivativeRn") or [], dtype=float)
            peaks = melt.get("peaks") or []
            if peaks:
                best_peak = max(
                    peaks,
                    key=lambda p: float(p["percentage"] if p.get("percentage") is not None else (p["height"] if p.get("height") is not None else 0)),
                )
                tm_peak = float(best_peak["temperature"])
            elif len(dflt) and len(tmps) == len(dflt):
                tm_peak = float(tmps[np.argmax(dflt)])
            else:
                tm_peak = np.nan

            raw_flags = amp.get("flags")
            flag_parts: List[str] = []
            if isinstance(raw_flags, list):
                flag_parts.extend(str(f) for f in raw_flags if f is not None and str(f).strip())
            elif raw_flags is not None and str(raw_flags).strip():
                flag_parts.append(str(raw_flags).strip())
            if rr.get("curveQCFailed"):
                flag_parts.append("curveQCFailed")
            qc_issues = rr.get("resultQCIssues")
            if isinstance(qc_issues, list):
                flag_parts.extend(str(x) for x in qc_issues if x is not None and str(x).strip())
            elif qc_issues is not None and str(qc_issues).strip():
                flag_parts.append(str(qc_issues).strip())

            rr_task = str(rr.get("task") or "").strip() or None
            ta_task = setup_task_by_key.get((idx, target))
            if rr_task is not None:
                used_rr_task = True
                raw_task = rr_task
            elif ta_task is not None:
                used_ta_task = True
                raw_task = ta_task
            else:
                raw_task = None
            raw_sample_type = sample_type_by_name.get(sample.strip())
            ctrl_role, ctrl_src, ctrl_basis = map_control_role(
                raw_task, raw_sample_type,
                unmapped_task_out=unmapped_task,
                unmapped_sample_type_out=unmapped_stype,
                conflict_out=role_conflicts,
                well_id=well,
            )

            raw_qty = setup_qty_by_key.get((idx, target))
            conc = float(raw_qty) if raw_qty is not None else np.nan
            wells.append({
                "Reaction_ID": idx + 1,
                "Well": well,
                "Row": row_ch,
                "Column": col_idx,
                "Fluor": target_reporter.get(target),
                "Oligo_Combination": target,
                "Annealing_Temp_C": anneal_temp,
                "Template": sample,
                "Task": raw_task,
                "Sample_Type": raw_sample_type,
                "Control_Role": ctrl_role,
                "Control_Role_Source": ctrl_src,
                "Control_Role_Basis": ctrl_basis,
                "Concentration": conc,
                "Conc_Unit": None,
                "Conc_Source": "file:eds_v2_plate_setup" if not np.isnan(conc) else "not_recorded",
                "Curve_ID": None,
                "Cq": cq,
                "Cq_Adj": thresholds.undetermined_cq if np.isnan(cq) else cq,
                "Cq_Source": "vendor",
                "Amplified": not np.isnan(cq),
                "Vendor_Amp_Status": str(amp.get("ampStatus") or "").strip() or None,
                "Vendor_Omitted": bool(rr.get("omitted")),
                "Vendor_Flags": ", ".join(flag_parts) if flag_parts else None,
                "Vendor_Task": deprecated_vendor_task(raw_task, raw_sample_type),
                "Max_RFU": float(np.max(drn)) if len(drn) else np.nan,
                "End_RFU": float(drn[-1]) if len(drn) else np.nan,
                "Min_RFU": float(np.min(drn)) if len(drn) else np.nan,
                "Tm_C": tm_peak,
                "Melt_Peak_dFdT": float(np.max(dflt)) if len(dflt) else np.nan,
                "ROX_Median": rox_med_by_idx[idx] if idx in rox_med_by_idx else np.nan,
                "Bubble_Found": bool(bubble_by_idx.get(idx)),
                "cycs": cycs,
                "fls": drn,
                "tmps": tmps,
                "dflt": dflt,
            })

    if used_rr_task and used_ta_task:
        meta["_sources"]["task"] = (
            "file:primary/analysis_result.json#wellResults[].reactionResults[].task"
            "+setup/plate_setup.json#wells[].targetAssignments[].task"
        )
    elif used_rr_task:
        meta["_sources"]["task"] = "file:primary/analysis_result.json#wellResults[].reactionResults[].task"
    elif used_ta_task:
        meta["_sources"]["task"] = "file:setup/plate_setup.json#wells[].targetAssignments[].task"
    else:
        meta["_sources"]["task"] = "not_recorded"
    meta["_sources"]["sample_type"] = (
        "file:setup/plate_setup.json#samples[].type"
        if any(w.get("Sample_Type") is not None for w in wells)
        else "not_recorded"
    )
    log_role_diagnostics(unmapped_task, unmapped_stype, role_conflicts, warnings_out=warnings)
    return meta, wells
