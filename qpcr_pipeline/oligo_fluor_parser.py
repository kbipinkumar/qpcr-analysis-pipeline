"""Parser for non-qPCR oligo fluorescence .eds archives (QuantStudio v2 JSON & v1 XML)."""

import json
import logging
from pathlib import Path
from typing import Any, Dict, List, Optional, Set, Tuple
import xml.etree.ElementTree as ET
import zipfile

import numpy as np

from qpcr_pipeline.eds_v1_parser import _epoch_ms_to_iso, _finalize_sources, _parse_manifest, _parse_v1_plate_geometry
from qpcr_pipeline.eds_v2_parser import _derive_v2_plate_geometry, _parse_v2_timestamp
from qpcr_pipeline.errors import InputError

logger = logging.getLogger("qpcr_pipeline")


def is_oligo_fluorescence_eds(eds_path: Path) -> bool:
    """Return True if an .eds archive is clearly a non-qPCR oligo fluorescence acquisition."""
    if eds_path.suffix.lower() != ".eds" or not eds_path.is_file():
        return False
    try:
        with zipfile.ZipFile(eds_path, "r") as zf:
            names = set(zf.namelist())
            if "summary.json" in names:
                return (
                    "primary/analysis_result.json" not in names
                    and "primary/multicomponent_data.json" in names
                )
            if "apldbio/sds/multicomponentdata.xml" in names and "apldbio/sds/analysis_result.txt" not in names:
                mc_xml = ET.fromstring(zf.read("apldbio/sds/multicomponentdata.xml"))
                flags = json.loads(mc_xml.findtext("TCStageFlags") or "[]")
                if not isinstance(flags, list) or not (0 < len(flags) <= 5):
                    return False
                if "apldbio/sds/tcprotocol.xml" in names:
                    tc_xml = ET.fromstring(zf.read("apldbio/sds/tcprotocol.xml"))
                    for st in tc_xml.findall(".//TCStage"):
                        reps_txt = (st.findtext("NumOfRepetitions") or "").strip()
                        if reps_txt.isdigit() and int(reps_txt) > 1:
                            return False
                return True
    except (zipfile.BadZipFile, OSError, UnicodeDecodeError, ET.ParseError, json.JSONDecodeError):
        return False
    return False


def _extract_v2_read_stages(stages_raw: Any) -> List[Dict[str, Any]]:
    """Return ordered list of QUANT collection steps, expanding stage repetitions."""
    reads: List[Dict[str, Any]] = []
    if not isinstance(stages_raw, list):
        return reads
    for st_idx, st in enumerate(stages_raw):
        if not isinstance(st, dict):
            continue
        stype = str(st.get("type") or "").strip().upper()
        rep_raw = st.get("repeat")
        reps = int(rep_raw) if isinstance(rep_raw, int) and not isinstance(rep_raw, bool) and rep_raw > 0 else 1
        for _rep_i in range(reps):
            for step in st.get("steps") or []:
                if not isinstance(step, dict):
                    continue
                hold = step.get("hold") if isinstance(step.get("hold"), dict) else {}
                ramp = step.get("ramp") if isinstance(step.get("ramp"), dict) else {}
                cp = hold.get("collectionProfile") if isinstance(hold.get("collectionProfile"), dict) else {}
                if str(cp.get("processing") or "").strip().upper() != "QUANT":
                    continue
                t_val = ramp.get("temperature") if ramp.get("temperature") is not None else ramp.get("targetTemperature")
                temp_c = float(t_val) if isinstance(t_val, (int, float)) and not isinstance(t_val, bool) else None
                dur = hold.get("duration")
                read_num = len(reads) + 1
                t_lbl = f"{int(temp_c) if temp_c is not None and float(temp_c).is_integer() else temp_c} °C" if temp_c is not None else "n/a"
                if read_num == 1 and stype == "HOLD":
                    suffix = "Pre"
                elif stype == "POST_READ":
                    suffix = "Post"
                else:
                    suffix = f"Stage {st_idx + 1}"
                reads.append({
                    "read_index": len(reads),
                    "label": f"Read {read_num}: {t_lbl} ({suffix})",
                    "short_label": f"{t_lbl} {suffix}".strip(),
                    "temp_c": temp_c,
                    "duration_s": dur,
                    "stage_type": stype or None,
                })
    return reads


def _parse_v2_oligo_fluor(zf: zipfile.ZipFile, names: Set[str], eds_path: Path) -> Tuple[Dict[str, Any], List[Dict[str, Any]]]:
    summary = json.loads(zf.read("summary.json").decode("utf-8"))
    manifest = _parse_manifest(zf.read("Manifest.mf").decode("utf-8", errors="replace")) if "Manifest.mf" in names else {}
    run_sum = json.loads(zf.read("run/run_summary.json").decode("utf-8")) if "run/run_summary.json" in names else {}
    run_method = json.loads(zf.read("setup/run_method.json").decode("utf-8")) if "setup/run_method.json" in names else {}
    plate = json.loads(zf.read("setup/plate_setup.json").decode("utf-8")) if "setup/plate_setup.json" in names else {}
    multi = json.loads(zf.read("primary/multicomponent_data.json").decode("utf-8")) if "primary/multicomponent_data.json" in names else {}

    n_rows, n_cols = _derive_v2_plate_geometry(plate, summary, eds_path)
    warnings: List[str] = []
    reads = _extract_v2_read_stages(run_method.get("stages"))
    reads_from_method = bool(reads)

    inst_type = str(summary.get("instrumentType") or "").strip()
    sum_block = str(summary.get("blockType") or "").strip()
    plate_block = str(plate.get("blockType") or "").strip()
    block_type = sum_block or plate_block
    block_src = "summary.json#blockType" if sum_block else ("setup/plate_setup.json#blockType" if plate_block else None)
    instrument = f"{inst_type} ({block_type})" if (inst_type and block_type) else (inst_type or None)
    inst_src = (
        f"file:summary.json#instrumentType+{block_src}"
        if (inst_type and block_src)
        else ("file:summary.json#instrumentType" if inst_type else "not_recorded")
    )
    if block_src:
        plate_src = f"derived:{block_src}"
    elif plate.get("rows") is not None and plate.get("columns") is not None:
        plate_src = "derived:setup/plate_setup.json#rows*columns"
    else:
        plate_src = "derived:summary.json#rows*columns"
    passive_ref = str(plate.get("passiveReference") or "").strip() or None
    lid_raw = run_method.get("coverTemperature")
    vol_raw = run_method.get("sampleVolume")
    primary_an = (summary.get("analysis") or {}).get("primary") if isinstance(summary.get("analysis"), dict) else {}
    primary_an = primary_an if isinstance(primary_an, dict) else {}
    an_ver = str(primary_an.get("version") or "").strip() or None
    fw_str = str(run_sum.get("firmwareVersion") or "").strip() or None
    sw_parts = [p for p in [f"{primary_an.get('id') or ''} {an_ver or ''}".strip(), f"FW {fw_str}" if fw_str else ""] if p]

    target_reporter: Dict[str, str] = {}
    for t in plate.get("targets") or []:
        if isinstance(t, dict) and t.get("name"):
            rep = str(t.get("reporter") or "").strip()
            if rep:
                target_reporter[str(t["name"]).strip()] = rep

    mc_by_idx: Dict[int, Dict[str, Any]] = {}
    all_dyes: List[str] = []
    n_timepoints = 0
    for mw in multi.get("wellData") or []:
        w_idx = mw.get("wellIndex")
        if w_idx is None:
            continue
        w_idx_int = int(w_idx)
        if not (0 <= w_idx_int < n_rows * n_cols):
            raise InputError(f"Out-of-range wellIndex {w_idx_int} for {n_rows}x{n_cols} plate in {eds_path.name}")
        mc_by_idx[w_idx_int] = mw
        for dd in mw.get("dyeData") or []:
            dn = str(dd.get("dyeName") or "").strip()
            if dn and dn != passive_ref and dn not in all_dyes:
                all_dyes.append(dn)
            fl = dd.get("fluorescences") or []
            n_timepoints = max(n_timepoints, len(fl))

    if reads and n_timepoints > 0 and len(reads) != n_timepoints:
        raise InputError(
            f"QUANT read count ({len(reads)}) does not match recorded fluorescence length ({n_timepoints}) in {eds_path.name}"
        )

    if not reads and n_timepoints > 0:
        msg = f"No QUANT stages in setup/run_method.json; synthesizing {n_timepoints} read label(s) from fluorescence arrays (stage_type unavailable)."
        logger.warning(msg)
        warnings.append(msg)
        reads = [
            {"read_index": i, "label": f"Read {i + 1}", "short_label": f"Read {i + 1}", "temp_c": None, "duration_s": None, "stage_type": None}
            for i in range(n_timepoints)
        ]
    elif any(r.get("stage_type") is None for r in reads):
        msg = "One or more QUANT stages in setup/run_method.json lack an explicit stage type."
        logger.warning(msg)
        warnings.append(msg)

    setup_by_idx: Dict[int, Dict[str, Any]] = {}
    for w in plate.get("wells") or []:
        if w.get("index") is not None:
            w_idx_int = int(w["index"])
            if not (0 <= w_idx_int < n_rows * n_cols):
                raise InputError(f"Out-of-range setup well index {w_idx_int} for {n_rows}x{n_cols} plate in {eds_path.name}")
            setup_by_idx[w_idx_int] = w

    active_dyes = sorted(set(target_reporter.values()) | set(all_dyes))
    unresolved_rep_wells: List[str] = []
    records: List[Dict[str, Any]] = []
    for idx in range(n_rows * n_cols):
        row_ch = chr(65 + idx // n_cols)
        col_idx = (idx % n_cols) + 1
        well = f"{row_ch}{col_idx}"
        sw = setup_by_idx.get(idx)
        assigned = sw is not None
        sample_name = str(sw.get("sampleName") or "").strip() if sw else ""
        ta_list = (sw.get("targetAssignments") or []) if sw else []
        target_name = str(ta_list[0].get("targetName") or "").strip() if (ta_list and isinstance(ta_list[0], dict)) else ""
        mw = mc_by_idx.get(idx, {})
        bubble = bool(mw.get("bubbleFound"))
        temps_arr = mw.get("temperatures") or []
        dye_map = {str(dd.get("dyeName") or "").strip(): (dd.get("fluorescences") or []) for dd in (mw.get("dyeData") or [])}
        rox_arr = dye_map.get(passive_ref or "", [])

        rep_dye: Optional[str] = target_reporter.get(target_name)
        if not rep_dye:
            well_non_passive = [dn for dn in dye_map if dn and dn != passive_ref]
            if len(well_non_passive) == 1:
                rep_dye = well_non_passive[0]
        if not rep_dye:
            if not assigned and not dye_map:
                continue
            unresolved_rep_wells.append(well)
            sig_arr: List[Any] = []
        else:
            sig_arr = dye_map.get(rep_dye, [])
            if not sig_arr and not assigned:
                continue

        for r_info in reads:
            ri = r_info["read_index"]
            sig_val = float(sig_arr[ri]) if ri < len(sig_arr) and sig_arr[ri] is not None else np.nan
            rox_val = float(rox_arr[ri]) if ri < len(rox_arr) and rox_arr[ri] is not None else np.nan
            t_val = r_info["temp_c"]
            if t_val is None and ri < len(temps_arr) and temps_arr[ri] is not None:
                t_val = float(temps_arr[ri])
            records.append({
                "Well_Index": idx,
                "Well": well,
                "Row": row_ch,
                "Column": col_idx,
                "Assigned": assigned,
                "Target": target_name or "Unassigned",
                "Sample_Name": sample_name or "Unassigned",
                "Dye": rep_dye or "Unresolved",
                "Read_Index": ri,
                "Read_Label": r_info["label"],
                "Read_Short": r_info["short_label"],
                "Temp_C": t_val,
                "Signal": sig_val,
                "ROX_Signal": rox_val,
                "Bubble_Found": bubble,
            })

    if unresolved_rep_wells:
        msg = f"Unresolved reporter dye for well(s): {', '.join(unresolved_rep_wells)}"
        logger.warning(msg)
        warnings.append(msg)

    meta: Dict[str, Any] = {
        "source_type": "eds_oligo_fluorescence",
        "eds_spec_version": (manifest.get("Specification-Version") or "").strip() or str(summary.get("specVersion") or "").strip() or None,
        "experiment_id": str(summary.get("name") or summary.get("experimentName") or "").strip() or None,
        "run_id": str(summary.get("runStatus") or "").strip() or None,
        "experimenter_id": None,
        "instrument": instrument,
        "date_made": _parse_v2_timestamp(run_sum.get("startTime") if run_sum.get("startTime") is not None else summary.get("createdTime")),
        "date_updated": _parse_v2_timestamp(run_sum.get("endTime") if run_sum.get("endTime") is not None else summary.get("modifiedTime")),
        "plate_format": f"{n_rows}x{n_cols} ({n_rows * n_cols}-well)",
        "n_rows": n_rows,
        "n_cols": n_cols,
        "software": "; ".join(sw_parts) if sw_parts else None,
        "lid_temp_c": str(lid_raw).strip() if lid_raw is not None and str(lid_raw).strip() else None,
        "sample_volume": str(vol_raw).strip() if vol_raw is not None and str(vol_raw).strip() else None,
        "passive_reference": passive_ref,
        "active_dyes": active_dyes,
        "instrument_serial": str(run_sum.get("instrumentSerialNumber") or "").strip() or None,
        "firmware": fw_str,
        "total_timepoints": len(reads),
        "reads": reads,
        "warnings": warnings,
    }
    sources = {
        "source_type": "derived:eds_v2_multicomponent_json",
        "eds_spec_version": "file:Manifest.mf#Specification-Version" if manifest.get("Specification-Version") else "file:summary.json#specVersion",
        "experiment_id": "file:summary.json#name" if summary.get("name") else "file:summary.json#experimentName",
        "run_id": "file:summary.json#runStatus",
        "experimenter_id": "not_recorded",
        "instrument": inst_src,
        "date_made": "file:run/run_summary.json#startTime" if run_sum.get("startTime") is not None else "file:summary.json#createdTime",
        "date_updated": "file:run/run_summary.json#endTime" if run_sum.get("endTime") is not None else "file:summary.json#modifiedTime",
        "plate_format": plate_src,
        "software": "file:summary.json#analysis.primary+run/run_summary.json#firmwareVersion",
        "lid_temp_c": "file:setup/run_method.json#coverTemperature",
        "sample_volume": "file:setup/run_method.json#sampleVolume",
        "passive_reference": "file:setup/plate_setup.json#passiveReference",
        "instrument_serial": "file:run/run_summary.json#instrumentSerialNumber",
        "firmware": "file:run/run_summary.json#firmwareVersion",
        "total_timepoints": "derived:setup/run_method.json#QUANT_steps" if reads_from_method else "derived:primary/multicomponent_data.json#fluorescences",
        "reads_stage_type": "file:setup/run_method.json#stages[].type" if (reads and all(r.get("stage_type") is not None for r in reads)) else "not_recorded",
    }
    meta["_sources"] = _finalize_sources(meta, sources)
    return meta, records


def _parse_v1_oligo_fluor(zf: zipfile.ZipFile, names: Set[str], eds_path: Path) -> Tuple[Dict[str, Any], List[Dict[str, Any]]]:
    for req in ("apldbio/sds/experiment.xml", "apldbio/sds/plate_setup.xml", "apldbio/sds/multicomponentdata.xml"):
        if req not in names:
            raise InputError(f"Missing required EDS v1 member '{req}' in {eds_path.name}")
    exp_xml = ET.fromstring(zf.read("apldbio/sds/experiment.xml"))
    ps_xml, n_rows, n_cols = _parse_v1_plate_geometry(zf, names, eds_path)
    mc_xml = ET.fromstring(zf.read("apldbio/sds/multicomponentdata.xml"))
    manifest = _parse_manifest(zf.read("apldbio/sds/Manifest.mf").decode("utf-8", errors="replace")) if "apldbio/sds/Manifest.mf" in names else {}
    warnings: List[str] = []

    samples: Dict[int, str] = {}
    targets: Dict[int, str] = {}
    reporters: Dict[int, str] = {}
    for fm in ps_xml.findall("FeatureMap"):
        fid = fm.findtext("Feature/Id")
        for fv in fm.findall("FeatureValue"):
            idx = int(fv.findtext("Index"))
            if not (0 <= idx < n_rows * n_cols):
                raise InputError(f"Out-of-range v1 well index {idx} for {n_rows}x{n_cols} plate in {eds_path.name}")
            if fid == "sample":
                samples[idx] = (fv.findtext("FeatureItem/Sample/Name") or "").strip()
            elif fid == "detector-task":
                dt = fv.find("FeatureItem/DetectorTaskList/DetectorTask")
                if dt is not None:
                    targets[idx] = (dt.findtext("Detector/Name") or "").strip()
                    reporters[idx] = (dt.findtext("Detector/Reporter") or "").strip()

    passive_ref = (ps_xml.findtext("PassiveReferenceDye") or "").strip() or None
    temps_raw = (mc_xml.findtext("SampleTemperatures") or "").strip().split()
    temps_list = [float(t) for t in temps_raw] if temps_raw else []
    dye_lists: Dict[int, List[str]] = {}
    for dd in mc_xml.findall("DyeData"):
        w_idx = int(dd.attrib["WellIndex"])
        if not (0 <= w_idx < n_rows * n_cols):
            raise InputError(f"Out-of-range v1 DyeData WellIndex {w_idx} for {n_rows}x{n_cols} plate in {eds_path.name}")
        dye_lists[w_idx] = [d.strip() for d in (dd.findtext("DyeList") or "").strip("[]").split(",") if d.strip()]
    sig_data: Dict[int, List[List[float]]] = {}
    for sd in mc_xml.findall("SignalData"):
        w_idx = int(sd.attrib["WellIndex"])
        if not (0 <= w_idx < n_rows * n_cols):
            raise InputError(f"Out-of-range v1 SignalData WellIndex {w_idx} for {n_rows}x{n_cols} plate in {eds_path.name}")
        ch_arrays: List[List[float]] = []
        for ch_el in sd.findall("ChannelData"):
            vals = json.loads(ch_el.text or "[]")
            if isinstance(vals, list):
                if vals and isinstance(vals[0], list):
                    ch_arrays.extend(vals)
                else:
                    ch_arrays.append(vals)
        sig_data[w_idx] = ch_arrays

    n_pts = max((len(arr[0]) for arr in sig_data.values() if arr), default=1)
    v1_stage_warn = "v1 multicomponentdata.xml lacks thermal stage types; synthesized read stage_type set to None."
    logger.warning(v1_stage_warn)
    warnings.append(v1_stage_warn)
    reads = [
        {
            "read_index": i,
            "label": f"Read {i + 1}",
            "short_label": f"Read {i + 1}",
            "temp_c": None,
            "duration_s": None,
            "stage_type": None,
        }
        for i in range(n_pts)
    ]

    active_dyes = sorted({r for r in reporters.values() if r})
    unresolved_wells: List[str] = []
    records: List[Dict[str, Any]] = []
    for idx in sorted(set(samples.keys()) | set(sig_data.keys())):
        row_ch, col_idx = chr(65 + idx // n_cols), (idx % n_cols) + 1
        well = f"{row_ch}{col_idx}"
        assigned = idx in samples
        dyes = dye_lists.get(idx, [])
        arrays = sig_data.get(idx, [])
        rep: Optional[str] = reporters.get(idx)
        if not rep:
            non_pass = [d for d in dyes if d != passive_ref]
            if len(non_pass) == 1:
                rep = non_pass[0]
        if not rep and not assigned and not arrays:
            continue
        if not rep and (assigned or arrays):
            unresolved_wells.append(well)

        sig_arr = arrays[dyes.index(rep)] if (rep and rep in dyes and dyes.index(rep) < len(arrays)) else []
        rox_arr = arrays[dyes.index(passive_ref)] if (passive_ref and passive_ref in dyes and dyes.index(passive_ref) < len(arrays)) else []
        if len(temps_list) >= (idx + 1) * n_pts:
            w_temps = temps_list[idx * n_pts:(idx + 1) * n_pts]
        elif len(temps_list) == n_pts:
            w_temps = temps_list
        else:
            w_temps = []

        for r_info in reads:
            ri = r_info["read_index"]
            records.append({
                "Well_Index": idx,
                "Well": well,
                "Row": row_ch,
                "Column": col_idx,
                "Assigned": assigned,
                "Target": targets.get(idx) or "Unassigned",
                "Sample_Name": samples.get(idx) or "Unassigned",
                "Dye": rep or "Unresolved",
                "Read_Index": ri,
                "Read_Label": r_info["label"],
                "Read_Short": r_info["short_label"],
                "Temp_C": w_temps[ri] if ri < len(w_temps) else None,
                "Signal": float(sig_arr[ri]) if ri < len(sig_arr) else np.nan,
                "ROX_Signal": float(rox_arr[ri]) if ri < len(rox_arr) else np.nan,
                "Bubble_Found": False,
            })

    if unresolved_wells:
        msg = f"Unresolved reporter dye for v1 well(s): {', '.join(unresolved_wells)}"
        logger.warning(msg)
        warnings.append(msg)

    v1_start_txt = exp_xml.findtext("RunStartTime")
    v1_created_txt = exp_xml.findtext("CreatedTime")
    v1_end_txt = exp_xml.findtext("RunEndTime")
    v1_mod_txt = exp_xml.findtext("ModifiedTime")
    meta = {
        "source_type": "eds_oligo_fluorescence",
        "eds_spec_version": (manifest.get("Specification-Version") or "").strip() or None,
        "experiment_id": (exp_xml.findtext("Name") or "").strip() or None,
        "run_id": (exp_xml.findtext("RunState") or "").strip() or None,
        "experimenter_id": (exp_xml.findtext("Operator") or "").strip() or None,
        "instrument": (exp_xml.findtext("InstrumentTypeId") or "").strip() or None,
        "date_made": _epoch_ms_to_iso(v1_start_txt if (v1_start_txt or "").strip() else v1_created_txt),
        "date_updated": _epoch_ms_to_iso(v1_end_txt if (v1_end_txt or "").strip() else v1_mod_txt),
        "plate_format": f"{n_rows}x{n_cols} ({n_rows * n_cols}-well)",
        "n_rows": n_rows,
        "n_cols": n_cols,
        "software": f"{manifest.get('Implementation-Title', '').strip()} {manifest.get('Implementation-Version', '').strip()}".strip() or None,
        "lid_temp_c": None,
        "sample_volume": None,
        "passive_reference": passive_ref,
        "active_dyes": active_dyes,
        "instrument_serial": None,
        "firmware": None,
        "total_timepoints": len(reads),
        "reads": reads,
        "warnings": warnings,
    }
    sources = {
        "source_type": "derived:eds_v1_multicomponent_xml",
        "eds_spec_version": "file:apldbio/sds/Manifest.mf#Specification-Version",
        "experiment_id": "file:apldbio/sds/experiment.xml#Name",
        "run_id": "file:apldbio/sds/experiment.xml#RunState",
        "experimenter_id": "file:apldbio/sds/experiment.xml#Operator",
        "instrument": "file:apldbio/sds/experiment.xml#InstrumentTypeId",
        "date_made": (
            "file:apldbio/sds/experiment.xml#RunStartTime"
            if (v1_start_txt or "").strip()
            else ("file:apldbio/sds/experiment.xml#CreatedTime" if (v1_created_txt or "").strip() else "not_recorded")
        ),
        "date_updated": (
            "file:apldbio/sds/experiment.xml#RunEndTime"
            if (v1_end_txt or "").strip()
            else ("file:apldbio/sds/experiment.xml#ModifiedTime" if (v1_mod_txt or "").strip() else "not_recorded")
        ),
        "plate_format": "derived:Rows*Columns",
        "software": "file:apldbio/sds/Manifest.mf#Implementation-Title+Implementation-Version",
        "lid_temp_c": "not_recorded",
        "sample_volume": "not_recorded",
        "passive_reference": "file:apldbio/sds/plate_setup.xml#PassiveReferenceDye",
        "instrument_serial": "not_recorded",
        "firmware": "not_recorded",
        "total_timepoints": "derived:apldbio/sds/multicomponentdata.xml#ChannelData",
        "reads_stage_type": "not_recorded",
    }
    meta["_sources"] = _finalize_sources(meta, sources)
    return meta, records


def parse_oligo_fluor_eds(eds_path: Path) -> Tuple[Dict[str, Any], List[Dict[str, Any]]]:
    """Parse non-qPCR oligo fluorescence acquisition from QuantStudio v2 or v1 .eds."""
    if not eds_path.exists():
        raise InputError(f"Input .eds file not found: {eds_path}")
    try:
        with zipfile.ZipFile(eds_path, "r") as zf:
            names = set(zf.namelist())
            if "summary.json" in names:
                return _parse_v2_oligo_fluor(zf, names, eds_path)
            if "apldbio/sds/multicomponentdata.xml" in names:
                return _parse_v1_oligo_fluor(zf, names, eds_path)
    except (zipfile.BadZipFile, UnicodeDecodeError, ET.ParseError, json.JSONDecodeError, KeyError, ValueError) as exc:
        raise InputError(f"Malformed or unreadable .eds archive '{eds_path.name}': {exc}") from exc
    raise InputError(f"Unsupported .eds archive for oligo fluorescence extraction: {eds_path.name}")
