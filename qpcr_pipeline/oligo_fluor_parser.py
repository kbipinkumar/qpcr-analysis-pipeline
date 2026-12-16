"""Parser for non-qPCR oligo fluorescence .eds archives (QuantStudio v2 JSON & v1 XML)."""

import json
import logging
from pathlib import Path
from typing import Any, Dict, List, Optional, Set, Tuple
import xml.etree.ElementTree as ET
import zipfile

import numpy as np

from qpcr_pipeline.eds_v1_parser import _finalize_sources, _parse_manifest
from qpcr_pipeline.eds_v2_parser import _derive_v2_plate_geometry, _parse_v2_timestamp
from qpcr_pipeline.errors import InputError
from qpcr_pipeline.oligo_fluor_v1_parser import _parse_v1_oligo_fluor

logger = logging.getLogger("qpcr_pipeline")


def _validate_v2_containers(
    summary: Any,
    run_method: Any,
    plate: Any,
    multi: Any,
    eds_name: str,
) -> None:
    """Validate expected dict/list container shapes in v2 .eds JSON members."""
    for name, obj in (
        ("summary.json", summary),
        ("setup/run_method.json", run_method),
        ("setup/plate_setup.json", plate),
        ("primary/multicomponent_data.json", multi),
    ):
        if not isinstance(obj, dict):
            raise InputError(f"Malformed {name} in {eds_name}: expected object, got {type(obj).__name__}")
    stages = run_method.get("stages")
    if stages is not None:
        if not isinstance(stages, list):
            raise InputError(f"Malformed setup/run_method.json#stages in {eds_name}: expected array")
        for st in stages:
            if not isinstance(st, dict):
                raise InputError(f"Malformed stage entry in setup/run_method.json of {eds_name}: expected object")
            steps = st.get("steps")
            if steps is not None and not isinstance(steps, list):
                raise InputError(f"Malformed stage steps in setup/run_method.json of {eds_name}: expected array")
    for field, container, parent_name in (
        ("collectionPoints", multi.get("collectionPoints"), "primary/multicomponent_data.json"),
        ("wellData", multi.get("wellData"), "primary/multicomponent_data.json"),
        ("targets", plate.get("targets"), "setup/plate_setup.json"),
        ("wells", plate.get("wells"), "setup/plate_setup.json"),
    ):
        if container is not None and not isinstance(container, list):
            raise InputError(f"Malformed {parent_name}#{field} in {eds_name}: expected array")
    for mw in multi.get("wellData") or []:
        if not isinstance(mw, dict):
            raise InputError(f"Malformed wellData entry in primary/multicomponent_data.json of {eds_name}: expected object")
        for sub_f in ("dyeData", "temperatures"):
            sub_v = mw.get(sub_f)
            if sub_v is not None and not isinstance(sub_v, list):
                raise InputError(f"Malformed wellData.{sub_f} in primary/multicomponent_data.json of {eds_name}: expected array")
        for dd in mw.get("dyeData") or []:
            if not isinstance(dd, dict):
                raise InputError(f"Malformed dyeData entry in primary/multicomponent_data.json of {eds_name}: expected object")
            fl = dd.get("fluorescences")
            if fl is not None and not isinstance(fl, list):
                raise InputError(f"Malformed dyeData.fluorescences in primary/multicomponent_data.json of {eds_name}: expected array")
    for w in plate.get("wells") or []:
        if not isinstance(w, dict):
            raise InputError(f"Malformed well entry in setup/plate_setup.json of {eds_name}: expected object")
        ta = w.get("targetAssignments")
        if ta is not None and not isinstance(ta, list):
            raise InputError(f"Malformed well.targetAssignments in setup/plate_setup.json of {eds_name}: expected array")


def _has_v2_cycling_or_melt(run_method: Dict[str, Any], multi: Dict[str, Any]) -> bool:
    """Return True if v2 run_method or multicomponent collectionPoints indicate PCR cycling or melt."""
    for st in run_method.get("stages") or []:
        if not isinstance(st, dict):
            continue
        rep = st.get("repeat")
        if isinstance(rep, int) and not isinstance(rep, bool) and rep > 1:
            return True
        for step in st.get("steps") or []:
            if not isinstance(step, dict):
                continue
            items = [step]
            if isinstance(step.get("segments"), list):
                items.extend(seg for seg in step["segments"] if isinstance(seg, dict))
            for item in items:
                for key in ("ramp", "hold"):
                    sub = item.get(key)
                    cp = sub.get("collectionProfile") if isinstance(sub, dict) else None
                    if isinstance(cp, dict) and str(cp.get("collectionMode") or "").strip().upper() == "CONTINUOUS":
                        return True
                cp = item.get("collectionProfile")
                if isinstance(cp, dict) and str(cp.get("collectionMode") or "").strip().upper() == "CONTINUOUS":
                    return True
    for cp in multi.get("collectionPoints") or []:
        if not isinstance(cp, dict):
            continue
        for key in ("cycle", "point"):
            val = cp.get(key)
            if isinstance(val, int) and not isinstance(val, bool) and val > 1:
                return True
    return False


def is_oligo_fluorescence_eds(eds_path: Path) -> bool:
    """Return True if an .eds archive is clearly a non-qPCR oligo fluorescence acquisition."""
    if eds_path.suffix.lower() != ".eds" or not eds_path.is_file():
        return False
    try:
        with zipfile.ZipFile(eds_path, "r") as zf:
            names = set(zf.namelist())
            if "summary.json" in names:
                if "primary/analysis_result.json" in names or "primary/multicomponent_data.json" not in names:
                    return False
                summary = json.loads(zf.read("summary.json").decode("utf-8"))
                run_method = json.loads(zf.read("setup/run_method.json").decode("utf-8")) if "setup/run_method.json" in names else {}
                plate = json.loads(zf.read("setup/plate_setup.json").decode("utf-8")) if "setup/plate_setup.json" in names else {}
                multi = json.loads(zf.read("primary/multicomponent_data.json").decode("utf-8"))
                _validate_v2_containers(summary, run_method, plate, multi, eds_path.name)
                return not _has_v2_cycling_or_melt(run_method, multi)
            if "apldbio/sds/multicomponentdata.xml" in names and "apldbio/sds/analysis_result.txt" not in names:
                mc_xml = ET.fromstring(zf.read("apldbio/sds/multicomponentdata.xml"))
                flags = json.loads(mc_xml.findtext("TCStageFlags") or "[]")
                if not isinstance(flags, list) or not (0 < len(flags) <= 5):
                    return False
                if any(f == 4 for f in flags):
                    return False
                if "apldbio/sds/tcprotocol.xml" in names:
                    tc_xml = ET.fromstring(zf.read("apldbio/sds/tcprotocol.xml"))
                    for st in tc_xml.findall(".//TCStage"):
                        stage_flag = (st.findtext("StageFlag") or "").strip().upper()
                        if "MELT" in stage_flag or "CYCLING" in stage_flag:
                            return False
                        reps_txt = (st.findtext("NumOfRepetitions") or "").strip()
                        if reps_txt.isdigit() and int(reps_txt) > 1:
                            return False
                return True
    except (zipfile.BadZipFile, OSError, UnicodeDecodeError, ET.ParseError, json.JSONDecodeError, InputError):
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
            for step_idx, step in enumerate(st.get("steps") or []):
                if not isinstance(step, dict):
                    continue
                sub_items = [step]
                if isinstance(step.get("segments"), list):
                    sub_items.extend(seg for seg in step["segments"] if isinstance(seg, dict))
                for item in sub_items:
                    hold = item.get("hold") if isinstance(item.get("hold"), dict) else {}
                    ramp = item.get("ramp") if isinstance(item.get("ramp"), dict) else {}
                    h_cp = hold.get("collectionProfile") if isinstance(hold.get("collectionProfile"), dict) else {}
                    i_cp = item.get("collectionProfile") if isinstance(item.get("collectionProfile"), dict) else {}
                    if str(h_cp.get("processing") or i_cp.get("processing") or "").strip().upper() != "QUANT":
                        continue
                    t_val = None
                    for src_obj in (ramp, hold, item):
                        cand = src_obj.get("temperature") if src_obj.get("temperature") is not None else src_obj.get("targetTemperature")
                        if isinstance(cand, (int, float)) and not isinstance(cand, bool):
                            t_val = cand
                            break
                    temp_c = float(t_val) if t_val is not None else None
                    dur = hold.get("duration") if hold.get("duration") is not None else item.get("duration")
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
                        "_stage_step": (st_idx + 1, step_idx + 1),
                    })
    return reads


def _parse_well_index(raw: Any, total_wells: int, field: str, eds_name: str) -> int:
    if isinstance(raw, bool) or not isinstance(raw, int):
        raise InputError(f"Invalid {field} {raw!r} (expected integer) in {eds_name}")
    if not (0 <= raw < total_wells):
        raise InputError(f"Out-of-range {field} {raw} for {total_wells}-well plate in {eds_name}")
    return raw


def _parse_v2_oligo_fluor(zf: zipfile.ZipFile, names: Set[str], eds_path: Path) -> Tuple[Dict[str, Any], List[Dict[str, Any]]]:
    summary = json.loads(zf.read("summary.json").decode("utf-8"))
    manifest = _parse_manifest(zf.read("Manifest.mf").decode("utf-8", errors="replace")) if "Manifest.mf" in names else {}
    run_sum = json.loads(zf.read("run/run_summary.json").decode("utf-8")) if "run/run_summary.json" in names else {}
    run_method = json.loads(zf.read("setup/run_method.json").decode("utf-8")) if "setup/run_method.json" in names else {}
    plate = json.loads(zf.read("setup/plate_setup.json").decode("utf-8")) if "setup/plate_setup.json" in names else {}
    if "primary/multicomponent_data.json" not in names:
        raise InputError(f"Missing required EDS v2 member 'primary/multicomponent_data.json' in {eds_path.name}")
    multi = json.loads(zf.read("primary/multicomponent_data.json").decode("utf-8"))
    if not isinstance(run_sum, dict):
        raise InputError(f"Malformed run/run_summary.json in {eds_path.name}: expected object")
    _validate_v2_containers(summary, run_method, plate, multi, eds_path.name)
    if _has_v2_cycling_or_melt(run_method, multi):
        raise InputError(
            f"Archive '{eds_path.name}' contains cycling or continuous melt stages and cannot be parsed as oligo fluorescence."
        )

    n_rows, n_cols = _derive_v2_plate_geometry(plate, summary, eds_path)
    warnings: List[str] = []
    reads = _extract_v2_read_stages(run_method.get("stages"))
    reads_from_method = bool(reads)
    read_stage_steps = [r.pop("_stage_step") for r in reads]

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
        w_idx_int = _parse_well_index(w_idx, n_rows * n_cols, "wellIndex", eds_path.name)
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
            w_idx_int = _parse_well_index(w["index"], n_rows * n_cols, "setup well index", eds_path.name)
            setup_by_idx[w_idx_int] = w

    cp_idx_by_ss: Dict[Tuple[int, int], int] = {}
    cp_raw = multi.get("collectionPoints")
    read_order_src = "derived:primary/multicomponent_data.json#fluorescences"
    if reads_from_method:
        if cp_raw is not None and cp_raw != []:
            if not isinstance(cp_raw, list) or len(cp_raw) != len(reads):
                raise InputError(
                    f"collectionPoints count ({len(cp_raw) if isinstance(cp_raw, list) else type(cp_raw).__name__}) "
                    f"does not match QUANT read count ({len(reads)}) in {eds_path.name}"
                )
            seen_cp: Dict[Tuple[int, int], int] = {}
            for cp_i, cp in enumerate(cp_raw):
                st_n = cp.get("stage") if isinstance(cp, dict) else None
                sp_n = cp.get("step") if isinstance(cp, dict) else None
                if (
                    isinstance(st_n, bool) or not isinstance(st_n, int)
                    or isinstance(sp_n, bool) or not isinstance(sp_n, int)
                ):
                    raise InputError(f"Malformed collectionPoints[{cp_i}] in {eds_path.name}: expected integer stage and step")
                key = (st_n, sp_n)
                if key in seen_cp:
                    raise InputError(f"Duplicate collectionPoints entry for stage {st_n}, step {sp_n} in {eds_path.name}")
                seen_cp[key] = cp_i
            if set(seen_cp) != set(read_stage_steps):
                raise InputError(
                    f"collectionPoints stage/step identities do not match setup/run_method.json QUANT steps in {eds_path.name}"
                )
            cp_idx_by_ss = seen_cp
            read_order_src = "file:primary/multicomponent_data.json#collectionPoints"
        else:
            msg = "primary/multicomponent_data.json lacks collectionPoints; assuming array order matches setup/run_method.json QUANT steps."
            logger.warning(msg)
            warnings.append(msg)
            read_order_src = "assumed:run_method_quant_array_order"

    active_dyes = sorted(set(target_reporter.values()) | set(all_dyes))
    unresolved_rep_wells: List[str] = []
    inferred_rep_wells: List[str] = []
    records: List[Dict[str, Any]] = []
    for idx in range(n_rows * n_cols):
        row_ch = chr(65 + idx // n_cols)
        col_idx = (idx % n_cols) + 1
        well = f"{row_ch}{col_idx}"
        sw = setup_by_idx.get(idx)
        sample_name = str(sw.get("sampleName") or "").strip() if sw else ""
        ta_list = (sw.get("targetAssignments") or []) if sw else []
        ta_targets = list(dict.fromkeys(
            str(ta.get("targetName") or "").strip()
            for ta in ta_list
            if isinstance(ta, dict) and str(ta.get("targetName") or "").strip()
        ))
        assigned = bool(sample_name or ta_targets)
        mw = mc_by_idx.get(idx, {})
        bubble = bool(mw.get("bubbleFound"))
        temps_arr = mw.get("temperatures") or []
        dye_map = {str(dd.get("dyeName") or "").strip(): (dd.get("fluorescences") or []) for dd in (mw.get("dyeData") or [])}
        rox_arr = dye_map.get(passive_ref or "", [])
        well_non_passive = [dn for dn in dye_map if dn and dn != passive_ref]

        if not assigned and not ta_targets and well_non_passive:
            target_dye_pairs: List[Tuple[str, Optional[str]]] = [("", dn) for dn in well_non_passive]
        else:
            target_dye_pairs = [(t, target_reporter.get(t)) for t in (ta_targets or [""])]

        assigned_dyes = {rd for _tn, rd in target_dye_pairs if rd}
        remaining_non_passive = [dn for dn in well_non_passive if dn not in assigned_dyes]
        unresolved_target_count = sum(1 for _tn, rd in target_dye_pairs if not rd)
        for target_name, rep_dye in target_dye_pairs:
            if not rep_dye and unresolved_target_count == 1 and len(remaining_non_passive) == 1:
                rep_dye = remaining_non_passive[0]
                if well not in inferred_rep_wells:
                    inferred_rep_wells.append(well)
            if not rep_dye:
                if not assigned and not dye_map:
                    continue
                if well not in unresolved_rep_wells:
                    unresolved_rep_wells.append(well)
                sig_arr: List[Any] = []
            else:
                sig_arr = dye_map.get(rep_dye, [])
                if not sig_arr and not assigned:
                    continue

            for r_info in reads:
                ri = r_info["read_index"]
                si = cp_idx_by_ss.get(read_stage_steps[ri], ri) if reads_from_method else ri
                sig_val = float(sig_arr[si]) if si < len(sig_arr) and sig_arr[si] is not None else np.nan
                rox_val = float(rox_arr[si]) if si < len(rox_arr) and rox_arr[si] is not None else np.nan
                t_val = r_info["temp_c"]
                if t_val is None and si < len(temps_arr) and temps_arr[si] is not None:
                    t_val = float(temps_arr[si])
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

    if inferred_rep_wells:
        msg = f"Inferred single non-passive reporter dye for well(s): {', '.join(inferred_rep_wells)}"
        logger.warning(msg)
        warnings.append(msg)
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
        "read_order": read_order_src,
        "reporter_inference": "assumed:single_non_passive_dye" if inferred_rep_wells else "file:setup/plate_setup.json#targets[].reporter",
        "reads_stage_type": "file:setup/run_method.json#stages[].type" if (reads and all(r.get("stage_type") is not None for r in reads)) else "not_recorded",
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
