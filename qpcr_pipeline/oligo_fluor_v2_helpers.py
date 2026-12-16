"""Validation, classification, and read-stage helpers for oligo fluorescence .eds archives."""

import json
from pathlib import Path
from typing import Any, Dict, List
import xml.etree.ElementTree as ET
import zipfile

import numpy as np

from qpcr_pipeline.errors import InputError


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
    """Validate and return an integer 0-based well index."""
    if isinstance(raw, bool) or not isinstance(raw, int):
        raise InputError(f"Invalid {field} {raw!r} (expected integer) in {eds_name}")
    if not (0 <= raw < total_wells):
        raise InputError(f"Out-of-range {field} {raw} for {total_wells}-well plate in {eds_name}")
    return raw


def _to_opt_float(val: Any, field: str, eds_name: str) -> float:
    """Convert optional numeric JSON element to float (None -> NaN; reject non-numeric/bool)."""
    if val is None:
        return np.nan
    if isinstance(val, bool) or not isinstance(val, (int, float)):
        raise InputError(f"Malformed {field} value {val!r} in {eds_name}: expected number or null")
    return float(val)
