"""EDS v1 XML parser for non-qPCR oligo fluorescence acquisitions."""

import json
import logging
from pathlib import Path
from typing import Any, Dict, List, Optional, Set, Tuple
import xml.etree.ElementTree as ET
import zipfile

import numpy as np

from qpcr_pipeline.eds_v1_parser import _epoch_ms_to_iso, _finalize_sources, _parse_manifest, _parse_v1_plate_geometry
from qpcr_pipeline.errors import InputError

logger = logging.getLogger("qpcr_pipeline")


def _parse_v1_oligo_fluor(zf: zipfile.ZipFile, names: Set[str], eds_path: Path) -> Tuple[Dict[str, Any], List[Dict[str, Any]]]:
    """Parse EDS v1 XML multicomponent fluorescence data into metadata and well-read records."""
    for req in ("apldbio/sds/experiment.xml", "apldbio/sds/plate_setup.xml", "apldbio/sds/multicomponentdata.xml"):
        if req not in names:
            raise InputError(f"Missing required EDS v1 member '{req}' in {eds_path.name}")
    exp_xml = ET.fromstring(zf.read("apldbio/sds/experiment.xml"))
    ps_xml, n_rows, n_cols = _parse_v1_plate_geometry(zf, names, eds_path)
    mc_xml = ET.fromstring(zf.read("apldbio/sds/multicomponentdata.xml"))
    flags_raw = json.loads(mc_xml.findtext("TCStageFlags") or "[]")
    if isinstance(flags_raw, list) and any(f == 4 for f in flags_raw):
        raise InputError(f"Archive '{eds_path.name}' contains melt stage flags and cannot be parsed as oligo fluorescence.")
    if "apldbio/sds/tcprotocol.xml" in names:
        tc_xml = ET.fromstring(zf.read("apldbio/sds/tcprotocol.xml"))
        for st in tc_xml.findall(".//TCStage"):
            stage_flag = (st.findtext("StageFlag") or "").strip().upper()
            reps_txt = (st.findtext("NumOfRepetitions") or "").strip()
            if "MELT" in stage_flag or "CYCLING" in stage_flag or (reps_txt.isdigit() and int(reps_txt) > 1):
                raise InputError(f"Archive '{eds_path.name}' contains cycling or melt stages and cannot be parsed as oligo fluorescence.")
    manifest = _parse_manifest(zf.read("apldbio/sds/Manifest.mf").decode("utf-8", errors="replace")) if "apldbio/sds/Manifest.mf" in names else {}
    warnings: List[str] = []

    samples: Dict[int, str] = {}
    well_detectors: Dict[int, List[Tuple[str, str]]] = {}
    for fm in ps_xml.findall("FeatureMap"):
        fid = fm.findtext("Feature/Id")
        for fv in fm.findall("FeatureValue"):
            idx = int(fv.findtext("Index"))
            if not (0 <= idx < n_rows * n_cols):
                raise InputError(f"Out-of-range v1 well index {idx} for {n_rows}x{n_cols} plate in {eds_path.name}")
            if fid == "sample":
                s_name = (fv.findtext("FeatureItem/Sample/Name") or "").strip()
                if s_name:
                    samples[idx] = s_name
            elif fid == "detector-task":
                for dt in fv.findall("FeatureItem/DetectorTaskList/DetectorTask"):
                    t_name = (dt.findtext("Detector/Name") or "").strip()
                    rep_name = (dt.findtext("Detector/Reporter") or "").strip()
                    if t_name or rep_name:
                        well_detectors.setdefault(idx, []).append((t_name, rep_name))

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
            if not isinstance(vals, list):
                raise InputError(
                    f"Malformed v1 ChannelData in well {w_idx} of {eds_path.name}: expected array, got {type(vals).__name__}"
                )
            if vals and isinstance(vals[0], list):
                if not all(isinstance(row, list) for row in vals):
                    raise InputError(
                        f"Malformed nested v1 ChannelData in well {w_idx} of {eds_path.name}: expected list of arrays"
                    )
                rows_to_add = vals
            else:
                rows_to_add = [vals]
            for row in rows_to_add:
                for val in row:
                    if not isinstance(val, (int, float)) or isinstance(val, bool):
                        raise InputError(
                            f"Malformed v1 ChannelData value in well {w_idx} of {eds_path.name}: expected number, got {type(val).__name__}"
                        )
            ch_arrays.extend(rows_to_add)
        sig_data[w_idx] = ch_arrays

    n_flags = len(flags_raw) if isinstance(flags_raw, list) else 0
    max_chan_pts = max((len(ch) for arr in sig_data.values() for ch in arr if len(ch) > 0), default=0)
    n_pts = max(max_chan_pts, n_flags, 1)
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

    active_dyes_set = {
        rep_name
        for dets in well_detectors.values()
        for _t_name, rep_name in dets
        if rep_name and rep_name != passive_ref
    }
    unresolved_wells: List[str] = []
    inferred_wells: List[str] = []
    records: List[Dict[str, Any]] = []
    for idx in sorted(set(samples.keys()) | set(sig_data.keys())):
        row_ch, col_idx = chr(65 + idx // n_cols), (idx % n_cols) + 1
        well = f"{row_ch}{col_idx}"
        assigned = bool(samples.get(idx) or well_detectors.get(idx))
        dyes = dye_lists.get(idx, [])
        arrays = sig_data.get(idx, [])
        non_pass = [d for d in dyes if d != passive_ref]
        raw_dets = list(dict.fromkeys(well_detectors.get(idx) or []))
        if raw_dets:
            det_pairs = raw_dets
        elif not assigned and non_pass:
            det_pairs = [("", dn) for dn in non_pass]
        else:
            det_pairs = [("", "")]

        if len(temps_list) >= (idx + 1) * n_pts:
            w_temps = temps_list[idx * n_pts:(idx + 1) * n_pts]
        elif len(temps_list) == n_pts:
            w_temps = temps_list
        else:
            w_temps = []

        assigned_dyes = {rep_raw for _tn, rep_raw in det_pairs if rep_raw}
        remaining_non_pass = [dn for dn in non_pass if dn not in assigned_dyes]
        unresolved_det_count = sum(1 for _tn, rep_raw in det_pairs if not rep_raw)
        for t_name, rep_raw in det_pairs:
            rep: Optional[str] = rep_raw or None
            if not rep and unresolved_det_count == 1 and len(remaining_non_pass) == 1:
                rep = remaining_non_pass[0]
                if (assigned or arrays) and well not in inferred_wells:
                    inferred_wells.append(well)
            if not rep and not assigned and not arrays:
                continue
            if rep and rep != passive_ref:
                active_dyes_set.add(rep)
            if not rep and (assigned or arrays) and well not in unresolved_wells:
                unresolved_wells.append(well)

            sig_arr = arrays[dyes.index(rep)] if (rep and rep in dyes and dyes.index(rep) < len(arrays)) else []
            rox_arr = arrays[dyes.index(passive_ref)] if (passive_ref and passive_ref in dyes and dyes.index(passive_ref) < len(arrays)) else []

            for r_info in reads:
                ri = r_info["read_index"]
                records.append({
                    "Well_Index": idx,
                    "Well": well,
                    "Row": row_ch,
                    "Column": col_idx,
                    "Assigned": assigned,
                    "Target": t_name or "Unassigned",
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
    if inferred_wells:
        msg = f"Inferred single non-passive reporter dye for v1 well(s): {', '.join(inferred_wells)}"
        logger.warning(msg)
        warnings.append(msg)

    active_dyes = sorted(active_dyes_set)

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
        "reporter_inference": (
            "assumed:single_non_passive_dye"
            if inferred_wells
            else "file:apldbio/sds/plate_setup.xml#Detector/Reporter"
        ),
    }
    meta["_sources"] = _finalize_sources(meta, sources)
    return meta, records
