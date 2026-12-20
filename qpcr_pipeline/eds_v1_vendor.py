"""Vendor table parsing and Cq cross-check summary for QuantStudio / SDS v1.3.x .eds."""

from datetime import datetime, timezone
import logging
from pathlib import Path
from typing import Any, Dict, List, Optional, Set, Tuple
import xml.etree.ElementTree as ET
import zipfile

import numpy as np

from qpcr_pipeline.control_roles import deprecated_vendor_task, log_role_diagnostics, map_control_role
from qpcr_pipeline.eds_params import EdsAnalysisParams
from qpcr_pipeline.errors import InputError
from qpcr_pipeline.thresholds import QCThresholds

logger = logging.getLogger("qpcr_pipeline")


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


def _parse_v1_analysis_txt(text: str, warnings: Optional[List[str]] = None) -> List[Dict]:
    """Parse apldbio/sds/analysis_result.txt into per-well records, locating Ct/Task/Qty by header."""
    records: List[Dict] = []
    cur: Optional[Dict] = None
    ct_col: Optional[int] = None
    task_col: Optional[int] = None
    qty_col: Optional[int] = None
    header_seen = False

    for line in text.splitlines():
        if not line.strip():
            continue
        parts = line.split("\t")
        head = parts[0].strip()
        if not header_seen:
            stripped = [p.strip() for p in parts]
            if "Ct" in stripped or "Qty" in stripped:
                header_seen = True
                ct_col = stripped.index("Ct") if "Ct" in stripped else None
                task_col = stripped.index("Task") if "Task" in stripped else None
                qty_col = stripped.index("Qty") if "Qty" in stripped else None
                if ct_col is None:
                    msg = "Header row with 'Ct' column missing in analysis_result.txt; vendor Cq table unusable."
                    logger.warning(msg)
                    if warnings is not None:
                        warnings.append(msg)
                continue
            if head.isdigit():
                msg = "Header row with 'Ct' column missing in analysis_result.txt; vendor Cq table unusable."
                logger.warning(msg)
                if warnings is not None:
                    warnings.append(msg)
                return []
            continue

        if head.isdigit():
            cq = _parse_float(parts[ct_col] if (ct_col is not None and len(parts) > ct_col) else "")
            if not np.isnan(cq) and cq <= 0:
                cq = np.nan
            raw_qty_str = parts[qty_col].strip() if (qty_col is not None and len(parts) > qty_col) else ""
            qty = _parse_float(raw_qty_str)
            if not np.isnan(qty) and qty <= 0:
                qty = np.nan
            sample_name = (parts[1].strip() if len(parts) > 1 else "") or "Unknown"
            target_name = (parts[2].strip() if len(parts) > 2 else "") or "Target"
            if raw_qty_str and raw_qty_str.lower() not in ("n/a", "na", "-", "undetermined", "none") and np.isnan(qty):
                msg = f"Invalid or non-positive Qty {raw_qty_str!r} in analysis_result.txt for sample '{sample_name}' (target '{target_name}'); treating as missing."
                logger.warning(msg)
                if warnings is not None:
                    warnings.append(msg)
            raw_task = parts[task_col].strip() if (task_col is not None and len(parts) > task_col) else ""
            cur = {
                "well_idx": int(head),
                "sample": sample_name,
                "target": target_name,
                "task": raw_task or None,
                "qty": qty,
                "has_ct": ct_col is not None,
                "cq": cq, "rn": [], "drn": [],
            }
            records.append(cur)
        elif cur is not None and head == "Rn values":
            cur["rn"] = _parse_num_series(parts[1:])
        elif cur is not None and head == "Delta Rn values":
            cur["drn"] = _parse_num_series(parts[1:])

    if not header_seen:
        msg = "Header row with 'Ct' column missing in analysis_result.txt; vendor Cq table unusable."
        logger.warning(msg)
        if warnings is not None:
            warnings.append(msg)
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


def _parse_v1_txt_wells(
    zf: zipfile.ZipFile,
    names: Set[str],
    eds_path: Path,
    n_cols: int,
    anneal_temp: float,
    thresholds: QCThresholds,
    warnings: List[str],
    cq_source: str,
) -> Tuple[List[Dict], int]:
    """Parse v1.3.x wells from analysis_result.txt and optional meltcuve_result.txt."""
    records = _parse_v1_analysis_txt(
        zf.read("apldbio/sds/analysis_result.txt").decode("utf-8", errors="replace"),
        warnings=warnings,
    )
    has_ct_table = any(rec.get("has_ct", True) for rec in records)
    if (not records or not has_ct_table) and cq_source == "vendor":
        raise InputError(f"cq_source='vendor' requested for {eds_path.name} but analysis_result.txt has no usable Ct table")
    melt_map: Dict[Tuple[int, str], Dict] = {}
    if "apldbio/sds/meltcuve_result.txt" in names:
        melt_map = _parse_v1_melt_txt(zf.read("apldbio/sds/meltcuve_result.txt").decode("utf-8", errors="replace"))
    else:
        msg = "meltcuve_result.txt missing from v1.x .eds; melt curve data will be unavailable."
        logger.warning(msg)
        warnings.append(msg)

    wells: List[Dict] = []
    unmapped_task: Set[str] = set()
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
        well = f"{row_ch}{col_idx}"
        raw_task = str(rec.get("task") or "").strip() or None
        raw_sample_type = None
        ctrl_role, ctrl_src, ctrl_basis = map_control_role(
            raw_task, raw_sample_type, unmapped_task_out=unmapped_task, well_id=well,
        )
        raw_qty = rec.get("qty")
        conc = float(raw_qty) if (raw_qty is not None and not np.isnan(raw_qty)) else np.nan
        wells.append({
            "Reaction_ID": idx + 1, "Well": well, "Row": row_ch, "Column": col_idx,
            "Oligo_Combination": rec["target"], "Annealing_Temp_C": anneal_temp, "Template": rec["sample"],
            "Task": raw_task, "Sample_Type": raw_sample_type,
            "Control_Role": ctrl_role, "Control_Role_Source": ctrl_src, "Control_Role_Basis": ctrl_basis,
            "Concentration": conc,
            "Conc_Unit": None,
            "Conc_Source": "file:eds_v1_analysis_txt" if not np.isnan(conc) else "not_recorded",
            "Curve_ID": None,
            "Vendor_Task": deprecated_vendor_task(raw_task, raw_sample_type),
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
    log_role_diagnostics(unmapped_task, set(), [], warnings_out=warnings)
    return wells, max_cyc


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


def _finalize_sources(meta: Dict[str, Any], sources: Dict[str, str]) -> Dict[str, str]:
    """Ensure every metadata key with value None is marked 'not_recorded' unless 'not_parsed'."""
    return {
        k: (v if v == "not_parsed" else ("not_recorded" if (k in meta and meta[k] is None) else v))
        for k, v in sources.items()
    }


def _warn_missing_meta(meta: Dict[str, Any], warnings: List[str]) -> None:
    for key in ("eds_spec_version", "experiment_id", "run_id", "experimenter_id", "instrument", "software", "date_made", "date_updated", "thermal_protocol", "lid_temp_c"):
        if meta.get(key) is None:
            msg = f"Metadata field '{key}' not recorded in .eds archive."
            logger.warning(msg)
            warnings.append(msg)


def _build_v1_meta(
    exp_xml: ET.Element, ps_xml: ET.Element, tc_info: Dict[str, Any], manifest: Dict[str, str],
    n_rows: int, n_cols: int, default_temp: Optional[float], warnings: List[str],
    *, plate_format: str, plate_format_src: str, bg_method: Optional[str], bg_method_src: str,
    cq_method: str, cq_method_src: str, cq_source: str, cq_source_src: str,
    cq_source_requested: str, n_cycles: Optional[int], n_cycles_src: str, source_type_src: str,
) -> Dict[str, Any]:
    sw_str = f"{manifest.get('Implementation-Title', '').strip()} {manifest.get('Implementation-Version', '').strip()}".strip() or None
    exp_op = (exp_xml.findtext("Operator") or "").strip()
    start_raw, end_raw = exp_xml.findtext("RunStartTime"), exp_xml.findtext("RunEndTime")
    meta = {
        "source_type": "eds",
        "eds_spec_version": (manifest.get("Specification-Version") or "").strip() or None,
        "experiment_id": (exp_xml.findtext("Name") or "").strip() or None,
        "run_id": (exp_xml.findtext("RunState") or "").strip() or None,
        "experimenter_id": exp_op or tc_info["operator"],
        "instrument": (exp_xml.findtext("InstrumentTypeId") or "").strip() or None,
        "date_made": _epoch_ms_to_iso(start_raw or exp_xml.findtext("CreatedTime")),
        "date_updated": _epoch_ms_to_iso(end_raw or exp_xml.findtext("ModifiedTime")),
        "plate_format": plate_format,
        "software": sw_str,
        "bg_method": bg_method,
        "cq_method": cq_method,
        "cq_source": cq_source,
        "cq_source_requested": cq_source_requested,
        "thermal_protocol": tc_info["protocol"],
        "lid_temp_c": tc_info["lid_temp_c"],
        "sample_volume": tc_info["sample_volume"],
        "passive_reference": (ps_xml.findtext("PassiveReferenceDye") or "").strip() or None,
        "instrument_serial": None,
        "firmware": None,
        "row_temp_map": {},
        "n_cycles": n_cycles,
        "warnings": warnings,
    }
    sources = {
        "source_type": source_type_src,
        "eds_spec_version": "file:apldbio/sds/Manifest.mf#Specification-Version",
        "experiment_id": "file:apldbio/sds/experiment.xml#Name",
        "run_id": "file:apldbio/sds/experiment.xml#RunState",
        "experimenter_id": "file:apldbio/sds/experiment.xml#Operator" if exp_op else "file:apldbio/sds/tcprotocol.xml#UserName",
        "instrument": "file:apldbio/sds/experiment.xml#InstrumentTypeId",
        "date_made": "file:apldbio/sds/experiment.xml#RunStartTime" if start_raw else "file:apldbio/sds/experiment.xml#CreatedTime",
        "date_updated": "file:apldbio/sds/experiment.xml#RunEndTime" if end_raw else "file:apldbio/sds/experiment.xml#ModifiedTime",
        "plate_format": plate_format_src,
        "software": "file:apldbio/sds/Manifest.mf#Implementation-Title+Implementation-Version",
        "bg_method": bg_method_src,
        "cq_method": cq_method_src,
        "cq_source": cq_source_src,
        "cq_source_requested": "recorded:cli_arg",
        "thermal_protocol": "file:apldbio/sds/tcprotocol.xml#ProtocolName+TCStage",
        "lid_temp_c": "file:apldbio/sds/tcprotocol.xml#CoverTemperature",
        "sample_volume": "file:apldbio/sds/tcprotocol.xml#SampleVolume",
        "passive_reference": "file:apldbio/sds/plate_setup.xml#PassiveReferenceDye",
        "instrument_serial": "not_parsed",
        "firmware": "not_parsed",
        "n_cycles": n_cycles_src,
        "annealing_temp_c": "cli" if default_temp is not None else (
            "file:apldbio/sds/tcprotocol.xml#TCStage[CYCLING]/TCStep[CollectionFlag=1]/Temperature"
            if tc_info["annealing_temp_c"] is not None else "not_recorded"
        ),
        "task": "not_recorded",
        "sample_type": "not_recorded",
    }
    meta["_sources"] = _finalize_sources(meta, sources)
    _warn_missing_meta(meta, warnings)
    return meta
