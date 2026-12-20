"""Parse Bio-Rad CFX384 / standard RDML archives (.rdml)."""

import logging
from pathlib import Path
from typing import Any, Dict, List, Optional, Set, Tuple
import xml.etree.ElementTree as ET
import zipfile

import numpy as np

from qpcr_pipeline.control_roles import deprecated_vendor_task, log_role_diagnostics, map_control_role
from qpcr_pipeline.eds_v1_vendor import _finalize_sources
from qpcr_pipeline.errors import InputError
from qpcr_pipeline.thresholds import DEFAULT_THRESHOLDS, QCThresholds

logger = logging.getLogger("qpcr_pipeline")


def _parse_rdml_cyc(raw: str) -> int:
    s = (raw or "").strip()
    try:
        val = float(s)
    except ValueError as exc:
        raise InputError(f"Invalid RDML cycle value {raw!r}: expected an integer-valued number.") from exc
    if not np.isfinite(val) or not val.is_integer():
        raise InputError(f"Invalid non-integer RDML cycle value {raw!r}.")
    return int(val)


def map_rows_to_temps(
    populated_rows: List[str],
    md_temps: List[int],
    grad_high: Optional[float] = None,
    grad_low: Optional[float] = None,
    n_rows: Optional[int] = None,
    warnings_out: Optional[List[str]] = None,
) -> Dict[str, float]:
    """Dynamically map populated plate rows (e.g. D..H) to annealing temperatures."""
    row_sorted = sorted(populated_rows)
    if md_temps and len(md_temps) == len(row_sorted):
        # Row A (index 0) = highest temp; bottom row = lowest temp
        temps_desc = sorted(md_temps, reverse=True)
        return {r: float(t) for r, t in zip(row_sorted, temps_desc)}

    if md_temps:
        reason = f".md temperatures {md_temps} (count={len(md_temps)}) do not match populated rows {row_sorted} (count={len(row_sorted)})"
    else:
        reason = f"no temperatures found in .md for populated rows {row_sorted}"

    if grad_high is not None and grad_low is not None and n_rows is not None and n_rows > 0:
        msg = (
            f"Row-to-temperature mapping fell back to RDML gradient interpolation "
            f"({grad_low:g}–{grad_high:g} °C, linear across {n_rows} rows, orientation unverified): {reason}."
        )
        logger.warning(msg)
        if warnings_out is not None:
            warnings_out.append(msg)
        if n_rows == 1:
            return {r: round(float(grad_high), 1) for r in row_sorted}
        return {
            r: round(grad_high - (ord(r) - 65) * (grad_high - grad_low) / float(n_rows - 1), 1)
            for r in row_sorted
        }

    msg = f"Row-to-temperature mapping unavailable ({reason}); Annealing_Temp_C set to NaN."
    logger.warning(msg)
    if warnings_out is not None:
        warnings_out.append(msg)
    return {r: np.nan for r in row_sorted}


def parse_rdml(
    rdml_path: Path,
    md_temps: List[int] = None,
    thresholds: QCThresholds = DEFAULT_THRESHOLDS,
) -> Tuple[Dict, List[Dict]]:
    """Extract metadata, thermal cycling protocol, and per-well curves from .rdml."""
    with zipfile.ZipFile(rdml_path, "r") as zf:
        xml_name = [n for n in zf.namelist() if n.endswith(".xml")][0]
        root = ET.fromstring(zf.read(xml_name))

    ns = "{http://www.rdml.org}"

    def txt(el, tag, default="") -> str:
        if el is None:
            return default
        c = el.find(f"{ns}{tag}")
        return (c.text or "").strip() if c is not None else default

    exp_el = root.find(f"{ns}experimenter")
    tcc_el = root.find(f"{ns}thermalCyclingConditions")
    rdml_warnings: List[str] = []

    has_gradient = False
    grad_high: Optional[float] = None
    grad_low: Optional[float] = None
    real_time_temps: Set[float] = set()
    if tcc_el is not None:
        for st in tcc_el.findall(f"{ns}step"):
            g = st.find(f"{ns}gradient")
            if g is not None:
                has_gradient = True
                raw_high = txt(g, "highTemperature")
                raw_low = txt(g, "lowTemperature")
                if raw_high and raw_low:
                    grad_high = float(raw_high)
                    grad_low = float(raw_low)
                else:
                    msg = f"RDML gradient bounds incomplete (high={raw_high!r}, low={raw_low!r}); cannot interpolate."
                    logger.warning(msg)
                    rdml_warnings.append(msg)
            t_el = st.find(f"{ns}temperature")
            if t_el is not None and txt(t_el, "measure").lower() == "real time":
                t_raw = txt(t_el, "temperature")
                if t_raw:
                    try:
                        t_val = float(t_raw)
                        if np.isfinite(t_val):
                            real_time_temps.add(t_val)
                    except ValueError:
                        pass

    read_step_temp_c: Optional[float] = next(iter(real_time_temps)) if len(real_time_temps) == 1 else None

    experiment_root = root.find(f"{ns}experiment")
    runs = experiment_root.findall(f"{ns}run")
    data_runs = [
        r for r in runs
        if any(
            (d.findall(f"{ns}adp") or d.findall(f"{ns}mdp"))
            for react in r.findall(f"{ns}react")
            for d in react.findall(f"{ns}data")
        )
    ]
    if not data_runs:
        data_runs = [runs[0]]
    run_el = data_runs[0]

    fmt_el = run_el.find(f"{ns}pcrFormat")
    raw_rows = txt(fmt_el, "rows")
    raw_cols = txt(fmt_el, "columns")
    if not (raw_rows.isdigit() and raw_cols.isdigit() and int(raw_rows) > 0 and int(raw_cols) > 0):
        raise InputError(f"Missing or invalid RDML pcrFormat (rows={raw_rows!r}, columns={raw_cols!r}) in {rdml_path.name}")
    n_rows = int(raw_rows)
    n_cols = int(raw_cols)

    run_ids = [(r.attrib.get("id") or "").strip() for r in data_runs if (r.attrib.get("id") or "").strip()]
    sw_el = run_el.find(f"{ns}dataCollectionSoftware")
    sw_str = f"{txt(sw_el, 'name')} {txt(sw_el, 'version')}".strip() or None
    meta: Dict[str, Any] = {
        "source_type": "rdml",
        "rdml_version": (root.attrib.get("version") or "").strip() or None,
        "date_made": txt(root, "dateMade") or None,
        "date_updated": txt(root, "dateUpdated") or None,
        "experimenter_id": ((exp_el.attrib.get("id") or "").strip() or None) if exp_el is not None else None,
        "lab_name": txt(exp_el, "labName") or None,
        "thermal_protocol": ((tcc_el.attrib.get("id") or "").strip() or None) if tcc_el is not None else None,
        "lid_temp_c": txt(tcc_el, "lidTemperature") or None,
        "gradient_range": f"{grad_low:g}–{grad_high:g} °C" if (grad_high is not None and grad_low is not None) else None,
        "read_step_temp_c": read_step_temp_c,
        "experiment_id": (experiment_root.attrib.get("id") or "").strip() or None,
        "run_id": ", ".join(run_ids) if run_ids else None,
        "instrument": txt(run_el, "instrument") or None,
        "software": sw_str,
        "bg_method": txt(run_el, "backgroundDeterminationMethod") or None,
        "cq_method": txt(run_el, "cqDetectionMethod") or None,
        "plate_format": f"{n_rows}x{n_cols} ({n_rows * n_cols}-well)",
    }

    run_reacts: List[Tuple[ET.Element, ET.Element]] = []
    pop_rows_set: Set[str] = set()
    for r_el in data_runs:
        for react in r_el.findall(f"{ns}react"):
            valid_data = [
                d for d in react.findall(f"{ns}data")
                if d.find(f"{ns}tar") is not None
                and (d.find(f"{ns}tar").attrib.get("id") or "").strip()
                and (d.findall(f"{ns}adp") or d.findall(f"{ns}mdp"))
            ]
            if valid_data:
                pop_rows_set.add(chr(65 + (int(react.attrib["id"]) - 1) // n_cols))
                run_reacts.append((r_el, react))
    pop_rows = sorted(pop_rows_set)

    if has_gradient:
        row_temp_map = map_rows_to_temps(
            pop_rows, md_temps or [], grad_high, grad_low, n_rows=n_rows, warnings_out=rdml_warnings,
        )
        if md_temps and len(md_temps) == len(pop_rows):
            anneal_src = "design_doc"
        elif grad_high is not None and grad_low is not None:
            anneal_src = "assumed"
        else:
            anneal_src = "not_recorded"
    else:
        row_temp_map = {}
        if read_step_temp_c is not None:
            non_grad_temp = float(read_step_temp_c)
            anneal_src = "derived:thermalCyclingConditions"
        elif md_temps and len({float(t) for t in md_temps}) == 1:
            non_grad_temp = float(md_temps[0])
            anneal_src = "design_doc"
        else:
            non_grad_temp = np.nan
            anneal_src = "not_recorded"
            if len(real_time_temps) > 1:
                msg = f"Multiple real-time measurement temperatures {sorted(real_time_temps)} in thermalCyclingConditions; Annealing_Temp_C set to NaN."
            else:
                msg = "No gradient or unique real-time measurement temperature in thermalCyclingConditions; Annealing_Temp_C set to NaN."
            logger.warning(msg)
            rdml_warnings.append(msg)

    meta["row_temp_map"] = row_temp_map
    meta["warnings"] = rdml_warnings

    top_dyes = [d.attrib.get("id", "").strip() for d in root.findall(f"{ns}dye") if d.attrib.get("id", "").strip()]
    target_dyes = {
        t.attrib.get("id", "").strip(): txt(t, "dyeId")
        for t in root.findall(f"{ns}target")
        if t.attrib.get("id", "").strip()
    }
    sample_types = {
        s.attrib.get("id", "").strip(): txt(s, "type")
        for s in root.findall(f"{ns}sample")
        if s.attrib.get("id", "").strip()
    }
    sample_quantities: Dict[Tuple[str, Optional[str]], Tuple[float, Optional[str]]] = {}
    for s in root.findall(f"{ns}sample"):
        sid = s.attrib.get("id", "").strip()
        if not sid:
            continue
        for q_el in s.findall(f"{ns}quantity"):
            q_val_str = txt(q_el, "value")
            if not q_val_str:
                continue
            tid_el = q_el.find(f"{ns}targetId")
            if tid_el is not None:
                q_tid = (tid_el.attrib.get("id") or tid_el.text or "").strip() or None
            else:
                q_tid = (q_el.attrib.get("targetId") or "").strip() or None
            t_lbl = f"target '{q_tid}'" if q_tid else "all targets"
            try:
                q_val = float(q_val_str)
            except ValueError:
                msg = f"Invalid RDML quantity {q_val_str!r} for sample '{sid}' ({t_lbl}); treating as missing."
                logger.warning(msg)
                rdml_warnings.append(msg)
                continue
            if not (np.isfinite(q_val) and q_val > 0):
                msg = f"Non-finite or non-positive RDML quantity {q_val_str!r} for sample '{sid}' ({t_lbl}); treating as missing."
                logger.warning(msg)
                rdml_warnings.append(msg)
                continue
            sample_quantities[(sid, q_tid)] = (q_val, txt(q_el, "unit") or None)
    unmapped_sample_types: Set[str] = set()

    wells: List[Dict] = []
    melt_fallback_wells: List[str] = []
    max_cyc = 0
    for r_el, react in run_reacts:
        rid = int(react.attrib["id"])
        row_idx = (rid - 1) // n_cols
        col_idx = (rid - 1) % n_cols + 1
        row_ch = chr(65 + row_idx)
        well = f"{row_ch}{col_idx}"
        temp_c = row_temp_map[row_ch] if has_gradient else non_grad_temp
        sample = react.find(f"{ns}sample").attrib["id"]
        raw_sample_type = str(sample_types.get(sample.strip()) or "").strip() or None
        ctrl_role, ctrl_src, ctrl_basis = map_control_role(
            None, raw_sample_type, is_rdml=True, unmapped_sample_type_out=unmapped_sample_types, well_id=well,
        )
        r_id_str = (r_el.attrib.get("id") or "").strip()
        run_dye: Optional[str] = None
        if "_" in r_id_str:
            cand_dye = r_id_str.rsplit("_", 1)[-1].strip()
            if cand_dye and (cand_dye in top_dyes or cand_dye.isalpha()):
                run_dye = cand_dye

        for data_el in react.findall(f"{ns}data"):
            tar_el = data_el.find(f"{ns}tar")
            if tar_el is None:
                continue
            target = (tar_el.attrib.get("id") or "").strip()
            if not target:
                continue
            adp_els = data_el.findall(f"{ns}adp")
            mdp_els = data_el.findall(f"{ns}mdp")
            if not adp_els and not mdp_els:
                continue
            t_dye = target_dyes.get(target, "")
            if t_dye:
                fluor = t_dye
            elif run_dye and (run_dye in top_dyes or not top_dyes):
                fluor = run_dye
            elif len(top_dyes) == 1:
                fluor = top_dyes[0]
            else:
                fluor = None
            cq_text = txt(data_el, "cq", "NA")
            cq = float(cq_text) if cq_text not in ("", "NA", "NaN") else np.nan

            adps = sorted([(_parse_rdml_cyc(txt(a, "cyc")), float(txt(a, "fluor"))) for a in adp_els])
            cycs = np.array([x[0] for x in adps], dtype=float)
            fls = np.array([x[1] for x in adps], dtype=float)
            if len(cycs):
                max_cyc = max(max_cyc, int(np.max(cycs)))

            mdps = sorted([(float(txt(m, "tmp")), float(txt(m, "fluor"))) for m in mdp_els])
            tmps = np.array([x[0] for x in mdps], dtype=float)
            mfls = np.array([x[1] for x in mdps], dtype=float)
            dflt = -np.gradient(mfls, tmps) if len(tmps) > 1 else np.zeros_like(tmps)

            t_lo, t_hi = thresholds.melt_window_c
            mask_melt = (tmps >= t_lo) & (tmps <= t_hi)
            if np.any(mask_melt):
                sub_tmps, sub_dflt = tmps[mask_melt], dflt[mask_melt]
                p_idx = int(np.argmax(sub_dflt))
                tm_peak = float(sub_tmps[p_idx])
                melt_peak_h = float(sub_dflt[p_idx])
            elif len(dflt) > 0:
                melt_fallback_wells.append(well)
                p_idx = int(np.argmax(dflt))
                tm_peak = float(tmps[p_idx])
                melt_peak_h = float(dflt[p_idx])
            else:
                tm_peak, melt_peak_h = np.nan, np.nan

            s_key = sample.strip()
            q_pair = sample_quantities.get((s_key, target)) or sample_quantities.get((s_key, None))
            if q_pair is not None:
                raw_q, conc_unit = q_pair
                if conc_unit is not None and conc_unit.strip().lower() == "dil":
                    conc = 1.0 / raw_q
                    conc_src = "derived:rdml_dil_reciprocal"
                else:
                    conc = raw_q
                    conc_src = "file:rdml_sample_quantity"
            else:
                raw_q, conc, conc_unit, conc_src = np.nan, np.nan, None, "not_recorded"
            wells.append({
                "Reaction_ID": rid,
                "Well": well,
                "Row": row_ch,
                "Column": col_idx,
                "Fluor": fluor,
                "Oligo_Combination": target,
                "Annealing_Temp_C": temp_c,
                "Template": sample,
                "Task": None,
                "Sample_Type": raw_sample_type,
                "Control_Role": ctrl_role,
                "Control_Role_Source": ctrl_src,
                "Control_Role_Basis": ctrl_basis,
                "Concentration": conc,
                "Raw_Quantity": raw_q,
                "Conc_Unit": conc_unit,
                "Conc_Source": conc_src,
                "Curve_ID": None,
                "Vendor_Task": deprecated_vendor_task(None, raw_sample_type),
                "Cq": cq,
                "Cq_Adj": thresholds.undetermined_cq if np.isnan(cq) else cq,
                "Amplified": not np.isnan(cq),
                "Max_RFU": float(np.max(fls)) if len(fls) else np.nan,
                "End_RFU": float(fls[-1]) if len(fls) else np.nan,
                "Min_RFU": float(np.min(fls)) if len(fls) else np.nan,
                "Tm_C": tm_peak,
                "Melt_Peak_dFdT": melt_peak_h,
                "cycs": cycs,
                "fls": fls,
                "tmps": tmps,
                "dflt": dflt,
            })

    log_role_diagnostics(set(), unmapped_sample_types, [])

    if melt_fallback_wells:
        t_lo, t_hi = thresholds.melt_window_c
        shown = ", ".join(melt_fallback_wells[:10])
        extra = f", +{len(melt_fallback_wells) - 10} more" if len(melt_fallback_wells) > 10 else ""
        msg = (
            f"{len(melt_fallback_wells)} well(s) had no melt points in {t_lo:g}–{t_hi:g} °C; "
            f"used the global melt peak: {shown}{extra}."
        )
        logger.warning(msg)
        rdml_warnings.append(msg)

    meta["n_cycles"] = max_cyc if max_cyc > 0 else None
    sources = {
        "source_type": "derived:rdml_xml",
        "rdml_version": "file:rdml/@version",
        "date_made": "file:rdml/dateMade",
        "date_updated": "file:rdml/dateUpdated",
        "experimenter_id": "file:rdml/experimenter/@id",
        "lab_name": "file:rdml/experimenter/labName",
        "thermal_protocol": "file:rdml/thermalCyclingConditions/@id",
        "lid_temp_c": "file:rdml/thermalCyclingConditions/lidTemperature",
        "gradient_range": "file:rdml/thermalCyclingConditions/step/gradient",
        "read_step_temp_c": "derived:thermalCyclingConditions",
        "experiment_id": "file:rdml/experiment/@id",
        "run_id": "file:rdml/experiment/run/@id",
        "instrument": "file:rdml/experiment/run/instrument",
        "software": "file:rdml/experiment/run/dataCollectionSoftware",
        "bg_method": "file:rdml/experiment/run/backgroundDeterminationMethod",
        "cq_method": "file:rdml/experiment/run/cqDetectionMethod",
        "plate_format": "derived:pcrFormat/rows*columns",
        "n_cycles": "derived:max(adp/cyc)",
        "annealing_temp_c": anneal_src,
        "task": "not_recorded",
        "sample_type": "file:rdml/sample/type" if any(w.get("Sample_Type") is not None for w in wells) else "not_recorded",
    }
    meta["_sources"] = _finalize_sources(meta, sources)
    return meta, wells
