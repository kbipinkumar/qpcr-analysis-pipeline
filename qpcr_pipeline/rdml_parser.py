"""Parse Bio-Rad CFX384 / standard RDML archives (.rdml)."""

import logging
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np

from qpcr_pipeline.thresholds import DEFAULT_THRESHOLDS, QCThresholds

logger = logging.getLogger("qpcr_pipeline")


def map_rows_to_temps(
    populated_rows: List[str],
    md_temps: List[int],
    grad_high: float = None,
    grad_low: float = None,
    warnings_out: Optional[List[str]] = None,
) -> Dict[str, float]:
    """Dynamically map populated plate rows (e.g. D..H) to annealing temperatures."""
    row_sorted = sorted(populated_rows)
    if md_temps and len(md_temps) == len(row_sorted):
        # Bio-Rad CFX384: higher row letter (closer to A) = higher temperature
        temps_desc = sorted(md_temps, reverse=True)
        return {r: float(t) for r, t in zip(row_sorted, temps_desc)}

    if md_temps:
        reason = f".md temperatures {md_temps} (count={len(md_temps)}) do not match populated rows {row_sorted} (count={len(row_sorted)})"
    else:
        reason = f"no temperatures found in .md for populated rows {row_sorted}"

    if grad_high is not None and grad_low is not None:
        msg = f"Row-to-temperature mapping fell back to RDML gradient interpolation ({grad_low:g}–{grad_high:g} °C): {reason}."
        logger.warning(msg)
        if warnings_out is not None:
            warnings_out.append(msg)
        # Linear interpolation across 16 rows (A=0 .. P=15)
        return {
            r: round(grad_high - (ord(r) - 65) * (grad_high - grad_low) / 15.0, 1)
            for r in row_sorted
        }

    msg = f"Row-to-temperature mapping fell back to default 60.0 °C: {reason} and no gradient bounds in RDML."
    logger.warning(msg)
    if warnings_out is not None:
        warnings_out.append(msg)
    return {r: 60.0 for r in row_sorted}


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

    def txt(el, tag, default=""):
        if el is None:
            return default
        c = el.find(f"{ns}{tag}")
        return (c.text or "").strip() if c is not None else default

    exp_el = root.find(f"{ns}experimenter")
    tcc_el = root.find(f"{ns}thermalCyclingConditions")
    rdml_warnings: List[str] = []

    grad_high, grad_low = None, None
    steps_summary = []
    if tcc_el is not None:
        for st in tcc_el.findall(f"{ns}step"):
            g = st.find(f"{ns}gradient")
            if g is not None:
                raw_high = txt(g, "highTemperature")
                raw_low = txt(g, "lowTemperature")
                if not raw_high or not raw_low:
                    msg = (
                        f"RDML gradient bounds incomplete (high={raw_high!r}, low={raw_low!r}); "
                        "falling back to defaults 66/55 °C."
                    )
                    logger.warning(msg)
                    rdml_warnings.append(msg)
                grad_high = float(raw_high or "66")
                grad_low = float(raw_low or "55")
                steps_summary.append(f"Gradient {grad_low:g}–{grad_high:g} °C ({txt(g, 'duration')} s)")

    meta = {
        "source_type": "rdml",
        "rdml_version": root.attrib.get("version", ""),
        "date_made": txt(root, "dateMade"),
        "date_updated": txt(root, "dateUpdated"),
        "experimenter_id": exp_el.attrib.get("id", "") if exp_el is not None else "",
        "lab_name": txt(exp_el, "labName"),
        "thermal_protocol": tcc_el.attrib.get("id", "") if tcc_el is not None else "",
        "lid_temp_c": txt(tcc_el, "lidTemperature"),
        "gradient_range": f"{grad_low:g}–{grad_high:g} °C" if grad_high is not None else "",
    }

    runs = root.find(f"{ns}experiment").findall(f"{ns}run")
    run_el = runs[0]
    for r in runs:
        react0 = r.find(f"{ns}react")
        if react0 is not None and react0.find(f"{ns}data").find(f"{ns}adp") is not None:
            run_el = r
            break

    meta["experiment_id"] = root.find(f"{ns}experiment").attrib.get("id", "")
    meta["run_id"] = run_el.attrib.get("id", "")
    meta["instrument"] = txt(run_el, "instrument")
    sw_el = run_el.find(f"{ns}dataCollectionSoftware")
    meta["software"] = f"{txt(sw_el, 'name')} {txt(sw_el, 'version')}".strip()
    meta["bg_method"] = txt(run_el, "backgroundDeterminationMethod")
    meta["cq_method"] = txt(run_el, "cqDetectionMethod")
    fmt_el = run_el.find(f"{ns}pcrFormat")
    raw_rows = txt(fmt_el, "rows")
    raw_cols = txt(fmt_el, "columns")
    if not raw_rows or not raw_cols:
        msg = (
            f"RDML pcrFormat incomplete (rows={raw_rows!r}, columns={raw_cols!r}); "
            "falling back to 16x24 (384-well)."
        )
        logger.warning(msg)
        rdml_warnings.append(msg)
    n_rows = int(raw_rows or "16")
    n_cols = int(raw_cols or "24")
    meta["plate_format"] = f"{n_rows}x{n_cols} ({n_rows * n_cols}-well)"

    reacts = run_el.findall(f"{ns}react")
    pop_rows = sorted({chr(65 + (int(r.attrib["id"]) - 1) // n_cols) for r in reacts})
    row_temp_map = map_rows_to_temps(pop_rows, md_temps or [], grad_high, grad_low, warnings_out=rdml_warnings)
    meta["row_temp_map"] = row_temp_map
    meta["warnings"] = rdml_warnings

    wells: List[Dict] = []
    melt_fallback_wells: List[str] = []
    max_cyc = 0
    for react in reacts:
        rid = int(react.attrib["id"])
        row_idx = (rid - 1) // n_cols
        col_idx = (rid - 1) % n_cols + 1
        row_ch = chr(65 + row_idx)
        well = f"{row_ch}{col_idx}"
        temp_c = row_temp_map[row_ch]
        sample = react.find(f"{ns}sample").attrib["id"]
        data_el = react.find(f"{ns}data")
        target = data_el.find(f"{ns}tar").attrib["id"]
        cq_text = txt(data_el, "cq", "NA")
        cq = float(cq_text) if cq_text not in ("", "NA", "NaN") else np.nan

        adps = sorted([(int(txt(a, "cyc")), float(txt(a, "fluor"))) for a in data_el.findall(f"{ns}adp")])
        cycs = np.array([x[0] for x in adps], dtype=float)
        fls = np.array([x[1] for x in adps], dtype=float)
        if len(cycs):
            max_cyc = max(max_cyc, int(np.max(cycs)))

        mdps = sorted([(float(txt(m, "tmp")), float(txt(m, "fluor"))) for m in data_el.findall(f"{ns}mdp")])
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

        wells.append({
            "Reaction_ID": rid,
            "Well": well,
            "Row": row_ch,
            "Column": col_idx,
            "Oligo_Combination": target,
            "Annealing_Temp_C": temp_c,
            "Template": sample,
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
    return meta, wells
