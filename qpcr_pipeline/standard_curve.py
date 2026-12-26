"""Standard-curve concentration merging, Curve_ID resolution, OLS fitting, and back-calculation."""

import logging
import math
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
import pandas as pd

from qpcr_pipeline.control_roles import ROLE_NTC, ROLE_STANDARD
from qpcr_pipeline.errors import InputError
from qpcr_pipeline.io_utils import unique_temps_sorted
from qpcr_pipeline.thresholds import DEFAULT_THRESHOLDS, QCThresholds

logger = logging.getLogger("qpcr_pipeline")

_REL_CONC_TOL = 1e-6


def _canon_unit(unit: Optional[str]) -> Optional[str]:
    if unit is None:
        return None
    s = " ".join(str(unit).strip().split())
    if not s:
        return None
    norm = s.replace("µ", "u").replace("μ", "u").lower()
    if norm == "cop":
        return "copies/ul"
    return norm


def _match_md_entry(
    well: Dict[str, Any],
    entries: List[Dict[str, Any]],
    reserved_raw_targets: Optional[set[str]] = None,
) -> Optional[Dict[str, Any]]:
    sample = str(well.get("Template") or "").strip()
    target = str(well.get("Oligo_Combination") or "").strip()
    raw_target = str(well.get("Raw_Target") or "").strip()
    if target:
        reserved = reserved_raw_targets or set()
        exact_disp = [
            e for e in entries
            if e["sample"] == sample
            and e.get("target") == target
            and (e.get("target") == raw_target or e.get("target") not in reserved)
        ]
        if exact_disp:
            return exact_disp[0]
    if raw_target:
        exact_raw = [e for e in entries if e["sample"] == sample and e.get("target") == raw_target]
        if exact_raw:
            return exact_raw[0]
    broad = [e for e in entries if e["sample"] == sample and not e.get("target")]
    return broad[0] if broad else None


def merge_concentrations(
    wells: List[Dict[str, Any]],
    design_info: Optional[Dict[str, Any]],
    warnings_out: Optional[List[str]] = None,
    *,
    validate_curves: bool = True,
    use_reserved_raw: bool = True,
) -> List[Dict[str, Any]]:
    """Merge .md sample concentrations/Curve_IDs with authoritative run-file quantities."""
    entries = (design_info or {}).get("sample_concentrations") or []
    reserved_by_sample: Dict[str, set[str]] = {}
    if use_reserved_raw:
        for w in wells:
            rt = str(w.get("Raw_Target") or "").strip()
            if rt:
                s_key = str(w.get("Template") or "").strip()
                reserved_by_sample.setdefault(s_key, set()).add(rt)
    for w in wells:
        w.setdefault("Concentration", np.nan)
        w.setdefault("Conc_Unit", None)
        w.setdefault("Conc_Source", "not_recorded")
        w.setdefault("Curve_ID", None)

        s_key = str(w.get("Template") or "").strip()
        entry = (
            _match_md_entry(w, entries, reserved_raw_targets=reserved_by_sample.get(s_key))
            if entries
            else None
        )
        if entry is None:
            continue

        if entry.get("curve_id"):
            w["Curve_ID"] = entry["curve_id"]

        md_conc = entry.get("concentration")
        md_unit = entry.get("unit")
        file_conc = w.get("Concentration")
        has_file = file_conc is not None and not np.isnan(file_conc) and float(file_conc) > 0

        if md_conc is not None:
            if has_file:
                f_val = float(file_conc)
                m_val = float(md_conc)
                f_unit = w.get("Conc_Unit")
                unit_conflict = (
                    f_unit is not None and md_unit is not None
                    and _canon_unit(f_unit) != _canon_unit(md_unit)
                )
                val_conflict = abs(f_val - m_val) > _REL_CONC_TOL * max(abs(f_val), abs(m_val))
                if unit_conflict or val_conflict:
                    raise InputError(
                        f"Concentration conflict for sample '{w.get('Template')}' (well {w.get('Well')}, "
                        f"Oligo_Combination='{w.get('Oligo_Combination')}', Curve_ID='{w.get('Curve_ID') or 'default'}'): "
                        f"run file has {f_val:g} ({f_unit or 'no unit'}) vs companion .md has {m_val:g} ({md_unit or 'no unit'})."
                    )
                if f_unit is None and md_unit is not None:
                    w["Conc_Unit"] = md_unit
                if w.get("Control_Role") not in (ROLE_NTC, "positive"):
                    w["Control_Role"] = ROLE_STANDARD
                    w["Control_Role_Source"] = "design_doc"
                    w["Control_Role_Basis"] = "md_sample_concentrations"
            else:
                w["Concentration"] = float(md_conc)
                w["Conc_Unit"] = md_unit
                w["Conc_Source"] = "md_table"
                if w.get("Control_Role") not in (ROLE_NTC, "positive"):
                    w["Control_Role"] = ROLE_STANDARD
                    w["Control_Role_Source"] = "design_doc"
                    w["Control_Role_Basis"] = "md_sample_concentrations"

    if not validate_curves:
        return wells

    # Resolve Curve_IDs per (Oligo_Combination, Annealing_Temp_C) and enforce unit consistency
    groups: Dict[Tuple[str, Any], List[Dict[str, Any]]] = {}
    for w in wells:
        t_val = w.get("Annealing_Temp_C")
        t_key = None if (t_val is None or (isinstance(t_val, float) and math.isnan(t_val))) else float(t_val)
        groups.setdefault((str(w.get("Oligo_Combination") or ""), t_key), []).append(w)

    for (oligo, _t_key), g_wells in groups.items():
        std_curves = sorted({
            str(w["Curve_ID"])
            for w in g_wells
            if not bool(w.get("Vendor_Omitted"))
            and w.get("Control_Role") == ROLE_STANDARD
            and w.get("Concentration") is not None
            and not np.isnan(w["Concentration"])
            and float(w["Concentration"]) > 0
            and w.get("Curve_ID") is not None
        })
        if len(std_curves) <= 1:
            resolved_default = std_curves[0] if std_curves else "default"
            for w in g_wells:
                if w.get("Curve_ID") is None:
                    w["Curve_ID"] = resolved_default
        else:
            for w in g_wells:
                if w.get("Curve_ID") is None and w.get("Control_Role") not in (ROLE_NTC, "positive"):
                    raise InputError(
                        f"Missing Curve_ID for sample '{w.get('Template')}' (well {w.get('Well')}) in "
                        f"Oligo_Combination='{oligo}'; multiple standard curves exist: {', '.join(std_curves)}."
                    )

        # Unit consistency per (oligo, temp, Curve_ID)
        by_curve: Dict[str, List[Dict[str, Any]]] = {}
        for w in g_wells:
            if w.get("Control_Role") == ROLE_STANDARD and w.get("Concentration") is not None and not np.isnan(w["Concentration"]):
                by_curve.setdefault(str(w.get("Curve_ID") or "default"), []).append(w)
        for cid, c_wells in by_curve.items():
            raw_units = [w.get("Conc_Unit") for w in c_wells if w.get("Conc_Unit") is not None]
            canon_units = {_canon_unit(u) for u in raw_units}
            if len(canon_units) > 1:
                raise InputError(
                    f"Conflicting concentration units in Oligo_Combination='{oligo}', Curve_ID='{cid}': "
                    f"{sorted(set(str(u) for u in raw_units))}."
                )
            if not raw_units and len({float(w["Concentration"]) for w in c_wells}) >= 3:
                msg = f"Concentration unit not recorded for Oligo_Combination='{oligo}', Curve_ID='{cid}'."
                logger.warning(msg)
                if warnings_out is not None:
                    warnings_out.append(msg)
    return wells


def has_standard_curve_groups(wells_df: pd.DataFrame, thresholds: QCThresholds = DEFAULT_THRESHOLDS) -> bool:
    """Return True if at least one (Oligo, Temp, Curve_ID) group has >= min_standard_levels standards."""
    if wells_df.empty or "Control_Role" not in wells_df.columns or "Concentration" not in wells_df.columns:
        return False
    omitted = wells_df["Vendor_Omitted"].fillna(False).astype(bool) if "Vendor_Omitted" in wells_df.columns else pd.Series(False, index=wells_df.index)
    elig = wells_df[
        (~omitted)
        & (wells_df["Control_Role"] == ROLE_STANDARD)
        & wells_df["Concentration"].notna()
        & (wells_df["Concentration"] > 0)
    ]
    if elig.empty:
        return False
    curve_col = elig["Curve_ID"].fillna("default") if "Curve_ID" in elig.columns else pd.Series("default", index=elig.index)
    for (_oligo, _temp, _cid), sub in elig.groupby([elig["Oligo_Combination"], elig["Annealing_Temp_C"], curve_col], dropna=False):
        if sub["Concentration"].nunique() >= thresholds.min_standard_levels:
            return True
    return False


def fit_standard_curves(
    wells_df: pd.DataFrame,
    thresholds: QCThresholds = DEFAULT_THRESHOLDS,
    warnings_out: Optional[List[str]] = None,
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Fit per-curve OLS (Cq ~ log10(Conc)) excluding NaNs and <100%-detected levels, and back-calculate wells."""
    df = wells_df.copy()
    if "Curve_ID" not in df.columns:
        df["Curve_ID"] = "default"
    else:
        df["Curve_ID"] = df["Curve_ID"].fillna("default")
    df["Back_Calc_Conc"] = np.nan
    df["Back_Calc_Unit"] = None
    df["Back_Calc_Curve_ID"] = None

    omitted = df["Vendor_Omitted"].fillna(False).astype(bool) if "Vendor_Omitted" in df.columns else pd.Series(False, index=df.index)
    std_mask = (
        (~omitted)
        & (df["Control_Role"] == ROLE_STANDARD)
        & df["Concentration"].notna()
        & (df["Concentration"] > 0)
    )

    rows: List[Dict[str, Any]] = []
    fit_params: Dict[Tuple[str, Any, str], Tuple[float, float, Optional[str]]] = {}

    oligos = list(dict.fromkeys(df["Oligo_Combination"]))
    for oligo in oligos:
        sub_o = df[df["Oligo_Combination"] == oligo]
        for temp in unique_temps_sorted(sub_o["Annealing_Temp_C"]):
            sub_t = sub_o[sub_o["Annealing_Temp_C"].isna()] if pd.isna(temp) else sub_o[sub_o["Annealing_Temp_C"] == temp]
            for cid in list(dict.fromkeys(sub_t["Curve_ID"])):
                sub_c = sub_t[(sub_t["Curve_ID"] == cid) & std_mask.loc[sub_t.index]]
                if sub_c.empty:
                    continue
                units = [u for u in sub_c["Conc_Unit"].dropna().tolist() if str(u).strip()]
                conc_unit = str(units[0]) if units else None
                n_levels = int(sub_c["Concentration"].nunique())
                t_key = None if pd.isna(temp) else float(temp)

                if n_levels < thresholds.min_standard_levels:
                    msg = f"Standard curve ({oligo}, {temp}, {cid}) has {n_levels} concentration level(s) (< {thresholds.min_standard_levels}); skipping OLS."
                    logger.warning(msg)
                    if warnings_out is not None:
                        warnings_out.append(msg)
                    rows.append({
                        "Oligo_Combination": oligo, "Annealing_Temp_C": temp, "Curve_ID": cid, "Conc_Unit": conc_unit,
                        "Slope": np.nan, "Intercept": np.nan, "R_Squared": np.nan, "Efficiency_Pct": np.nan,
                        "Linear_Range_Min": np.nan, "Linear_Range_Max": np.nan,
                        "Partial_Detection_Levels": 0, "N_Levels": n_levels, "N_Wells_Fit": 0, "Status": "INSUFFICIENT_LEVELS",
                    })
                    continue

                full_levels: List[float] = []
                partial_count = 0
                for conc_val, lvl_df in sub_c.groupby("Concentration"):
                    is_det = lvl_df["Amplified"].astype(bool) & lvl_df["Cq"].notna()
                    if bool(is_det.all()):
                        full_levels.append(float(conc_val))
                    else:
                        partial_count += 1

                fit_df = sub_c[sub_c["Concentration"].isin(full_levels) & sub_c["Amplified"].astype(bool) & sub_c["Cq"].notna()]
                if len(full_levels) < 2 or len(fit_df) < 3 or fit_df["Concentration"].nunique() < 2:
                    msg = f"Standard curve ({oligo}, {temp}, {cid}) is degenerate (< 2 100%-amplified levels or < 3 wells)."
                    logger.warning(msg)
                    if warnings_out is not None:
                        warnings_out.append(msg)
                    rows.append({
                        "Oligo_Combination": oligo, "Annealing_Temp_C": temp, "Curve_ID": cid, "Conc_Unit": conc_unit,
                        "Slope": np.nan, "Intercept": np.nan, "R_Squared": np.nan, "Efficiency_Pct": np.nan,
                        "Linear_Range_Min": np.nan, "Linear_Range_Max": np.nan,
                        "Partial_Detection_Levels": partial_count, "N_Levels": n_levels, "N_Wells_Fit": len(fit_df), "Status": "DEGENERATE",
                    })
                    continue

                x = np.log10(fit_df["Concentration"].astype(float).to_numpy())
                y = fit_df["Cq"].astype(float).to_numpy()
                slope, intercept = [float(v) for v in np.polyfit(x, y, 1)]
                y_pred = slope * x + intercept
                ss_res = float(np.sum((y - y_pred) ** 2))
                ss_tot = float(np.sum((y - np.mean(y)) ** 2))
                r2 = 1.0 - (ss_res / ss_tot) if ss_tot > 0 else np.nan
                if slope != 0:
                    try:
                        eff_val = (10.0 ** (-1.0 / slope) - 1.0) * 100.0
                        eff = eff_val if math.isfinite(eff_val) else np.nan
                    except OverflowError:
                        eff = np.nan
                    if np.isnan(eff):
                        msg = f"Efficiency overflow for curve ({oligo}, {temp}, {cid}) with slope={slope:.4g}; recording NaN."
                        logger.warning(msg)
                        if warnings_out is not None:
                            warnings_out.append(msg)
                else:
                    eff = np.nan

                fit_params[(oligo, t_key, cid)] = (slope, intercept, conc_unit)
                rows.append({
                    "Oligo_Combination": oligo, "Annealing_Temp_C": temp, "Curve_ID": cid, "Conc_Unit": conc_unit,
                    "Slope": slope, "Intercept": intercept, "R_Squared": r2, "Efficiency_Pct": eff,
                    "Linear_Range_Min": float(min(full_levels)), "Linear_Range_Max": float(max(full_levels)),
                    "Partial_Detection_Levels": partial_count, "N_Levels": n_levels, "N_Wells_Fit": len(fit_df), "Status": "OK",
                })

    for idx, row in df.iterrows():
        if bool(omitted.loc[idx]):
            continue
        if not bool(row.get("Amplified")) or pd.isna(row.get("Cq")):
            continue
        t_val = row.get("Annealing_Temp_C")
        key = (str(row.get("Oligo_Combination")), None if pd.isna(t_val) else float(t_val), str(row.get("Curve_ID") or "default"))
        if key in fit_params:
            slope, intercept, unit = fit_params[key]
            if slope != 0:
                try:
                    bc_val = float(10.0 ** ((float(row["Cq"]) - intercept) / slope))
                except OverflowError:
                    bc_val = np.nan
                if math.isfinite(bc_val):
                    df.at[idx, "Back_Calc_Conc"] = bc_val
                    df.at[idx, "Back_Calc_Unit"] = unit
                    df.at[idx, "Back_Calc_Curve_ID"] = key[2]
                else:
                    msg = f"Back-calculation overflow for well {row.get('Well')} in curve {key}; recording NaN."
                    logger.warning(msg)
                    if warnings_out is not None:
                        warnings_out.append(msg)

    cols = [
        "Oligo_Combination", "Annealing_Temp_C", "Curve_ID", "Conc_Unit", "Slope", "Intercept",
        "R_Squared", "Efficiency_Pct", "Linear_Range_Min", "Linear_Range_Max",
        "Partial_Detection_Levels", "N_Levels", "N_Wells_Fit", "Status",
    ]
    return pd.DataFrame(rows, columns=cols), df
