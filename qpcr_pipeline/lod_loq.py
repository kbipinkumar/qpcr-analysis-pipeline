"""CLSI EP17-A2 LoB/LoD/LoQ and optional Probit LoD calculations."""

import logging
import math
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
from scipy import stats

from qpcr_pipeline.control_roles import ROLE_NTC, ROLE_STANDARD
from qpcr_pipeline.errors import InputError
from qpcr_pipeline.thresholds import DEFAULT_THRESHOLDS, QCThresholds

logger = logging.getLogger("qpcr_pipeline")


def _nonparametric_quantile(values: np.ndarray, p: float) -> float:
    """CLSI EP17-A2 non-parametric order-statistic rank B = N*p + 0.5 with linear interpolation."""
    s = np.sort(values)
    n = len(s)
    if n == 0:
        return np.nan
    if n == 1:
        return float(s[0])
    rank_1based = min(float(n), max(1.0, n * p + 0.5))
    return float(np.interp(rank_1based, np.arange(1, n + 1, dtype=float), s))


def _compute_lob(
    blank_vals: np.ndarray,
    k_amp: int,
    thresholds: QCThresholds,
    group_label: str,
    warnings_out: Optional[List[str]],
) -> float:
    n_b = len(blank_vals)
    if n_b == 0:
        return np.nan
    if k_amp < thresholds.min_amplified_blanks or k_amp < thresholds.min_amplified_blank_frac * n_b:
        if k_amp >= 1:
            if n_b < 20:
                msg = (
                    f"Small blank sample size (N_B={n_b} < 20) with {k_amp} amplified blank(s) "
                    f"in {group_label}; replacing observed blank concentrations with LoB=0.0."
                )
            else:
                msg = (
                    f"Only {k_amp}/{n_b} blank(s) amplified (below threshold) in {group_label}; "
                    f"replacing observed blank concentrations with LoB=0.0."
                )
            logger.warning(msg)
            if warnings_out is not None:
                warnings_out.append(msg)
        return 0.0
    if n_b >= 3 and float(np.ptp(blank_vals)) > 0:
        try:
            _stat, p_val = stats.shapiro(blank_vals)
            if np.isfinite(p_val) and p_val >= 0.05:
                z = float(stats.norm.ppf(1.0 - thresholds.ep17_alpha))
                return float(np.mean(blank_vals) + z * np.std(blank_vals, ddof=1))
        except ValueError:
            pass
    return _nonparametric_quantile(blank_vals, 1.0 - thresholds.ep17_alpha)


def _compute_ep17_lod(
    std_df: pd.DataFrame,
    lob: float,
    thresholds: QCThresholds,
) -> Tuple[float, str, str]:
    total_n = len(std_df)
    flag = "REGULATORY_N" if total_n >= thresholds.ep17_regulatory_min_n else "EXPLORATORY_SMALL_N"
    if std_df.empty:
        return np.nan, "not_reached", flag

    lvl_stats: List[Tuple[float, pd.DataFrame, float]] = []
    for conc_val, ldf in std_df.groupby("Concentration"):
        det_rate = float((ldf["Amplified"].astype(bool) & ldf["Cq"].notna()).mean())
        lvl_stats.append((float(conc_val), ldf, det_rate))
    lvl_stats.sort(key=lambda x: x[0])

    hit95 = [item for item in lvl_stats if item[2] >= 0.95]
    if not hit95:
        return np.nan, "not_reached", flag

    low_conc, low_df, _ = hit95[0]
    if np.isnan(lob):
        return low_conc, "non_parametric", flag

    vals = low_df.loc[low_df["Amplified"].astype(bool) & low_df["Back_Calc_Conc"].notna(), "Back_Calc_Conc"].astype(float).to_numpy()
    if len(vals) >= 3 and len(low_df) == len(vals) and float(np.ptp(vals)) > 0:
        try:
            _stat, p_val = stats.shapiro(vals)
            f = len(vals) - 1
            if np.isfinite(p_val) and p_val >= 0.05 and f > 0 and (4.0 * f) > 1.0:
                c_beta = float(stats.norm.ppf(1.0 - thresholds.ep17_beta)) / (1.0 - 1.0 / (4.0 * f))
                sd_s = float(np.std(vals, ddof=1))
                return float(lob + c_beta * sd_s), "parametric", flag
        except ValueError:
            pass
    return low_conc, "non_parametric", flag


def _compute_probit_lod(
    std_df: pd.DataFrame,
    thresholds: QCThresholds,
    group_label: str,
    warnings_out: Optional[List[str]],
) -> Tuple[float, str]:
    try:
        import statsmodels.api as sm
        from statsmodels.tools.sm_exceptions import PerfectSeparationError
    except ImportError as exc:
        raise InputError("Probit LoD requested (--lod-method probit|both) requires statsmodels; install with: pip install -e \".[probit]\"") from exc

    sub = std_df[std_df["Concentration"].notna() & (std_df["Concentration"] > 0)]
    if sub.empty or sub["Concentration"].nunique() < 3:
        return np.nan, "NOT_CONVERGED"

    x = np.log10(sub["Concentration"].astype(float).to_numpy())
    y = (sub["Amplified"].astype(bool) & sub["Cq"].notna()).astype(float).to_numpy()

    det_x = x[y == 1.0]
    nondet_x = x[y == 0.0]
    if len(det_x) == 0 or len(nondet_x) == 0 or float(np.max(nondet_x)) < float(np.min(det_x)):
        msg = f"Complete separation or single-class data detected for Probit LoD in {group_label}; reporting LoD_Probit=NaN."
        logger.warning(msg)
        if warnings_out is not None:
            warnings_out.append(msg)
        return np.nan, "SEPARATION_DETECTED"

    exog = sm.add_constant(x, has_constant="add")
    try:
        res = sm.Probit(y, exog).fit(disp=False, maxiter=thresholds.probit_maxiter)
    except PerfectSeparationError:
        msg = f"Complete separation detected for Probit LoD in {group_label}; reporting LoD_Probit=NaN."
        logger.warning(msg)
        if warnings_out is not None:
            warnings_out.append(msg)
        return np.nan, "SEPARATION_DETECTED"
    except Exception:
        msg = f"Probit GLM failed to converge in {group_label}; reporting LoD_Probit=NaN."
        logger.warning(msg)
        if warnings_out is not None:
            warnings_out.append(msg)
        return np.nan, "NOT_CONVERGED"

    if not res.mle_retvals.get("converged", True):
        msg = f"Probit GLM did not converge in {group_label}; reporting LoD_Probit=NaN."
        logger.warning(msg)
        if warnings_out is not None:
            warnings_out.append(msg)
        return np.nan, "NOT_CONVERGED"

    b0, b1 = float(res.params[0]), float(res.params[1])
    if not np.isfinite(b1) or b1 <= 0:
        msg = f"Non-positive Probit slope (b1={b1:g}) in {group_label}; reporting LoD_Probit=NaN."
        logger.warning(msg)
        if warnings_out is not None:
            warnings_out.append(msg)
        return np.nan, "NOT_CONVERGED"

    z_p = float(stats.norm.ppf(thresholds.probit_hit_rate))
    return float(10.0 ** ((z_p - b0) / b1)), "OK"


def _compute_loq(std_df: pd.DataFrame, thresholds: QCThresholds) -> float:
    for conc_val, ldf in sorted(std_df.groupby("Concentration"), key=lambda item: float(item[0])):
        nom = float(conc_val)
        if len(ldf) < 2:
            continue
        valid_mask = ldf["Amplified"].astype(bool) & ldf["Cq"].notna() & ldf["Back_Calc_Conc"].notna() & (ldf["Back_Calc_Conc"] > 0)
        if int(valid_mask.sum()) != len(ldf):
            continue
        vals = ldf.loc[valid_mask, "Back_Calc_Conc"].astype(float).to_numpy()
        mean_v = float(np.mean(vals))
        if mean_v <= 0:
            continue
        cv_pct = float(np.std(vals, ddof=1)) / mean_v * 100.0
        log_vals = np.log10(vals)
        te_log10 = abs(float(np.mean(log_vals)) - math.log10(nom)) + 2.0 * float(np.std(log_vals, ddof=1))
        if cv_pct <= thresholds.loq_max_cv_pct and te_log10 <= thresholds.loq_max_te_log10:
            return nom
    return np.nan


def compute_lob_lod_loq(
    wells_df: pd.DataFrame,
    curve_summary_df: pd.DataFrame,
    lod_method: str = "ep17",
    thresholds: QCThresholds = DEFAULT_THRESHOLDS,
    warnings_out: Optional[List[str]] = None,
) -> pd.DataFrame:
    """Compute CLSI EP17-A2 LoB/LoD/LoQ and optional Probit LoD for each valid standard curve."""
    cols = [
        "Oligo_Combination", "Annealing_Temp_C", "Curve_ID", "Conc_Unit",
        "LoB", "Blank_Amp_Count", "Blank_Total_Count",
        "LoD_EP17", "LoD_EP17_Method", "EP17_Sample_Size_Flag",
        "LoD_Probit", "Probit_Status", "LoQ",
    ]
    if curve_summary_df.empty or lod_method == "none":
        return pd.DataFrame(columns=cols)

    omitted = wells_df["Vendor_Omitted"].fillna(False).astype(bool) if "Vendor_Omitted" in wells_df.columns else pd.Series(False, index=wells_df.index)
    active_df = wells_df[~omitted].copy()
    if "Curve_ID" not in active_df.columns:
        active_df["Curve_ID"] = "default"
    else:
        active_df["Curve_ID"] = active_df["Curve_ID"].fillna("default")

    rows: List[Dict[str, Any]] = []
    for _, crow in curve_summary_df[curve_summary_df["Status"] == "OK"].iterrows():
        oligo = crow["Oligo_Combination"]
        temp = crow["Annealing_Temp_C"]
        cid = crow["Curve_ID"]
        unit = crow["Conc_Unit"]
        g_lbl = f"({oligo}, {temp}, {cid})"

        t_mask = active_df["Annealing_Temp_C"].isna() if pd.isna(temp) else (active_df["Annealing_Temp_C"] == temp)
        sub_ot = active_df[(active_df["Oligo_Combination"] == oligo) & t_mask]

        blanks_df = sub_ot[(sub_ot["Control_Role"] == ROLE_NTC) & ((sub_ot["Curve_ID"] == cid) | (sub_ot["Curve_ID"] == "default"))]
        c_slope = crow.get("Slope")
        c_intercept = crow.get("Intercept")
        blank_vals: List[float] = []
        k_amp = 0
        lob_incomplete = False
        for _, brow in blanks_df.iterrows():
            if not bool(brow.get("Amplified")):
                blank_vals.append(0.0)
                continue
            bc_raw = brow.get("Back_Calc_Conc")
            bc_curve = brow.get("Back_Calc_Curve_ID")
            bc_matches_curve = (
                str(bc_curve) == str(cid)
                if pd.notna(bc_curve)
                else ("Back_Calc_Curve_ID" not in blanks_df.columns and str(brow.get("Curve_ID")) == str(cid))
            )
            if bc_matches_curve and pd.notna(bc_raw) and float(bc_raw) > 0:
                blank_vals.append(float(bc_raw))
                k_amp += 1
                continue
            # Shared NTC without curve-specific Back_Calc_Conc: back-calculate using current curve
            k_amp += 1
            b_cq = brow.get("Cq")
            converted = np.nan
            if pd.notna(b_cq) and pd.notna(c_slope) and pd.notna(c_intercept) and float(c_slope) != 0:
                try:
                    cand = float(10.0 ** ((float(b_cq) - float(c_intercept)) / float(c_slope)))
                    if math.isfinite(cand) and cand > 0:
                        converted = cand
                except OverflowError:
                    converted = np.nan
            if not np.isnan(converted):
                blank_vals.append(converted)
            else:
                lob_incomplete = True
                msg = (
                    f"Amplified blank well {brow.get('Well')} in {g_lbl} could not be converted to concentration; "
                    f"counted in Blank_Amp_Count and marking LoB unavailable (NaN)."
                )
                logger.warning(msg)
                if warnings_out is not None:
                    warnings_out.append(msg)
        if lob_incomplete:
            lob = np.nan
        else:
            lob = _compute_lob(np.array(blank_vals, dtype=float), k_amp, thresholds, g_lbl, warnings_out)

        std_df = sub_ot[(sub_ot["Control_Role"] == ROLE_STANDARD) & (sub_ot["Curve_ID"] == cid) & sub_ot["Concentration"].notna() & (sub_ot["Concentration"] > 0)]

        lod_ep17, lod_method_lbl, size_flag = (
            _compute_ep17_lod(std_df, lob, thresholds)
            if lod_method in ("ep17", "both")
            else (np.nan, "skipped", "EXPLORATORY_SMALL_N")
        )
        lod_probit, probit_status = (
            _compute_probit_lod(std_df, thresholds, g_lbl, warnings_out)
            if lod_method in ("probit", "both")
            else (np.nan, "SKIPPED")
        )
        loq = _compute_loq(std_df, thresholds)

        rows.append({
            "Oligo_Combination": oligo,
            "Annealing_Temp_C": temp,
            "Curve_ID": cid,
            "Conc_Unit": unit,
            "LoB": lob,
            "Blank_Amp_Count": k_amp,
            "Blank_Total_Count": len(blanks_df),
            "LoD_EP17": lod_ep17,
            "LoD_EP17_Method": lod_method_lbl,
            "EP17_Sample_Size_Flag": size_flag,
            "LoD_Probit": lod_probit,
            "Probit_Status": probit_status,
            "LoQ": loq,
        })

    return pd.DataFrame(rows, columns=cols)
