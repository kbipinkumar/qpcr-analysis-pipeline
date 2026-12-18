"""QC aggregation, replicate statistics, and variation callouts."""

import logging
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd

from qpcr_pipeline.control_roles import NTC_LABEL, ROLE_NTC, ROLE_STANDARD, is_ntc_raw_series
from qpcr_pipeline.io_utils import unique_temps_sorted
from qpcr_pipeline.thresholds import DEFAULT_THRESHOLDS, QCThresholds

logger = logging.getLogger("qpcr_pipeline")


def _compute_delta_cq(
    tmpl: str,
    stats: Dict[str, Dict],
    present_samples: List[str],
    amp_templates: List[str],
    thresholds: QCThresholds,
    n_cycles: Optional[int] = None,
) -> Tuple[float, str, str, str]:
    """Return (delta_cq, bound_type, reference_name, specificity_text) for one template."""
    st = stats[tmpl]
    n_rep, n_amp, mean_cq = st["n_rep"], st["n_amp"], st["mean_cq"]

    if not amp_templates:
        return np.nan, "none", "", f"No amplification (0/{n_rep})"

    ref_tmpl = min(amp_templates, key=lambda s: stats[s]["mean_cq"])
    ref_mean = stats[ref_tmpl]["mean_cq"]

    if len(present_samples) == 1:
        if n_amp == n_rep:
            return np.nan, "none", "", f"Specific amplification ({tmpl}; {n_amp}/{n_rep})"
        return np.nan, "none", "", f"Partial amplification ({n_amp}/{n_rep}; {tmpl})"

    if len(amp_templates) == 1:
        lb = max(0.0, float(n_cycles) - ref_mean) if n_cycles is not None else (thresholds.undetermined_cq - ref_mean)
        if n_amp == n_rep:
            return np.nan, "none", "", f"Specific amplification ({tmpl}; {n_amp}/{n_rep})"
        if n_amp > 0:
            return np.nan, "none", "", f"Partial amplification ({n_amp}/{n_rep}; {tmpl})"
        dcq_val = round(lb, 2)
        if lb >= thresholds.dcq_differential:
            spec = f"Specific (no off-target; 0/{n_rep}; Differential, ΔCq ≥ {lb:.1f} vs {ref_tmpl})"
        else:
            spec = f"Specific (no off-target; 0/{n_rep}; ΔCq ≥ {lb:.1f} vs {ref_tmpl})"
        return dcq_val, "lower_bound", ref_tmpl, spec

    # len(amp_templates) >= 2
    if n_amp == 0:
        lb = max(0.0, float(n_cycles) - ref_mean) if n_cycles is not None else (thresholds.undetermined_cq - ref_mean)
        dcq_val = round(lb, 2)
        if lb >= thresholds.dcq_differential:
            spec = f"Differential amplification (no amp 0/{n_rep}; ΔCq ≥ {lb:.1f} vs {ref_tmpl})"
        else:
            spec = f"No amplification (0/{n_rep}; ΔCq ≥ {lb:.1f} vs {ref_tmpl})"
        return dcq_val, "lower_bound", ref_tmpl, spec

    if tmpl != ref_tmpl:
        counterpart = ref_tmpl
    else:
        other_amps = [s for s in amp_templates if s != ref_tmpl]
        counterpart = min(other_amps, key=lambda s: stats[s]["mean_cq"])

    raw_dcq = mean_cq - stats[counterpart]["mean_cq"]
    dcq_val = round(raw_dcq, 2)
    partial_note = f"; partial {n_amp}/{n_rep}" if n_amp < n_rep else ""
    if abs(raw_dcq) >= thresholds.dcq_differential:
        spec = f"Differential amplification (ΔCq={raw_dcq:+.2f} vs {counterpart}{partial_note})"
    else:
        spec = f"Non-specific amplification (ΔCq={raw_dcq:+.2f} vs {counterpart}{partial_note})"
    return dcq_val, "exact", counterpart, spec


_SUMMARY_COLUMNS = [
    "Oligo_Combination", "Annealing_Temp_C", "Template", "Replicates_Amplified",
    "Amp_Pct", "Mean_Cq", "SD_Cq", "Mean_Cq_Adj", "Mean_Max_RFU",
    "Mean_Tm_C", "SD_Tm_C", "Mean_Melt_dFdT", "Melt_Curve_Analysis",
    "Delta_Cq", "Delta_Cq_Bound", "Delta_Cq_Reference", "Specificity_Assessment",
]


def _check_replicate_qc(
    sub: pd.DataFrame,
    oligo: str,
    temp,
    tmpl: str,
    thresholds: QCThresholds,
    qc_flags: List[Dict],
) -> Tuple[float, float, float, float, float, float, float, str]:
    """Compute replicate summary stats and append QC flags if variation exceeds thresholds."""
    n_rep = len(sub)
    n_amp = int(sub["Amplified"].sum())
    valid_cqs = sub.loc[sub["Amplified"], "Cq"].dropna()
    cq_mean = float(valid_cqs.mean()) if n_amp > 0 and len(valid_cqs) > 0 else np.nan
    cq_sd = float(valid_cqs.std(ddof=1)) if len(valid_cqs) > 1 else np.nan
    cq_cv = (100.0 * cq_sd / cq_mean) if (not np.isnan(cq_sd) and cq_mean > 0) else np.nan

    amp_sub = sub[sub["Amplified"]]
    amp_tms = amp_sub["Tm_C"].dropna()
    amp_melt_h = amp_sub["Melt_Peak_dFdT"].dropna()
    if n_amp == 0:
        tm_mean, tm_sd, melt_h_mean = np.nan, np.nan, np.nan
        all_tms = sub["Tm_C"].dropna()
        all_melt_h = sub["Melt_Peak_dFdT"].dropna()
        if len(all_tms) > 0:
            noise_tm = float(all_tms.mean())
            noise_h = float(all_melt_h.mean()) if len(all_melt_h) > 0 else np.nan
            melt_desc = f"No amplicon peak (flat baseline; noise max slope at {noise_tm:.1f} °C, -dF/dT={noise_h:.1f})"
        else:
            melt_desc = "No amplicon peak (flat baseline; noise max slope n/a)"
    else:
        tm_mean = float(amp_tms.mean()) if len(amp_tms) > 0 else np.nan
        tm_sd = float(amp_tms.std(ddof=1)) if len(amp_tms) > 1 else np.nan
        melt_h_mean = float(amp_melt_h.mean()) if len(amp_melt_h) > 0 else np.nan
        if len(amp_tms) == 0 and len(amp_melt_h) == 0:
            melt_desc = "Melt curve data unavailable"
        else:
            tm_sd_str = "n/a" if np.isnan(tm_sd) else f"{tm_sd:.1f}"
            tm_mean_str = "n/a" if np.isnan(tm_mean) else f"{tm_mean:.1f}"
            melt_h_str = "n/a" if np.isnan(melt_h_mean) else f"{melt_h_mean:.1f}"
            melt_desc = f"Distinct melt peak at Tm = {tm_mean_str} ± {tm_sd_str} °C (-dF/dT={melt_h_str})"

    issues = []
    if not np.isnan(cq_sd) and (cq_sd >= thresholds.cq_sd_flag or (not np.isnan(cq_cv) and cq_cv >= thresholds.cq_cv_flag_pct)):
        well_vals = ", ".join(f"{r['Well']}={r['Cq']:.2f}" for _, r in sub.iterrows() if not pd.isna(r["Cq"]))
        issues.append(f"Wide Cq spread (SD={cq_sd:.2f}, CV={cq_cv:.1f}%: {well_vals})")
    if n_amp >= 2 and not np.isnan(tm_sd) and tm_sd > thresholds.tm_sd_flag_c:
        tm_vals = ", ".join(
            f"{r['Well']}={r['Tm_C']:.1f}°C"
            for _, r in amp_sub.iterrows()
            if not pd.isna(r["Tm_C"])
        )
        issues.append(f"Tm shift (SD={tm_sd:.2f}°C: {tm_vals})")
    if 0 < n_amp < n_rep:
        issues.append(f"Partial replicate dropout ({n_amp}/{n_rep} amplified)")
    if issues:
        qc_flags.append({
            "Oligo": oligo,
            "Temp": None if pd.isna(temp) else (int(temp) if float(temp).is_integer() else temp),
            "Template": tmpl,
            "Flag": "; ".join(issues),
        })
    return cq_mean, cq_sd, tm_mean, tm_sd, melt_h_mean, n_amp, n_rep, melt_desc


def build_summary_and_qc(
    df: pd.DataFrame,
    thresholds: QCThresholds = DEFAULT_THRESHOLDS,
    n_cycles: Optional[int] = None,
    *,
    exclude_standard_roles: bool = False,
) -> Tuple[pd.DataFrame, List[Dict]]:
    """Aggregate well results by (Oligo, Temp, Template) and flag replicate variation."""
    if n_cycles is None:
        logger.warning(
            "Run cycle count unavailable (n_cycles=None); ΔCq lower bound falls back to thresholds.undetermined_cq (%g).",
            thresholds.undetermined_cq,
        )
    rows = []
    qc_flags = []

    omitted_mask = df["Vendor_Omitted"].fillna(False).astype(bool) if "Vendor_Omitted" in df.columns else pd.Series(False, index=df.index)
    omitted_wells = df.loc[omitted_mask, "Well"].tolist()
    full_non_omitted = df.loc[~omitted_mask]
    stats_df = full_non_omitted
    if exclude_standard_roles and "Control_Role" in stats_df.columns:
        std_only = full_non_omitted[full_non_omitted["Control_Role"] == ROLE_STANDARD]
        for (oligo_s, temp_s, tmpl_s), s_sub in std_only.groupby(
            ["Oligo_Combination", "Annealing_Temp_C", "Template"], dropna=False, sort=False
        ):
            _check_replicate_qc(s_sub, oligo_s, temp_s, tmpl_s, thresholds, qc_flags)
        stats_df = stats_df[stats_df["Control_Role"] != ROLE_STANDARD]

    oligos = list(dict.fromkeys(stats_df["Oligo_Combination"]))
    samples = list(dict.fromkeys(stats_df["Template"]))

    for oligo in oligos:
        sub_o = stats_df[stats_df["Oligo_Combination"] == oligo]
        for temp in unique_temps_sorted(sub_o["Annealing_Temp_C"]):
            if pd.isna(temp):
                sub_t = sub_o[sub_o["Annealing_Temp_C"].isna()]
            else:
                sub_t = sub_o[sub_o["Annealing_Temp_C"] == temp]

            present_samples = [s for s in samples if len(sub_t[sub_t["Template"] == s]) > 0]
            group_stats: Dict[str, Dict] = {}
            for s in present_samples:
                s_df = sub_t[sub_t["Template"] == s]
                s_amp_cqs = s_df.loc[s_df["Amplified"], "Cq"].dropna()
                s_n_amp = int(s_df["Amplified"].sum())
                group_stats[s] = {
                    "n_rep": len(s_df),
                    "n_amp": s_n_amp,
                    "mean_cq": float(s_amp_cqs.mean()) if s_n_amp > 0 and len(s_amp_cqs) > 0 else np.nan,
                }
            amp_templates = [
                s for s in present_samples
                if group_stats[s]["n_amp"] > 0 and not np.isnan(group_stats[s]["mean_cq"])
            ]

            for tmpl in present_samples:
                sub = sub_t[sub_t["Template"] == tmpl]
                n_rep = group_stats[tmpl]["n_rep"]
                cq_mean, cq_sd, tm_mean, tm_sd, melt_h_mean, n_amp, n_rep, melt_desc = _check_replicate_qc(
                    sub, oligo, temp, tmpl, thresholds, qc_flags,
                )
                amp_pct = round(100.0 * n_amp / n_rep, 1)
                cq_adj_mean = float(sub["Cq_Adj"].mean())
                max_rfu_mean = float(sub["Max_RFU"].mean())

                dcq_val, dcq_bound, dcq_ref, spec = _compute_delta_cq(
                    tmpl, group_stats, present_samples, amp_templates, thresholds, n_cycles=n_cycles,
                )

                rows.append({
                    "Oligo_Combination": oligo,
                    "Annealing_Temp_C": np.nan if pd.isna(temp) else (int(temp) if float(temp).is_integer() else temp),
                    "Template": tmpl,
                    "Replicates_Amplified": f"{n_amp}/{n_rep}",
                    "Amp_Pct": amp_pct,
                    "Mean_Cq": round(cq_mean, 2) if not np.isnan(cq_mean) else np.nan,
                    "SD_Cq": round(cq_sd, 2) if not np.isnan(cq_sd) else np.nan,
                    "Mean_Cq_Adj": round(cq_adj_mean, 2),
                    "Mean_Max_RFU": round(max_rfu_mean, 1),
                    "Mean_Tm_C": round(tm_mean, 2) if not np.isnan(tm_mean) else np.nan,
                    "SD_Tm_C": round(tm_sd, 2) if not np.isnan(tm_sd) else np.nan,
                    "Mean_Melt_dFdT": round(melt_h_mean, 1) if not np.isnan(melt_h_mean) else np.nan,
                    "Melt_Curve_Analysis": melt_desc,
                    "Delta_Cq": dcq_val,
                    "Delta_Cq_Bound": dcq_bound,
                    "Delta_Cq_Reference": dcq_ref,
                    "Specificity_Assessment": spec,
                })

    if omitted_wells:
        qc_flags.append({
            "Oligo": "Run-level",
            "Temp": "—",
            "Template": "All",
            "Flag": f"Omitted in instrument software (excluded from summary stats): {', '.join(omitted_wells)}",
        })
    if "Vendor_Amp_Status" in df.columns:
        amp_no_cq = df.loc[
            (df["Vendor_Amp_Status"].fillna("").astype(str).str.upper() == "AMP") & (df["Cq"].isna()),
            "Well",
        ].tolist()
        if amp_no_cq:
            qc_flags.append({
                "Oligo": "Run-level", "Temp": "—", "Template": "All",
                "Flag": f"Vendor ampStatus=AMP with no Cq: {', '.join(amp_no_cq)}",
            })
        inc_with_cq = df.loc[
            (df["Vendor_Amp_Status"].fillna("").astype(str).str.upper() == "INCONCLUSIVE") & (df["Cq"].notna()),
            "Well",
        ].tolist()
        if inc_with_cq:
            qc_flags.append({
                "Oligo": "Run-level", "Temp": "—", "Template": "All",
                "Flag": f"Vendor ampStatus=INCONCLUSIVE with Cq: {', '.join(inc_with_cq)}",
            })
    if "Bubble_Found" in df.columns:
        bubble_wells = df.loc[df["Bubble_Found"].fillna(False).astype(bool), "Well"].tolist()
        if bubble_wells:
            qc_flags.append({
                "Oligo": "Run-level", "Temp": "—", "Template": "All",
                "Flag": f"Bubble detected (bubbleFound=true): {', '.join(bubble_wells)}",
            })
    if "Control_Role" in df.columns:
        ntc_cq = df.loc[(df["Control_Role"] == ROLE_NTC) & (df["Cq"].notna()), "Well"].tolist()
        if ntc_cq:
            qc_flags.append({
                "Oligo": "Run-level", "Temp": "—", "Template": NTC_LABEL,
                "Flag": f"NTC well with Cq (contamination candidate): {', '.join(ntc_cq)}",
            })
    elif "Task" in df.columns or "Sample_Type" in df.columns:
        raw_ntc = df["Task"] if "Task" in df.columns else pd.Series(None, index=df.index)
        if "Sample_Type" in df.columns:
            raw_ntc = raw_ntc.where(raw_ntc.notna(), df["Sample_Type"])
        ntc_cq = df.loc[
            is_ntc_raw_series(raw_ntc) & (df["Cq"].notna()),
            "Well",
        ].tolist()
        if ntc_cq:
            qc_flags.append({
                "Oligo": "Run-level", "Temp": "—", "Template": NTC_LABEL,
                "Flag": f"NTC well with Cq (contamination candidate): {', '.join(ntc_cq)}",
            })

    return pd.DataFrame(rows, columns=_SUMMARY_COLUMNS), qc_flags
