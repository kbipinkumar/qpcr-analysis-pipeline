"""Operational target classification for qPCR summary rows (--classify)."""

from dataclasses import dataclass
import logging
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd

from qpcr_pipeline.errors import InputError
from qpcr_pipeline.control_roles import ROLE_NTC
from qpcr_pipeline.thresholds import DEFAULT_THRESHOLDS, QCThresholds

logger = logging.getLogger("qpcr_pipeline")


@dataclass(frozen=True)
class ClassificationParams:
    """Parameters for operational target classification (reuses QCThresholds)."""

    low_rox_fraction: Optional[float] = None


def _temp_mask(df: pd.DataFrame, temp: float) -> pd.Series:
    if pd.isna(temp):
        return df["Annealing_Temp_C"].isna()
    return df["Annealing_Temp_C"] == temp


def classify_summary(
    summary_df: pd.DataFrame,
    wells_df: pd.DataFrame,
    thresholds: QCThresholds = DEFAULT_THRESHOLDS,
    params: Optional[ClassificationParams] = None,
) -> Tuple[pd.DataFrame, Dict[str, int]]:
    """Classify each summary row using operational rules (first match wins)."""
    if params is None:
        params = ClassificationParams()
    if params.low_rox_fraction is not None and not (0.0 < params.low_rox_fraction < 1.0):
        raise InputError(f"Invalid --low-rox-fraction {params.low_rox_fraction!r}; expected a value between 0 and 1.")
    if params.low_rox_fraction is None:
        logger.info("Low ROX check disabled (--low-rox-fraction not set).")

    omitted_mask = (
        wells_df["Vendor_Omitted"].fillna(False).astype(bool)
        if "Vendor_Omitted" in wells_df.columns
        else pd.Series(False, index=wells_df.index)
    )
    active = wells_df.loc[~omitted_mask]

    has_rox = "ROX_Median" in active.columns and active["ROX_Median"].notna().any()
    plate_rox_med = float(active["ROX_Median"].dropna().median()) if has_rox else np.nan

    labels: List[str] = []
    reasons_col: List[str] = []
    ntc_amp_col: List[str] = []
    dcq_ntc_col: List[float] = []
    counts: Dict[str, int] = {}

    for _, row in summary_df.iterrows():
        oligo = row["Oligo_Combination"]
        temp = row["Annealing_Temp_C"]
        tmpl = row["Template"]

        cond_mask = (active["Oligo_Combination"] == oligo) & _temp_mask(active, temp)
        row_wells = active.loc[cond_mask & (active["Template"] == tmpl)]

        if "Control_Role" in active.columns:
            ntc_wells = active.loc[cond_mask & (active["Control_Role"] == ROLE_NTC)]
            is_ntc_row = bool((row_wells["Control_Role"] == ROLE_NTC).any())
            is_pos_row = bool((row_wells["Control_Role"] == "positive").any())
        else:
            ntc_wells = active.iloc[0:0]
            is_ntc_row = False
            is_pos_row = False

        n_ntc_total = len(ntc_wells)
        ntc_cqs = ntc_wells.loc[ntc_wells["Cq"].notna(), "Cq"] if n_ntc_total > 0 else pd.Series([], dtype=float)
        n_ntc_amp = len(ntc_cqs)
        ntc_amp_col.append(f"{n_ntc_amp}/{n_ntc_total}" if n_ntc_total > 0 else "")

        row_mean_cq = row["Mean_Cq"]
        if n_ntc_amp > 0 and not pd.isna(row_mean_cq):
            dcq_ntc_col.append(round(float(ntc_cqs.mean()) - float(row_mean_cq), 2))
        else:
            dcq_ntc_col.append(np.nan)

        n_rep = len(row_wells)
        n_amp = int(row_wells["Amplified"].sum()) if n_rep > 0 else 0
        cq_sd = row["SD_Cq"]
        cq_cv = (100.0 * float(cq_sd) / float(row_mean_cq)) if (not pd.isna(cq_sd) and not pd.isna(row_mean_cq) and float(row_mean_cq) > 0) else np.nan
        tm_sd = row["SD_Tm_C"]

        weak_reasons: List[str] = []
        if 0 < n_amp < n_rep:
            weak_reasons.append(f"partial dropout ({n_amp}/{n_rep})")
        if not pd.isna(cq_sd) and float(cq_sd) >= thresholds.cq_sd_flag:
            weak_reasons.append(f"SD_Cq={float(cq_sd):.2f}>={thresholds.cq_sd_flag:.1f}")
        if not pd.isna(cq_cv) and cq_cv >= thresholds.cq_cv_flag_pct:
            weak_reasons.append(f"CV={cq_cv:.1f}%>={thresholds.cq_cv_flag_pct:g}%")
        if n_amp >= 2 and not pd.isna(tm_sd) and float(tm_sd) > thresholds.tm_sd_flag_c:
            weak_reasons.append(f"SD_Tm={float(tm_sd):.2f}>{thresholds.tm_sd_flag_c:.1f}C")
        if "Vendor_Amp_Status" in row_wells.columns and (row_wells["Vendor_Amp_Status"].fillna("").astype(str).str.upper() == "INCONCLUSIVE").any():
            weak_reasons.append("vendor ampStatus=INCONCLUSIVE")

        low_rox = False
        if params.low_rox_fraction is not None and not np.isnan(plate_rox_med) and "ROX_Median" in row_wells.columns:
            rox_vals = row_wells["ROX_Median"].dropna()
            if len(rox_vals) > 0 and (rox_vals < params.low_rox_fraction * plate_rox_med).any():
                low_rox = True

        # Precedence order (first match wins)
        if is_ntc_row:
            if row_wells["Cq"].notna().any():
                label, rsn = "NTC amplified", ["NTC well(s) produced a Cq"]
            else:
                label, rsn = "NTC clean", ["no NTC amplification"]
        elif low_rox:
            label = "Low ROX"
            rsn = [f"ROX_Median < {params.low_rox_fraction:g} * plate median ({plate_rox_med:.1f})"]
        elif n_amp == 0:
            label = "Failed"
            rsn = ["positive control failed to amplify"] if is_pos_row else ["0 replicates amplified"]
        elif weak_reasons:
            label = "Weak / inconclusive"
            rsn = weak_reasons
        elif n_ntc_amp > 0:
            label = "Pass with NTC background"
            rsn = [f"all replicates amplified; {n_ntc_amp}/{n_ntc_total} NTC amplified"]
        elif n_ntc_total > 0:
            label = "Specific pass"
            rsn = ["all replicates amplified; NTC clean"]
        else:
            label = "Pass (NTC not assessed)"
            rsn = ["all replicates amplified; no NTC wells"]

        labels.append(label)
        reasons_col.append("; ".join(rsn))
        counts[label] = counts.get(label, 0) + 1

    out_df = summary_df.copy()
    out_df["Target_Classification"] = labels
    out_df["Classification_Reasons"] = reasons_col
    out_df["NTC_Wells_Amplified"] = ntc_amp_col
    out_df["Delta_Cq_vs_NTC"] = dcq_ntc_col
    return out_df, counts
