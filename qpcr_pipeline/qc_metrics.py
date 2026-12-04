"""QC aggregation, replicate statistics, and variation callouts."""

from typing import Dict, List, Tuple

import numpy as np
import pandas as pd

from qpcr_pipeline.thresholds import DEFAULT_THRESHOLDS, QCThresholds


def build_summary_and_qc(
    df: pd.DataFrame,
    thresholds: QCThresholds = DEFAULT_THRESHOLDS,
) -> Tuple[pd.DataFrame, List[Dict]]:
    """Aggregate well results by (Oligo, Temp, Template) and flag replicate variation."""
    rows = []
    qc_flags = []

    oligos = list(dict.fromkeys(df["Oligo_Combination"]))
    samples = list(dict.fromkeys(df["Template"]))

    for oligo in oligos:
        sub_o = df[df["Oligo_Combination"] == oligo]
        for temp in sorted(sub_o["Annealing_Temp_C"].unique()):
            sub_t = sub_o[sub_o["Annealing_Temp_C"] == temp]

            # Cross-sample delta Cq context when 2+ samples exist
            sample_means = {}
            for s in samples:
                s_df = sub_t[sub_t["Template"] == s]
                if len(s_df) and s_df["Amplified"].sum() > 0:
                    sample_means[s] = float(s_df["Cq"].dropna().mean())

            for tmpl in samples:
                sub = sub_t[sub_t["Template"] == tmpl]
                if len(sub) == 0:
                    continue
                n_rep = len(sub)
                n_amp = int(sub["Amplified"].sum())
                amp_pct = round(100.0 * n_amp / n_rep, 1)
                valid_cqs = sub["Cq"].dropna()
                cq_mean = float(valid_cqs.mean()) if len(valid_cqs) > 0 else np.nan
                cq_sd = float(valid_cqs.std(ddof=1)) if len(valid_cqs) > 1 else np.nan
                cq_cv = (100.0 * cq_sd / cq_mean) if (not np.isnan(cq_sd) and cq_mean > 0) else np.nan
                cq_adj_mean = float(sub["Cq_Adj"].mean())
                max_rfu_mean = float(sub["Max_RFU"].mean())
                tm_mean = float(sub["Tm_C"].mean())
                tm_sd = float(sub["Tm_C"].std(ddof=1)) if len(sub) > 1 else 0.0
                melt_h_mean = float(sub["Melt_Peak_dFdT"].mean())

                if n_amp == 0:
                    melt_desc = f"No amplicon peak (flat baseline; max slope at {tm_mean:.1f} °C, -dF/dT={melt_h_mean:.1f})"
                else:
                    melt_desc = f"Distinct melt peak at Tm = {tm_mean:.1f} ± {tm_sd:.1f} °C (-dF/dT={melt_h_mean:.1f})"

                # Specificity assessment (used only if requested)
                if len(sample_means) == 1 and n_amp == n_rep:
                    spec = f"Specific amplification ({tmpl}; {n_amp}/{n_rep})"
                elif len(sample_means) == 1 and n_amp == 0:
                    spec = f"Specific (no off-target; 0/{n_rep})"
                elif len(sample_means) >= 2:
                    others = [v for k, v in sample_means.items() if k != tmpl]
                    dcq = (cq_mean - others[0]) if (not np.isnan(cq_mean) and others) else np.nan
                    if not np.isnan(dcq) and abs(dcq) >= thresholds.dcq_differential:
                        spec = f"Differential amplification (ΔCq={dcq:+.2f})"
                    elif n_amp > 0:
                        spec = f"Non-specific amplification (ΔCq={dcq:+.2f})" if not np.isnan(dcq) else "Amplified"
                    else:
                        spec = f"No amplification (0/{n_rep})"
                else:
                    spec = f"No amplification (0/{n_rep})"

                # Replicate variation QC flagging
                issues = []
                if not np.isnan(cq_sd) and (cq_sd >= thresholds.cq_sd_flag or (not np.isnan(cq_cv) and cq_cv >= thresholds.cq_cv_flag_pct)):
                    well_vals = ", ".join(f"{r['Well']}={r['Cq']:.2f}" for _, r in sub.iterrows() if not pd.isna(r["Cq"]))
                    issues.append(f"Wide Cq spread (SD={cq_sd:.2f}, CV={cq_cv:.1f}%: {well_vals})")
                if n_amp > 0 and tm_sd > thresholds.tm_sd_flag_c:
                    tm_vals = ", ".join(f"{r['Well']}={r['Tm_C']:.1f}°C" for _, r in sub.iterrows())
                    issues.append(f"Tm shift (SD={tm_sd:.2f}°C: {tm_vals})")
                if 0 < n_amp < n_rep:
                    issues.append(f"Partial replicate dropout ({n_amp}/{n_rep} amplified)")
                if issues:
                    qc_flags.append({
                        "Oligo": oligo,
                        "Temp": int(temp) if float(temp).is_integer() else temp,
                        "Template": tmpl,
                        "Flag": "; ".join(issues),
                    })

                rows.append({
                    "Oligo_Combination": oligo,
                    "Annealing_Temp_C": int(temp) if float(temp).is_integer() else temp,
                    "Template": tmpl,
                    "Replicates_Amplified": f"{n_amp}/{n_rep}",
                    "Amp_Pct": amp_pct,
                    "Mean_Cq": round(cq_mean, 2) if not np.isnan(cq_mean) else np.nan,
                    "SD_Cq": round(cq_sd, 2) if not np.isnan(cq_sd) else np.nan,
                    "Mean_Cq_Adj": round(cq_adj_mean, 2),
                    "Mean_Max_RFU": round(max_rfu_mean, 1),
                    "Mean_Tm_C": round(tm_mean, 2),
                    "SD_Tm_C": round(tm_sd, 2),
                    "Mean_Melt_dFdT": round(melt_h_mean, 1),
                    "Melt_Curve_Analysis": melt_desc,
                    "Specificity_Assessment": spec,
                })

    return pd.DataFrame(rows), qc_flags
