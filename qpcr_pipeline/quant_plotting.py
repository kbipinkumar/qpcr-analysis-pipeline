"""Dual PNG/Inkscape-SVG plotting for standard curves and LoB/LoD/LoQ hit-rate summaries."""

from pathlib import Path
from typing import List, Optional

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from qpcr_pipeline.control_roles import ROLE_STANDARD
from qpcr_pipeline.io_utils import safe_filename_part
from qpcr_pipeline.plotting import SAMPLE_PALETTE, save_dual
from qpcr_pipeline.thresholds import DEFAULT_THRESHOLDS, QCThresholds

plt.rcParams["svg.fonttype"] = "none"
plt.rcParams["font.family"] = "DejaVu Sans"


def plot_standard_curves(
    wells_df: pd.DataFrame,
    curve_df: pd.DataFrame,
    png_dir: Path,
    svg_dir: Path,
    base_name: str,
    thresholds: QCThresholds = DEFAULT_THRESHOLDS,
    written_files: Optional[List[Path]] = None,
) -> List[Path]:
    """Render standard-curve OLS regression plots (with censored NaN markers) as PNG and SVG."""
    out_paths: List[Path] = []
    ok_curves = curve_df[curve_df["Status"] == "OK"] if not curve_df.empty else pd.DataFrame()
    if ok_curves.empty:
        return out_paths

    omitted = wells_df["Vendor_Omitted"].fillna(False).astype(bool) if "Vendor_Omitted" in wells_df.columns else pd.Series(False, index=wells_df.index)
    active = wells_df[~omitted].copy()
    multi_oligo = ok_curves["Oligo_Combination"].nunique() > 1 or ok_curves["Annealing_Temp_C"].nunique(dropna=False) > 1

    for idx_row, (_, crow) in enumerate(ok_curves.iterrows()):
        oligo = crow["Oligo_Combination"]
        temp = crow["Annealing_Temp_C"]
        cid = str(crow["Curve_ID"])
        unit = crow["Conc_Unit"] or "conc"

        t_mask = active["Annealing_Temp_C"].isna() if pd.isna(temp) else (active["Annealing_Temp_C"] == temp)
        sub = active[
            (active["Oligo_Combination"] == oligo)
            & t_mask
            & (active["Curve_ID"].fillna("default") == cid)
            & (active["Control_Role"] == ROLE_STANDARD)
            & active["Concentration"].notna()
            & (active["Concentration"] > 0)
        ]
        if sub.empty:
            continue

        fig, ax = plt.subplots(figsize=(7.2, 4.8))
        color = SAMPLE_PALETTE[idx_row % len(SAMPLE_PALETTE)]

        amp_sub = sub[sub["Amplified"].astype(bool) & sub["Cq"].notna()]
        cens_sub = sub[~(sub["Amplified"].astype(bool) & sub["Cq"].notna())]

        if not amp_sub.empty:
            ax.scatter(
                np.log10(amp_sub["Concentration"].astype(float)),
                amp_sub["Cq"].astype(float),
                color=color, s=48, zorder=4, label="Amplified standards",
            )
        if not cens_sub.empty:
            ax.scatter(
                np.log10(cens_sub["Concentration"].astype(float)),
                np.full(len(cens_sub), thresholds.undetermined_cq),
                color="#DC2626", marker="x", s=55, zorder=5,
                label=f"Non-detect (plotted at Cq={thresholds.undetermined_cq:g})",
            )

        x_all = np.log10(sub["Concentration"].astype(float))
        x_line = np.linspace(float(x_all.min()), float(x_all.max()), 100)
        y_line = float(crow["Slope"]) * x_line + float(crow["Intercept"])
        ax.plot(
            x_line, y_line, color=color, linewidth=2.0, linestyle="-",
            label=f"OLS: slope={crow['Slope']:.2f}, R²={crow['R_Squared']:.4f}, Eff={crow['Efficiency_Pct']:.1f}%",
        )

        t_lbl = "n/a" if pd.isna(temp) else f"{temp:g} °C"
        ax.set_title(f"Standard Curve: {oligo} ({t_lbl}) — {cid}", fontsize=11, fontweight="bold")
        ax.set_xlabel(f"log10(Concentration [{unit}])", fontsize=10)
        ax.set_ylabel("Cq", fontsize=10)
        ax.grid(True, linestyle="--", alpha=0.35)
        ax.legend(fontsize=8, loc="best")

        stem = (
            f"Standard_Curve_{safe_filename_part(oligo)}_{safe_filename_part(cid)}"
            if multi_oligo
            else f"Standard_Curve_{safe_filename_part(cid)}"
        )
        out_paths.append(save_dual(fig, png_dir, svg_dir, base_name, stem, written_files=written_files))
    return out_paths


def plot_lod_probit(
    wells_df: pd.DataFrame,
    lod_df: pd.DataFrame,
    png_dir: Path,
    svg_dir: Path,
    base_name: str,
    written_files: Optional[List[Path]] = None,
) -> List[Path]:
    """Render per-curve detection hit-rate plots with LoB/LoD/LoQ markers as PNG and SVG."""
    out_paths: List[Path] = []
    if lod_df.empty:
        return out_paths

    omitted = wells_df["Vendor_Omitted"].fillna(False).astype(bool) if "Vendor_Omitted" in wells_df.columns else pd.Series(False, index=wells_df.index)
    active = wells_df[~omitted].copy()
    multi_oligo = lod_df["Oligo_Combination"].nunique() > 1 or lod_df["Annealing_Temp_C"].nunique(dropna=False) > 1

    for idx_row, (_, lrow) in enumerate(lod_df.iterrows()):
        oligo = lrow["Oligo_Combination"]
        temp = lrow["Annealing_Temp_C"]
        cid = str(lrow["Curve_ID"])
        unit = lrow["Conc_Unit"] or "conc"

        t_mask = active["Annealing_Temp_C"].isna() if pd.isna(temp) else (active["Annealing_Temp_C"] == temp)
        sub = active[
            (active["Oligo_Combination"] == oligo)
            & t_mask
            & (active["Curve_ID"].fillna("default") == cid)
            & (active["Control_Role"] == ROLE_STANDARD)
            & active["Concentration"].notna()
            & (active["Concentration"] > 0)
        ]
        if sub.empty:
            continue

        rates = []
        for conc_val, grp in sorted(sub.groupby("Concentration"), key=lambda item: float(item[0])):
            det = float((grp["Amplified"].astype(bool) & grp["Cq"].notna()).mean()) * 100.0
            rates.append((np.log10(float(conc_val)), det))

        fig, ax = plt.subplots(figsize=(7.2, 4.4))
        xs = [r[0] for r in rates]
        ys = [r[1] for r in rates]
        color = SAMPLE_PALETTE[idx_row % len(SAMPLE_PALETTE)]
        ax.plot(xs, ys, marker="o", color=color, linewidth=2.0, label="Observed Detection %")
        ax.axhline(95.0, color="#64748B", linestyle=":", linewidth=1.2, label="95% Hit Rate")

        for col_name, lbl, lstyle, lcol in (
            ("LoD_EP17", "LoD (EP17)", "--", "#0F766E"),
            ("LoD_Probit", "LoD (Probit 95%)", "-.", "#7C3AED"),
            ("LoQ", "LoQ", "--", "#D97706"),
        ):
            val = lrow.get(col_name)
            if pd.notna(val) and float(val) > 0:
                ax.axvline(np.log10(float(val)), color=lcol, linestyle=lstyle, linewidth=1.5, label=f"{lbl}: {float(val):.3g}")

        t_lbl = "n/a" if pd.isna(temp) else f"{temp:g} °C"
        ax.set_title(f"Detection & Sensitivity Profile: {oligo} ({t_lbl}) — {cid}", fontsize=11, fontweight="bold")
        ax.set_xlabel(f"log10(Concentration [{unit}])", fontsize=10)
        ax.set_ylabel("Detection Rate (%)", fontsize=10)
        ax.set_ylim(-5, 108)
        ax.grid(True, linestyle="--", alpha=0.35)
        ax.legend(fontsize=8, loc="best")

        stem = (
            f"LoD_Probit_{safe_filename_part(oligo)}_{safe_filename_part(cid)}"
            if multi_oligo
            else f"LoD_Probit_{safe_filename_part(cid)}"
        )
        out_paths.append(save_dual(fig, png_dir, svg_dir, base_name, stem, written_files=written_files))
    return out_paths
