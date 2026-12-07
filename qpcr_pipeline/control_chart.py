"""Positive-vs-negative-control summary chart (--control-chart)."""

import logging
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from qpcr_pipeline.control_roles import ROLE_NTC
from qpcr_pipeline.io_utils import format_temp_label, unique_temps_sorted
from qpcr_pipeline.layout_params import DEFAULT_LAYOUT_PARAMS, LayoutParams
from qpcr_pipeline.thresholds import DEFAULT_THRESHOLDS, QCThresholds

logger = logging.getLogger("qpcr_pipeline")

plt.rcParams["svg.fonttype"] = "none"


def _active_control_df(wells_df: pd.DataFrame) -> pd.DataFrame:
    omitted = (
        wells_df["Vendor_Omitted"].fillna(False).astype(bool)
        if "Vendor_Omitted" in wells_df.columns
        else pd.Series(False, index=wells_df.index)
    )
    return wells_df.loc[~omitted]


def _temp_match(df: pd.DataFrame, temp: float) -> pd.Series:
    return df["Annealing_Temp_C"].isna() if pd.isna(temp) else (df["Annealing_Temp_C"] == temp)


def plot_control_summary(
    wells_df: pd.DataFrame,
    png_dir: Path,
    svg_dir: Path,
    base_name: str,
    *,
    thresholds: QCThresholds = DEFAULT_THRESHOLDS,
    layout: LayoutParams = DEFAULT_LAYOUT_PARAMS,
    warnings_out: Optional[List[str]] = None,
) -> List[Path]:
    """Generate paginated two-panel control summary PNG/SVG charts. Returns list of PNG paths."""
    active = _active_control_df(wells_df)
    if "Control_Role" not in active.columns:
        msg = "Control_Role column missing; skipping --control-chart."
        logger.warning(msg)
        if warnings_out is not None:
            warnings_out.append(msg)
        return []

    pc_df = active.loc[active["Control_Role"] == "positive"]
    ntc_df = active.loc[active["Control_Role"] == ROLE_NTC]
    if pc_df.empty and ntc_df.empty:
        msg = "No positive control or NTC wells found; skipping --control-chart."
        logger.warning(msg)
        if warnings_out is not None:
            warnings_out.append(msg)
        return []

    # Build ordered (Oligo, Temp) categories across control wells
    ctrl_df = active.loc[active["Control_Role"].isin(["positive", ROLE_NTC])]
    categories: List[Tuple[str, float, str]] = []
    for oligo in list(dict.fromkeys(ctrl_df["Oligo_Combination"])):
        sub_o = ctrl_df[ctrl_df["Oligo_Combination"] == oligo]
        for temp in unique_temps_sorted(sub_o["Annealing_Temp_C"]):
            t_lbl = format_temp_label(temp)
            lbl = f"{oligo}\n{t_lbl}" if t_lbl != "n/a" else str(oligo)
            categories.append((oligo, temp, lbl))

    per_page = max(1, layout.max_categories_per_chart)
    pages = [categories[i:i + per_page] for i in range(0, len(categories), per_page)]
    png_paths: List[Path] = []

    for p_idx, page_cats in enumerate(pages, start=1):
        suffix = "" if len(pages) == 1 else f"_{p_idx}"
        stem = f"{base_name} - Control_Summary{suffix}"
        png_path = png_dir / f"{stem}.png"
        svg_path = svg_dir / f"{stem}.svg"

        fig, (ax_pc, ax_ntc) = plt.subplots(1, 2, figsize=(13.0, 5.2))
        x = np.arange(len(page_cats))
        x_labels = [c[2] for c in page_cats]

        # Left panel: Positive Controls
        if pc_df.empty:
            ax_pc.text(0.5, 0.5, "No positive control wells present", ha="center", va="center", transform=ax_pc.transAxes, fontsize=11, color="#555555")
            ax_pc.set_title("Positive Controls")
            ax_pc.set_xticks([])
            ax_pc.set_yticks([])
        else:
            pc_vals, pc_colors, pc_notes = [], [], []
            for oligo, temp, _ in page_cats:
                sub = pc_df.loc[(pc_df["Oligo_Combination"] == oligo) & _temp_match(pc_df, temp)]
                cqs = sub["Cq"].dropna()
                max_rfu = float(sub["Max_RFU"].max()) if ("Max_RFU" in sub.columns and sub["Max_RFU"].notna().any()) else np.nan
                rfu_txt = f"\nRFU:{max_rfu:.0f}" if not np.isnan(max_rfu) else ""
                if len(sub) == 0:
                    pc_vals.append(0.0)
                    pc_colors.append("#CBD5E1")
                    pc_notes.append("—")
                elif len(cqs) == 0:
                    pc_vals.append(thresholds.undetermined_cq)
                    pc_colors.append("#D97706")
                    pc_notes.append(f"ND{rfu_txt}")
                else:
                    m_cq = float(cqs.mean())
                    pc_vals.append(m_cq)
                    pc_colors.append("#00897B")
                    pc_notes.append(f"{m_cq:.1f}{rfu_txt}")
            bars = ax_pc.bar(x, pc_vals, color=pc_colors, width=0.55, label="Mean Cq (ND at cutoff)")
            for b, txt in zip(bars, pc_notes):
                ax_pc.text(b.get_x() + b.get_width() / 2.0, b.get_height() + 0.5, txt, ha="center", va="bottom", fontsize=7.5)
            ax_pc.set_ylim(0, thresholds.undetermined_cq * 1.18)
            ax_pc.set_xticks(x)
            ax_pc.set_xticklabels(x_labels, fontsize=8, rotation=20, ha="right")
            ax_pc.set_ylabel("Mean Cq")
            ax_pc.set_title("Positive Controls (Mean Cq & Max Signal)")
            ax_pc.legend(loc="upper right", fontsize=8)

        # Right panel: NTCs
        if ntc_df.empty:
            ax_ntc.text(0.5, 0.5, "No NTC wells present", ha="center", va="center", transform=ax_ntc.transAxes, fontsize=11, color="#555555")
            ax_ntc.set_title("No-Template Controls (NTC)")
            ax_ntc.set_xticks([])
            ax_ntc.set_yticks([])
        else:
            ntc_fracs, ntc_colors, ntc_notes = [], [], []
            for oligo, temp, _ in page_cats:
                sub = ntc_df.loc[(ntc_df["Oligo_Combination"] == oligo) & _temp_match(ntc_df, temp)]
                n_tot = len(sub)
                n_amp = int(sub["Cq"].notna().sum()) if n_tot > 0 else 0
                ntc_fracs.append((n_amp / n_tot) if n_tot > 0 else 0.0)
                ntc_colors.append("#DC2626" if n_amp > 0 else "#0284C7")
                ntc_notes.append(f"{n_amp}/{n_tot}" if n_tot > 0 else "0/0")
            bars = ax_ntc.bar(x, ntc_fracs, color=ntc_colors, width=0.55, label="NTC wells with Cq (n/N)")
            for b, txt in zip(bars, ntc_notes):
                ax_ntc.text(b.get_x() + b.get_width() / 2.0, b.get_height() + 0.03, txt, ha="center", va="bottom", fontsize=8.5)
            ax_ntc.set_ylim(0, 1.2)
            ax_ntc.set_xticks(x)
            ax_ntc.set_xticklabels(x_labels, fontsize=8, rotation=20, ha="right")
            ax_ntc.set_ylabel("Fraction Amplified")
            ax_ntc.set_title("NTC Amplification (n/N wells with Cq)")
            ax_ntc.legend(loc="upper right", fontsize=8)

        fig.suptitle(f"Control Summary{f' (Page {p_idx}/{len(pages)})' if len(pages) > 1 else ''}", fontsize=13, fontweight="bold")
        fig.tight_layout()
        fig.savefig(png_path, dpi=layout.control_chart_dpi)
        fig.savefig(svg_path)
        plt.close(fig)
        png_paths.append(png_path)

    return png_paths
