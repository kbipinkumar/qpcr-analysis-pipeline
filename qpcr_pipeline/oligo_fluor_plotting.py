"""Dual 240-DPI PNG and Inkscape-editable SVG plots for oligo fluorescence runs."""

from pathlib import Path
from typing import Dict, List, Optional

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from qpcr_pipeline.plotting import SAMPLE_PALETTE, save_dual

plt.rcParams["svg.fonttype"] = "none"
plt.rcParams["font.family"] = "DejaVu Sans"


def _condition_colors(samples: List[str]) -> Dict[str, str]:
    return {s: SAMPLE_PALETTE[i % len(SAMPLE_PALETTE)] for i, s in enumerate(samples)}


def plot_grouped_stages(
    summary_df: pd.DataFrame,
    png_dir: Path,
    svg_dir: Path,
    base_name: str,
    stem: str,
    title: str,
    *,
    vertical_stack: bool = False,
) -> Path:
    """Plot Mean +/- SD grouped by Target across thermal reads."""
    reads = summary_df[["Read_Index", "Read_Label", "Read_Short"]].drop_duplicates().sort_values("Read_Index")
    n_reads = max(1, len(reads))
    targets = list(dict.fromkeys(summary_df["Target"]))
    samples = list(dict.fromkeys(summary_df["Sample_Name"]))
    cond_labels = {
        s: str(summary_df.loc[summary_df["Sample_Name"] == s, "Condition"].iloc[0])
        if "Condition" in summary_df.columns
        else str(s)
        for s in samples
    }
    cmap = _condition_colors(samples)

    if vertical_stack and n_reads > 1:
        nrows, ncols, figsize = n_reads, 1, (7.4, 3.1 * n_reads + 0.8)
    else:
        nrows, ncols, figsize = 1, n_reads, (max(10.5, 4.4 * n_reads), 4.8)

    fig, axes = plt.subplots(nrows, ncols, figsize=figsize, sharey=not vertical_stack, squeeze=False)
    axes_flat = axes.ravel()
    fig.suptitle(title, fontsize=12.5, fontweight="bold", y=0.98)

    n_s = max(1, len(samples))
    width = min(0.22, 0.78 / n_s)
    x = np.arange(len(targets))

    for ax, (_, rk) in zip(axes_flat, reads.iterrows()):
        sub_r = summary_df[summary_df["Read_Index"] == int(rk["Read_Index"])]
        for s_idx, sample in enumerate(samples):
            offset = (s_idx - (n_s - 1) / 2.0) * width
            means, sds = [], []
            for tgt in targets:
                row = sub_r[(sub_r["Target"] == tgt) & (sub_r["Sample_Name"] == sample)]
                if len(row):
                    means.append(float(row["Mean"].iloc[0]))
                    sds.append(0.0 if pd.isna(row["SD"].iloc[0]) else float(row["SD"].iloc[0]))
                else:
                    means.append(0.0)
                    sds.append(0.0)
            col = cmap[sample]
            bars = ax.bar(x + offset, means, width, yerr=sds, capsize=2.5, color=col, alpha=0.9, label=cond_labels[sample])
            for rect, mv, sv in zip(bars, means, sds):
                if mv > 0:
                    lbl = f"{mv/1e6:.2f}M" if mv >= 1e6 else (f"{mv/1e3:.0f}k" if mv >= 1e4 else f"{mv:.0f}")
                    ax.text(
                        rect.get_x() + rect.get_width() / 2.0,
                        rect.get_height() + sv,
                        lbl, ha="center", va="bottom", fontsize=6.5, color=col, fontweight="bold",
                    )
        ax.set_title(str(rk["Read_Label"]), fontsize=10.5, fontweight="bold")
        ax.set_xticks(x)
        ax.set_xticklabels(targets, fontsize=9, fontweight="bold")
        ax.grid(axis="y", linestyle=":", alpha=0.5)
        ax.set_ylabel("Fluorescence (RFU)", fontsize=9, fontweight="bold")

    handles, labels = axes_flat[0].get_legend_handles_labels()
    if handles:
        fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(0.5, 0.91), ncol=min(5, len(samples)), frameon=True, fontsize=8.5)
    fig.tight_layout(rect=[0, 0, 1, 0.85])
    return save_dual(fig, png_dir, svg_dir, base_name, stem)


def plot_single_stage(
    summary_df: pd.DataFrame,
    read_index: int,
    png_dir: Path,
    svg_dir: Path,
    base_name: str,
    stem: str,
    title: str,
) -> Path:
    """Plot a single thermal read Mean +/- SD grouped by Target (for PPTX addendum slides)."""
    sub = summary_df[summary_df["Read_Index"] == read_index]
    return plot_grouped_stages(sub, png_dir, svg_dir, base_name, stem, title, vertical_stack=False)


def plot_quenching_summary(
    summary_df: pd.DataFrame,
    png_dir: Path,
    svg_dir: Path,
    base_name: str,
    stem: str = "Quenching_Efficiency",
) -> Optional[Path]:
    """Plot conditional quenching efficiency (%) and residual background fluorescence."""
    if "Quenching_Eff_Pct" not in summary_df.columns:
        return None
    q_df = summary_df[summary_df["Quenching_Eff_Pct"].notna()].copy()
    if q_df.empty:
        return None

    reads = q_df[["Read_Index", "Read_Short"]].drop_duplicates().sort_values("Read_Index")
    q_samples = list(dict.fromkeys(q_df["Sample_Name"]))
    cond_labels = {
        s: str(q_df.loc[q_df["Sample_Name"] == s, "Condition"].iloc[0])
        if "Condition" in q_df.columns
        else str(s)
        for s in q_samples
    }
    cmap = _condition_colors(q_samples)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.6))
    fig.suptitle("Quenching Efficiency & Residual Background Signal", fontsize=12.5, fontweight="bold", y=0.98)

    x = np.arange(len(reads))
    width = min(0.32, 0.72 / max(1, len(q_samples)))
    for s_idx, sample in enumerate(q_samples):
        offset = (s_idx - (len(q_samples) - 1) / 2.0) * width
        effs, rfu_m, rfu_sd = [], [], []
        for _, rk in reads.iterrows():
            row = q_df[(q_df["Read_Index"] == int(rk["Read_Index"])) & (q_df["Sample_Name"] == sample)]
            if len(row):
                effs.append(float(row["Quenching_Eff_Pct"].iloc[0]))
                rfu_m.append(float(row["Mean"].iloc[0]))
                rfu_sd.append(0.0 if pd.isna(row["SD"].iloc[0]) else float(row["SD"].iloc[0]))
            else:
                effs.append(0.0); rfu_m.append(0.0); rfu_sd.append(0.0)
        col = cmap[sample]
        b1 = ax1.bar(x + offset, effs, width, color=col, alpha=0.9, label=cond_labels[sample])
        for r, ev in zip(b1, effs):
            ax1.text(r.get_x() + r.get_width() / 2, r.get_height() + 0.8, f"{ev:.1f}%", ha="center", va="bottom", fontsize=7.5, fontweight="bold", color=col)
        b2 = ax2.bar(x + offset, rfu_m, width, yerr=rfu_sd, capsize=3, color=col, alpha=0.9, label=cond_labels[sample])
        for r, mv, sv in zip(b2, rfu_m, rfu_sd):
            lbl = f"{mv/1e3:.0f}k" if mv >= 1e4 else f"{mv:.0f}"
            ax2.text(r.get_x() + r.get_width() / 2, r.get_height() + sv, lbl, ha="center", va="bottom", fontsize=7.5, fontweight="bold", color=col)

    x_lbls = [str(r["Read_Short"]) for _, r in reads.iterrows()]
    ax1.set_title("Quenching Efficiency vs Oligo (%)", fontsize=10.5, fontweight="bold")
    ax1.set_xticks(x); ax1.set_xticklabels(x_lbls, fontsize=9)
    ax1.set_ylim(0, 108); ax1.set_ylabel("Quenching (%)", fontsize=9, fontweight="bold")
    ax1.grid(axis="y", linestyle=":", alpha=0.5); ax1.legend(fontsize=8.5, loc="lower right")

    ax2.set_title("Residual Fluorescence (Zoomed)", fontsize=10.5, fontweight="bold")
    ax2.set_xticks(x); ax2.set_xticklabels(x_lbls, fontsize=9)
    ax2.set_ylabel("Mean Fluorescence (RFU)", fontsize=9, fontweight="bold")
    ax2.grid(axis="y", linestyle=":", alpha=0.5); ax2.legend(fontsize=8.5, loc="upper left")

    fig.tight_layout(rect=[0, 0, 1, 0.90])
    return save_dual(fig, png_dir, svg_dir, base_name, stem)


def plot_plate_qc_heatmap(
    df_wells: pd.DataFrame,
    n_rows: int,
    n_cols: int,
    png_dir: Path,
    svg_dir: Path,
    base_name: str,
    read_index: int = 0,
) -> Path:
    """Plot log10 full-plate QC heatmap across n_rows x n_cols."""
    mat = np.full((n_rows, n_cols), np.nan, dtype=float)
    sub = df_wells[df_wells["Read_Index"] == read_index]
    for _, r in sub.iterrows():
        ri = int(r["Well_Index"]) // n_cols
        ci = int(r["Well_Index"]) % n_cols
        val = float(r["Signal"]) if pd.notna(r["Signal"]) else np.nan
        if not np.isnan(val) and val > 0:
            mat[ri, ci] = np.log10(val)

    fig, ax = plt.subplots(figsize=(max(9.0, n_cols * 0.45), max(4.5, n_rows * 0.35)))
    cmap = plt.cm.viridis.with_extremes(bad="#F1F5F9")
    im = ax.imshow(mat, aspect="auto", cmap=cmap)
    ax.set_yticks(np.arange(n_rows))
    ax.set_yticklabels([chr(65 + i) for i in range(n_rows)], fontsize=8)
    ax.set_xticks(np.arange(n_cols))
    ax.set_xticklabels([str(c + 1) for c in range(n_cols)], fontsize=8)
    ax.set_title("Full-Plate QC Signal Heatmap (log10 RFU)", fontsize=12, fontweight="bold")
    ax.set_xlabel("Column", fontsize=9.5, fontweight="bold")
    ax.set_ylabel("Row", fontsize=9.5, fontweight="bold")
    cbar = fig.colorbar(im, ax=ax, shrink=0.85)
    cbar.set_label("log10(RFU)", fontsize=9)
    fig.tight_layout()
    return save_dual(fig, png_dir, svg_dir, base_name, "Plate_QC_Heatmap")
