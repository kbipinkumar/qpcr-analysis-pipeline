"""Dual 240-DPI PNG and Inkscape-editable SVG plots for oligo fluorescence runs."""

from pathlib import Path
from typing import Any, Dict, List, Optional, Set, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from qpcr_pipeline.layout_params import DEFAULT_LAYOUT_PARAMS
from qpcr_pipeline.plotting import SAMPLE_PALETTE, save_dual

plt.rcParams["svg.fonttype"] = "none"
plt.rcParams["font.family"] = "DejaVu Sans"


def _condition_colors(keys: List[str]) -> Dict[str, str]:
    return {k: SAMPLE_PALETTE[i % len(SAMPLE_PALETTE)] for i, k in enumerate(keys)}


def grouped_bar_positions(
    groups: List[str],
    series_order: List[Any],
    present: Set[Tuple[str, Any]],
    *,
    group_span: float = DEFAULT_LAYOUT_PARAMS.oligo_bar_group_span,
    max_width: float = DEFAULT_LAYOUT_PARAMS.oligo_bar_max_width,
) -> Tuple[float, Dict[Tuple[str, Any], float]]:
    """Compute contiguous, tick-centered bar x-positions and constant width per (group, series)."""
    group_members: Dict[str, List[Any]] = {
        g: [s for s in series_order if (g, s) in present]
        for g in groups
    }
    max_members = max(1, max((len(m) for m in group_members.values()), default=1))
    width = min(max_width, group_span / max_members)
    positions: Dict[Tuple[str, Any], float] = {}
    for t_idx, g in enumerate(groups):
        members = group_members[g]
        n = len(members)
        for j, s in enumerate(members):
            positions[(g, s)] = float(t_idx) + (j - (n - 1) / 2.0) * width
    return width, positions


def _place_fitted_figure_legend(fig, handles, labels) -> float:
    """Place a top-centered figure legend, wrapping rows so it never exceeds figure width."""
    if not handles:
        return 0.90
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    fig_bbox = fig.get_window_extent(renderer)
    max_w = fig_bbox.width * 0.94
    ncol = min(5, len(handles))
    leg = None
    while ncol >= 1:
        if leg is not None:
            leg.remove()
        leg = fig.legend(
            handles, labels, loc="upper center", bbox_to_anchor=(0.5, 0.93),
            ncol=ncol, frameon=True, fontsize=8.5,
        )
        fig.canvas.draw()
        if leg.get_window_extent(renderer).width <= max_w or ncol == 1:
            break
        ncol -= 1
    leg_h_frac = leg.get_window_extent(renderer).height / max(1.0, fig_bbox.height)
    return max(0.65, 0.91 - leg_h_frac)


def plot_grouped_stages(
    summary_df: pd.DataFrame,
    png_dir: Path,
    svg_dir: Path,
    base_name: str,
    stem: str,
    title: str,
    *,
    vertical_stack: bool = False,
    written_files: Optional[List[Path]] = None,
) -> Path:
    """Plot Mean +/- SD grouped by Target across thermal reads, skipping absent cells."""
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

    series_df = summary_df[["Sample_Name", "Dye"]].drop_duplicates()
    series_keys = [(str(r["Sample_Name"]), str(r["Dye"])) for _, r in series_df.iterrows()]
    dyes_per_sample: Dict[str, int] = {}
    for _sn, _dy in series_keys:
        dyes_per_sample[_sn] = dyes_per_sample.get(_sn, 0) + 1

    present_pairs: Set[Tuple[str, Tuple[str, str]]] = {
        (str(r["Target"]), (str(r["Sample_Name"]), str(r["Dye"])))
        for _, r in summary_df.iterrows()
        if pd.notna(r["Mean"])
    }
    width, bar_positions = grouped_bar_positions(targets, series_keys, present_pairs)
    x = np.arange(len(targets))

    for ax, (_, rk) in zip(axes_flat, reads.iterrows()):
        sub_r = summary_df[summary_df["Read_Index"] == int(rk["Read_Index"])]
        for s_idx, (sample, dye) in enumerate(series_keys):
            xs_plot, means, sds = [], [], []
            for tgt in targets:
                row = sub_r[(sub_r["Target"] == tgt) & (sub_r["Sample_Name"] == sample) & (sub_r["Dye"] == dye)]
                if len(row) and pd.notna(row["Mean"].iloc[0]):
                    xs_plot.append(bar_positions[(tgt, (sample, dye))])
                    means.append(float(row["Mean"].iloc[0]))
                    sds.append(0.0 if pd.isna(row["SD"].iloc[0]) else float(row["SD"].iloc[0]))
            col = cmap[sample] if dyes_per_sample.get(sample, 1) <= 1 else SAMPLE_PALETTE[s_idx % len(SAMPLE_PALETTE)]
            lbl_text = cond_labels[sample] if dyes_per_sample.get(sample, 1) <= 1 else f"{cond_labels[sample]} ({dye})"
            if not xs_plot:
                ax.bar([], [], width, color=col, alpha=0.9, label=lbl_text)
                continue
            bars = ax.bar(xs_plot, means, width, yerr=sds, capsize=2.5, color=col, alpha=0.9, label=lbl_text)
            for rect, mv, sv in zip(bars, means, sds):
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
    top_rect = _place_fitted_figure_legend(fig, handles, labels)
    fig.tight_layout(rect=[0, 0, 1, top_rect])
    return save_dual(fig, png_dir, svg_dir, base_name, stem, written_files=written_files)


def plot_single_stage(
    summary_df: pd.DataFrame,
    read_index: int,
    png_dir: Path,
    svg_dir: Path,
    base_name: str,
    stem: str,
    title: str,
    *,
    written_files: Optional[List[Path]] = None,
) -> Path:
    """Plot a single thermal read Mean +/- SD grouped by Target (for PPTX addendum slides)."""
    sub = summary_df[summary_df["Read_Index"] == read_index]
    return plot_grouped_stages(sub, png_dir, svg_dir, base_name, stem, title, vertical_stack=False, written_files=written_files)


def plot_quenching_summary(
    summary_df: pd.DataFrame,
    png_dir: Path,
    svg_dir: Path,
    base_name: str,
    stem: str = "Quenching_Efficiency",
    *,
    written_files: Optional[List[Path]] = None,
) -> Optional[Path]:
    """Plot conditional quenching efficiency (%) and residual background by (Target, Dye, Sample)."""
    if "Quenching_Eff_Pct" not in summary_df.columns:
        return None
    q_df = summary_df[summary_df["Quenching_Eff_Pct"].notna()].copy()
    if q_df.empty:
        return None

    reads = q_df[["Read_Index", "Read_Short"]].drop_duplicates().sort_values("Read_Index")
    series_keys = list(dict.fromkeys((str(r["Target"]), str(r["Dye"]), str(r["Sample_Name"])) for _, r in q_df.iterrows()))
    multi_target = len({k[0] for k in series_keys}) > 1
    multi_dye = len({k[1] for k in series_keys}) > 1
    series_labels: Dict[tuple, str] = {}
    for tgt, dye, sample in series_keys:
        sub_lbl = q_df[(q_df["Target"] == tgt) & (q_df["Dye"] == dye) & (q_df["Sample_Name"] == sample)]
        cond = str(sub_lbl["Condition"].iloc[0]) if "Condition" in sub_lbl.columns else sample
        prefix_parts = []
        if multi_target:
            prefix_parts.append(tgt)
        if multi_dye:
            prefix_parts.append(dye)
        series_labels[(tgt, dye, sample)] = f"{'/'.join(prefix_parts)}: {cond}" if prefix_parts else cond

    cmap = _condition_colors([str(k) for k in series_keys])

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.6))
    fig.suptitle("Quenching Efficiency & Residual Background Signal", fontsize=12.5, fontweight="bold", y=0.98)

    x = np.arange(len(reads))
    width = min(0.32, 0.72 / max(1, len(series_keys)))
    all_effs: List[float] = []
    for s_idx, skey in enumerate(series_keys):
        tgt, dye, sample = skey
        offset = (s_idx - (len(series_keys) - 1) / 2.0) * width
        xs_e, effs, rfu_m, rfu_sd = [], [], [], []
        for r_pos, (_, rk) in enumerate(reads.iterrows()):
            row = q_df[(q_df["Read_Index"] == int(rk["Read_Index"])) & (q_df["Target"] == tgt) & (q_df["Dye"] == dye) & (q_df["Sample_Name"] == sample)]
            if len(row):
                ev = float(row["Quenching_Eff_Pct"].iloc[0])
                xs_e.append(x[r_pos] + offset)
                effs.append(ev)
                all_effs.append(ev)
                rfu_m.append(float(row["Mean"].iloc[0]))
                rfu_sd.append(0.0 if pd.isna(row["SD"].iloc[0]) else float(row["SD"].iloc[0]))
        if not xs_e:
            continue
        col = cmap[str(skey)]
        lbl = series_labels[skey]
        b1 = ax1.bar(xs_e, effs, width, color=col, alpha=0.9, label=lbl)
        for r, ev in zip(b1, effs):
            va = "bottom" if ev >= 0 else "top"
            dy = 0.8 if ev >= 0 else -0.8
            ax1.text(r.get_x() + r.get_width() / 2, ev + dy, f"{ev:.1f}%", ha="center", va=va, fontsize=7.5, fontweight="bold", color=col)
        b2 = ax2.bar(xs_e, rfu_m, width, yerr=rfu_sd, capsize=3, color=col, alpha=0.9, label=lbl)
        for r, mv, sv in zip(b2, rfu_m, rfu_sd):
            rlbl = f"{mv/1e3:.0f}k" if mv >= 1e4 else f"{mv:.0f}"
            ax2.text(r.get_x() + r.get_width() / 2, r.get_height() + sv, rlbl, ha="center", va="bottom", fontsize=7.5, fontweight="bold", color=col)

    x_lbls = [str(r["Read_Short"]) for _, r in reads.iterrows()]
    y_lo = min(0.0, min(all_effs) - 8.0) if all_effs else 0.0
    y_hi = max(108.0, max(all_effs) + 8.0) if all_effs else 108.0
    ax1.axhline(0.0, color="#666666", linestyle="--", linewidth=0.8, alpha=0.7)
    ax1.set_title("Quenching Efficiency vs Oligo (%)", fontsize=10.5, fontweight="bold")
    ax1.set_xticks(x); ax1.set_xticklabels(x_lbls, fontsize=9)
    ax1.set_ylim(y_lo, y_hi); ax1.set_ylabel("Quenching (%)", fontsize=9, fontweight="bold")
    ax1.grid(axis="y", linestyle=":", alpha=0.5); ax1.legend(fontsize=8.0, loc="lower right")

    ax2.set_title("Residual Fluorescence (Zoomed)", fontsize=10.5, fontweight="bold")
    ax2.set_xticks(x); ax2.set_xticklabels(x_lbls, fontsize=9)
    ax2.set_ylabel("Mean Fluorescence (RFU)", fontsize=9, fontweight="bold")
    ax2.grid(axis="y", linestyle=":", alpha=0.5); ax2.legend(fontsize=8.0, loc="upper left")

    fig.tight_layout(rect=[0, 0, 1, 0.90])
    return save_dual(fig, png_dir, svg_dir, base_name, stem, written_files=written_files)


def plot_plate_qc_heatmap(
    df_wells: pd.DataFrame,
    n_rows: int,
    n_cols: int,
    png_dir: Path,
    svg_dir: Path,
    base_name: str,
    read_index: int = 0,
    *,
    written_files: Optional[List[Path]] = None,
) -> Path:
    """Plot log10 full-plate QC heatmap across n_rows x n_cols (split by dye for multiplex)."""
    sub = df_wells[df_wells["Read_Index"] == read_index]
    dyes = [str(d) for d in dict.fromkeys(sub["Dye"]) if d and str(d) != "Unresolved"]
    if len(dyes) <= 1:
        dye_panels = [(dyes[0] if dyes else None, sub)]
        n_panels = 1
        fig, ax0 = plt.subplots(figsize=(max(9.0, n_cols * 0.45), max(4.5, n_rows * 0.35)))
        axes_list = [ax0]
    else:
        n_panels = len(dyes)
        dye_panels = [(d, sub[sub["Dye"] == d]) for d in dyes]
        fig, axes = plt.subplots(1, n_panels, figsize=(max(9.0, n_cols * 0.40 * n_panels), max(4.5, n_rows * 0.35)), squeeze=False)
        axes_list = list(axes.ravel())
        fig.suptitle("Full-Plate QC Signal Heatmap by Dye (log10 RFU)", fontsize=12, fontweight="bold", y=0.98)

    cmap = plt.cm.viridis.with_extremes(bad="#F1F5F9")
    for ax, (dye_lbl, sub_d) in zip(axes_list, dye_panels):
        mat = np.full((n_rows, n_cols), np.nan, dtype=float)
        for _, r in sub_d.iterrows():
            ri = int(r["Well_Index"]) // n_cols
            ci = int(r["Well_Index"]) % n_cols
            if 0 <= ri < n_rows and 0 <= ci < n_cols:
                val = float(r["Signal"]) if pd.notna(r["Signal"]) else np.nan
                if not np.isnan(val) and val > 0:
                    mat[ri, ci] = np.log10(val)
        im = ax.imshow(mat, aspect="auto", cmap=cmap)
        ax.set_yticks(np.arange(n_rows))
        ax.set_yticklabels([chr(65 + i) for i in range(n_rows)], fontsize=8)
        ax.set_xticks(np.arange(n_cols))
        ax.set_xticklabels([str(c + 1) for c in range(n_cols)], fontsize=8)
        ax.set_title(
            f"{dye_lbl} (log10 RFU)" if n_panels > 1 else "Full-Plate QC Signal Heatmap (log10 RFU)",
            fontsize=11 if n_panels > 1 else 12,
            fontweight="bold",
        )
        ax.set_xlabel("Column", fontsize=9.5, fontweight="bold")
        ax.set_ylabel("Row", fontsize=9.5, fontweight="bold")
        cbar = fig.colorbar(im, ax=ax, shrink=0.85)
        cbar.set_label("log10(RFU)", fontsize=9)

    fig.tight_layout(rect=[0, 0, 1, 0.92] if n_panels > 1 else None)
    return save_dual(fig, png_dir, svg_dir, base_name, "Plate_QC_Heatmap", written_files=written_files)
