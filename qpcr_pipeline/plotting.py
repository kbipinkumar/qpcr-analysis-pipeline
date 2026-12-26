"""Dual PNG (240 DPI) and Inkscape-editable SVG (svg.fonttype = 'none') plotting."""

import colorsys
import hashlib
import logging
import math
import textwrap
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Set, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from qpcr_pipeline.control_roles import ROLE_NTC, ROLE_STANDARD
from qpcr_pipeline.io_utils import format_temp_label, safe_filename_part, unique_temps_sorted
from qpcr_pipeline.thresholds import DEFAULT_THRESHOLDS, QCThresholds

logger = logging.getLogger("qpcr_pipeline")

plt.rcParams["svg.fonttype"] = "none"
plt.rcParams["font.family"] = "DejaVu Sans"

# 12 perceptually distinct non-red colors (reserving red/crimson hues for NTCs)
SAMPLE_PALETTE = [
    "#00897B", "#1565C0", "#7B1FA2", "#EF6C00", "#2E7D32", "#0097A7",
    "#D97706", "#3949AB", "#558B2F", "#6D4C41", "#0288D1", "#455A64",
]
NTC_PALETTE = ["#C62828", "#E53935", "#AD1457", "#B71C1C"]


def _hsv_to_hex(h_deg: float, s: float, v: float) -> str:
    r, g, b = colorsys.hsv_to_rgb((h_deg % 360.0) / 360.0, s, v)
    return f"#{int(round(r * 255)):02X}{int(round(g * 255)):02X}{int(round(b * 255)):02X}"


def _next_distinct_color(palette: List[str], used: Set[str], seed_idx: int, *, red_only: bool = False) -> str:
    for col in palette:
        if col.upper() not in used:
            return col
    max_attempts = 1024
    for step in range(max_attempts):
        idx = seed_idx + step
        if red_only:
            # 24 x 5 x 5 non-colliding red/crimson HSV grid (600 distinct hexes >= 384-well plate)
            hue = (338.0 + ((idx % 24) * (40.0 / 24.0))) % 360.0
            sat = 0.56 + 0.11 * ((idx // 24) % 5)
            val = 0.44 + 0.14 * ((idx // 120) % 5)
        else:
            # Golden-angle step mapped strictly outside red band [338..360, 0..22]
            hue = 25.0 + ((idx * 137.508) % 310.0)
            sat = 0.62 + 0.09 * (idx % 4)
            val = 0.54 + 0.11 * ((idx // 4) % 4)
        cand = _hsv_to_hex(hue, sat, val)
        if cand.upper() not in used:
            return cand
    logger.warning("Distinct color pool exhausted after %d attempts; reusing palette entry.", max_attempts)
    return palette[seed_idx % len(palette)]


def get_sample_color_map(
    samples: List[str],
    *,
    ntc_samples: Optional[Iterable[str]] = None,
    custom_colors: Optional[Dict[str, str]] = None,
) -> Dict[str, str]:
    """Assign a distinct color to each sample, reserving red hues for NTCs and honoring custom hex overrides."""
    custom_exact = {str(k).strip(): str(v).upper() for k, v in (custom_colors or {}).items()}
    custom_ci = {k.lower(): v for k, v in custom_exact.items()}
    ntc_set = {str(s).strip() for s in (ntc_samples or []) if s and str(s).strip()}
    ntc_ci = {s.lower() for s in ntc_set}

    result: Dict[str, str] = {}
    used: Set[str] = set()

    for s in samples:
        key = str(s).strip()
        col = custom_exact.get(key) or custom_ci.get(key.lower())
        if col:
            result[s] = col
            used.add(col.upper())

    ntc_idx = 0
    for s in samples:
        if s in result:
            continue
        key = str(s).strip()
        if key in ntc_set or key.lower() in ntc_ci:
            col = _next_distinct_color(NTC_PALETTE, used, ntc_idx, red_only=True)
            result[s] = col
            used.add(col.upper())
            ntc_idx += 1

    std_idx = 0
    for s in samples:
        if s in result:
            continue
        col = _next_distinct_color(SAMPLE_PALETTE, used, std_idx, red_only=False)
        result[s] = col
        used.add(col.upper())
        std_idx += 1

    return result


def save_dual(
    fig,
    png_dir: Path,
    svg_dir: Path,
    base_name: str,
    stem: str,
    written_files: Optional[List[Path]] = None,
) -> Path:
    """Save both PNG and Inkscape-editable SVG, closing fig even on error."""
    png_path = png_dir / f"{base_name} - {stem}.png"
    svg_path = svg_dir / f"{base_name} - {stem}.svg"
    try:
        fig.savefig(png_path, dpi=240, bbox_inches="tight")
        if written_files is not None:
            written_files.append(png_path)
        fig.savefig(svg_path, format="svg", bbox_inches="tight")
        if written_files is not None:
            written_files.append(svg_path)
    finally:
        plt.close(fig)
    return png_path


def _cq_comparison_grid(n_oligos: int, max_temps: int, max_cols: int = 3) -> Tuple[int, int, float, float]:
    """Choose (nrows, ncols, fig_w, fig_h) with at most max_cols charts wide so titles stay readable."""
    if n_oligos <= max_cols:
        return 1, max(1, n_oligos), max(9.6, 3.6 * n_oligos), 4.2

    ncols = min(max_cols, n_oligos)
    nrows = math.ceil(n_oligos / ncols)
    sub_w = max(3.2, min(4.2, 2.0 + 0.9 * max(1, max_temps)))
    sub_h = 2.65
    overhead_h = 1.15
    fig_w = max(10.0, ncols * sub_w)
    fig_h = max(4.8, nrows * sub_h + overhead_h)
    return nrows, ncols, fig_w, fig_h


def _role_group_rank(role: Optional[str]) -> int:
    if role == ROLE_STANDARD:
        return 0
    if role == "positive":
        return 1
    if role == ROLE_NTC:
        return 3
    return 2


def plot_cq_comparison(
    summary_df: pd.DataFrame,
    png_dir: Path,
    svg_dir: Path,
    base_name: str,
    color_map: Dict[str, str],
    thresholds: QCThresholds = DEFAULT_THRESHOLDS,
    role_map: Optional[Dict[str, str]] = None,
) -> Path:
    """Bar chart comparing Mean Cq across oligo combinations, temperatures, and samples."""
    oligos = list(dict.fromkeys(summary_df["Oligo_Combination"]))
    raw_samples = list(dict.fromkeys(summary_df["Template"]))
    if role_map:
        samples = sorted(raw_samples, key=lambda s: _role_group_rank(role_map.get(s)))
    else:
        samples = raw_samples
    n_oligos = max(1, len(oligos))
    max_temps = max(
        (summary_df[summary_df["Oligo_Combination"] == o]["Annealing_Temp_C"].nunique(dropna=False) for o in oligos),
        default=1,
    )
    nrows, ncols, fig_w, fig_h = _cq_comparison_grid(n_oligos, max_temps)

    fig, axes = plt.subplots(nrows, ncols, figsize=(fig_w, fig_h), sharey=True, squeeze=False)
    axes_flat = axes.ravel()
    is_gradient = summary_df["Annealing_Temp_C"].dropna().nunique() > 1
    prefix = "Gradient qPCR" if is_gradient else "qPCR"
    fig.suptitle(
        f"{prefix} Cq Comparison Across Oligo Combinations & Samples\n(Undetermined = {thresholds.undetermined_cq:.1f} for display)",
        fontsize=13, fontweight="bold", y=0.98,
    )

    n_s = max(1, len(samples))
    if role_map:
        ranks = [_role_group_rank(role_map.get(s)) for s in samples]
        n_gaps = sum(1 for i in range(1, len(ranks)) if ranks[i] != ranks[i - 1])
    else:
        ranks = [0] * len(samples)
        n_gaps = 0
    gap_units = 0.35
    total_units = n_s + n_gaps * gap_units
    width = min(0.36, 0.78 / max(1.0, total_units))
    rel_centers: List[float] = []
    cur = 0.0
    for i in range(len(samples)):
        if i > 0 and role_map and ranks[i] != ranks[i - 1]:
            cur += gap_units
        rel_centers.append(cur + 0.5)
        cur += 1.0
    mid = cur / 2.0
    offsets = [(c - mid) * width for c in rel_centers]

    for ax, oligo in zip(axes_flat, oligos):
        sub = summary_df[summary_df["Oligo_Combination"] == oligo].sort_values("Annealing_Temp_C")
        temps = unique_temps_sorted(sub["Annealing_Temp_C"])
        x = np.arange(len(temps))

        for s_idx, tmpl in enumerate(samples):
            offset = offsets[s_idx]
            vals, errs, raws = [], [], []
            for t in temps:
                if pd.isna(t):
                    row = sub[sub["Annealing_Temp_C"].isna() & (sub["Template"] == tmpl)]
                else:
                    row = sub[(sub["Annealing_Temp_C"] == t) & (sub["Template"] == tmpl)]
                if len(row):
                    r = row.iloc[0]
                    vals.append(r["Mean_Cq_Adj"])
                    errs.append(0.0 if pd.isna(r["SD_Cq"]) else r["SD_Cq"])
                    raws.append(r["Mean_Cq"])
                else:
                    vals.append(0.0)
                    errs.append(0.0)
                    raws.append(np.nan)

            col = color_map[tmpl]
            bars = ax.bar(x + offset, vals, width, yerr=errs, capsize=3, color=col, alpha=0.9, label=tmpl)
            for rect, raw_v, err_v in zip(bars, raws, errs):
                lbl = "ND" if pd.isna(raw_v) else f"{raw_v:.1f}"
                ax.text(
                    rect.get_x() + rect.get_width() / 2,
                    rect.get_height() + err_v + 0.8,
                    lbl,
                    ha="center", va="bottom", fontsize=7.5, fontweight="bold", color=col,
                )

        ax.axhline(thresholds.undetermined_cq, color="#666666", linestyle="--", linewidth=0.9, alpha=0.6)
        wrapped_title = textwrap.fill(str(oligo), width=24, break_long_words=False)
        title_pt = 9.5 if ("\n" in wrapped_title or len(str(oligo)) > 20) else 10.5
        ax.set_title(wrapped_title, fontsize=title_pt, fontweight="bold", pad=6)
        ax.set_xticks(x)
        ax.set_xticklabels([format_temp_label(t) for t in temps], fontsize=9)
        ax.set_ylim(0, max(52.0, thresholds.undetermined_cq + 7.0))
        ax.grid(axis="y", linestyle=":", alpha=0.5)

    for ax in axes_flat[n_oligos:]:
        ax.set_visible(False)
    for r_idx in range(nrows):
        axes[r_idx, 0].set_ylabel("Mean Cq (cycles)", fontsize=10, fontweight="bold")
    handles, labels = axes_flat[0].get_legend_handles_labels()
    if not oligos:
        axes_flat[0].set_axis_off()
        axes_flat[0].text(0.5, 0.5, "No summary rows available", ha="center", va="center", fontsize=11, transform=axes_flat[0].transAxes)
        fig.tight_layout(rect=[0, 0.02, 1, 0.89])
        return save_dual(fig, png_dir, svg_dir, base_name, "Cq_Comparison")
    ncol_leg = min(4, max(1, len(samples)))
    leg_rows = math.ceil(len(samples) / ncol_leg)
    bot_rect = min(0.28, 0.08 + 0.055 * leg_rows)
    top_rect = 0.89 if nrows == 1 else max(0.84, 1.0 - 0.65 / fig_h)
    fig.legend(
        handles, labels,
        loc="lower center", bbox_to_anchor=(0.5, 0.01),
        ncol=ncol_leg, frameon=True, fontsize=9.5,
    )
    fig.tight_layout(rect=[0, bot_rect, 1, top_rect], h_pad=1.6, w_pad=1.2)
    return save_dual(fig, png_dir, svg_dir, base_name, "Cq_Comparison")


def _unique_tag(label: str) -> str:
    """Return filesystem-safe label plus short SHA-256 suffix to prevent sanitizer collisions."""
    digest = hashlib.sha256(str(label).encode("utf-8")).hexdigest()[:8]
    return f"{safe_filename_part(label)}_{digest}"


def plot_single_panel(
    oligo: str,
    temp,
    row_ch: str,
    sub_df: pd.DataFrame,
    wells_lookup: Dict[str, Dict],
    png_dir: Path,
    svg_dir: Path,
    base_name: str,
    color_map: Dict[str, str],
    sample_tag: Optional[str] = None,
) -> Tuple[Path, Path]:
    """Generate individual Amplification & Melt Peak plots for one (Oligo, Temp) condition."""
    fig_a, ax_a = plt.subplots(figsize=(5.1, 3.35))
    max_cyc = 38
    seen_a = set()
    for _, r in sub_df.iterrows():
        w = wells_lookup[r["Well"]]
        tmpl = r["Template"]
        col = color_map[tmpl]
        if len(w["cycs"]):
            lbl = tmpl if tmpl not in seen_a else None
            seen_a.add(tmpl)
            ax_a.plot(w["cycs"], w["fls"], color=col, linewidth=1.4, alpha=0.9, label=lbl)
            max_cyc = max(max_cyc, int(np.max(w["cycs"])) + 2)
    ax_a.set_title("Amplification", fontsize=11, fontweight="bold", pad=6)
    ax_a.set_xlabel("Cycle", fontsize=9, fontweight="bold")
    ax_a.set_ylabel("ΔRn" if "Delta" in str(sub_df.columns) or float(sub_df["Max_RFU"].max()) < 20.0 else "RFU", fontsize=9, fontweight="bold")
    ax_a.set_xlim(1, max_cyc - 2 if max_cyc > 38 else 40)
    if float(sub_df["Min_RFU"].min()) < 0 and float(sub_df["Max_RFU"].max()) > 0.2:
        ax_a.set_ylim(bottom=0.0)
    ax_a.minorticks_on()
    ax_a.grid(True, which="major", linestyle=":", alpha=0.55, color="#B0B0B0")
    ax_a.tick_params(labelsize=8, direction="in", top=True, right=True)
    if seen_a:
        ax_a.legend(
            fontsize=7.5, loc="upper center", bbox_to_anchor=(0.5, -0.18),
            ncol=min(3, len(seen_a)), frameon=True, framealpha=0.88,
        )
    fig_a.tight_layout()
    t_str = "na" if pd.isna(temp) else (f"{int(temp)}" if float(temp).is_integer() else f"{temp}")
    safe_oligo = safe_filename_part(oligo)
    tag_part = f"_{_unique_tag(sample_tag)}" if sample_tag else ""
    amp_png = save_dual(fig_a, png_dir, svg_dir, base_name, f"{safe_oligo}_{t_str}C_Row{row_ch}{tag_part}_amp")

    fig_m, ax_m = plt.subplots(figsize=(5.1, 3.35))
    seen_m = set()
    for _, r in sub_df.iterrows():
        w = wells_lookup[r["Well"]]
        tmpl = r["Template"]
        col = color_map[tmpl]
        if len(w["tmps"]):
            lbl = tmpl if tmpl not in seen_m else None
            seen_m.add(tmpl)
            ax_m.plot(w["tmps"], w["dflt"], color=col, linewidth=1.4, alpha=0.9, label=lbl)
    ax_m.set_title("Melt Peak", fontsize=11, fontweight="bold", pad=6)
    ax_m.set_xlabel("Temperature, Celsius", fontsize=9, fontweight="bold")
    ax_m.set_ylabel("-d(RFU)/dT", fontsize=9, fontweight="bold")
    ax_m.set_xlim(60, 95)
    ax_m.minorticks_on()
    ax_m.grid(True, which="major", linestyle=":", alpha=0.55, color="#B0B0B0")
    ax_m.tick_params(labelsize=8, direction="in", top=True, right=True)
    if seen_m:
        ax_m.legend(
            fontsize=7.5, loc="upper center", bbox_to_anchor=(0.5, -0.18),
            ncol=min(3, len(seen_m)), frameon=True, framealpha=0.88,
        )
    fig_m.tight_layout()
    melt_png = save_dual(fig_m, png_dir, svg_dir, base_name, f"{safe_oligo}_{t_str}C_Row{row_ch}{tag_part}_melt")

    return amp_png, melt_png


def plot_oligo_combined(
    oligo: str,
    wells: List[Dict],
    png_dir: Path,
    svg_dir: Path,
    base_name: str,
    color_map: Dict[str, str],
    reserved_stems: Optional[Set[str]] = None,
) -> Path:
    """Generate multi-temperature combined Amplification & Melt curves for one oligo."""
    sub_wells = [w for w in wells if w["Oligo_Combination"] == oligo]
    temps = unique_temps_sorted(w["Annealing_Temp_C"] for w in sub_wells)
    samples = list(dict.fromkeys(w["Template"] for w in sub_wells))
    linestyles = ["-", "--", "-.", ":"]

    fig_h = 3.2 * len(temps) + 0.65
    fig, axes = plt.subplots(len(temps), 2, figsize=(12.5, fig_h), squeeze=False)
    fig.suptitle(f"{oligo} — Amplification & Melt Curves", fontsize=13, fontweight="bold", y=0.98)

    for r_idx, temp in enumerate(temps):
        ax_amp, ax_melt = axes[r_idx, 0], axes[r_idx, 1]
        if pd.isna(temp):
            t_wells = [w for w in sub_wells if pd.isna(w["Annealing_Temp_C"])]
        else:
            t_wells = [w for w in sub_wells if w["Annealing_Temp_C"] == temp]
        for s_idx, tmpl in enumerate(samples):
            tw = [w for w in t_wells if w["Template"] == tmpl]
            col = color_map[tmpl]
            ls = linestyles[s_idx % len(linestyles)]
            for i, w in enumerate(tw):
                lbl = (f"{tmpl} (n={len(tw)})" if len(temps) == 1 else tmpl) if i == 0 else None
                if len(w["cycs"]):
                    ax_amp.plot(w["cycs"], w["fls"], color=col, linestyle=ls, linewidth=1.6, alpha=0.88, label=lbl)
                if len(w["tmps"]):
                    ax_melt.plot(w["tmps"], w["dflt"], color=col, linestyle=ls, linewidth=1.6, alpha=0.88, label=lbl)

        t_lbl = format_temp_label(temp)
        ax_amp.set_title(f"{t_lbl} — Amplification", fontsize=10, fontweight="bold")
        ax_amp.set_xlabel("Cycle", fontsize=9)
        ax_amp.set_ylabel("RFU", fontsize=9)
        ax_amp.grid(True, linestyle=":", alpha=0.5)

        ax_melt.set_title(f"{t_lbl} — Melt Curve (-dF/dT)", fontsize=10, fontweight="bold")
        ax_melt.set_xlabel("Temperature (°C)", fontsize=9)
        ax_melt.set_ylabel("-dF/dT", fontsize=9)
        ax_melt.set_xlim(68, 95)
        melt_vals = [float(np.max(w["dflt"][w["tmps"] >= 68.0])) for w in t_wells if len(w["tmps"]) and np.any(w["tmps"] >= 68.0)]
        melt_max = max(melt_vals) if melt_vals else 50.0
        ax_melt.set_ylim(-10, max(50.0, melt_max * 1.18))
        ax_melt.grid(True, linestyle=":", alpha=0.5)

    handles, labels = [], []
    seen_labels: Set[str] = set()
    for ax in axes.ravel():
        h_list, l_list = ax.get_legend_handles_labels()
        for h, lbl in zip(h_list, l_list):
            if lbl not in seen_labels:
                seen_labels.add(lbl)
                handles.append(h)
                labels.append(lbl)
    bot_rect = 0.0
    if handles:
        ncol_leg = min(4, len(handles))
        leg_rows = math.ceil(len(handles) / ncol_leg)
        bot_rect = min(0.30, 0.07 + 0.055 * leg_rows)
        fig.legend(
            handles, labels,
            loc="lower center", bbox_to_anchor=(0.5, 0.01),
            ncol=ncol_leg, frameon=True, fontsize=8.5,
        )
    fig.tight_layout(rect=[0, bot_rect, 1, 0.95])
    stem = safe_filename_part(oligo)
    if reserved_stems is not None:
        if stem in reserved_stems:
            cand = f"Target_{stem}"
            suffix_n = 2
            while cand in reserved_stems:
                cand = f"Target_{stem}_{suffix_n}"
                suffix_n += 1
            stem = cand
        reserved_stems.add(stem)
    return save_dual(fig, png_dir, svg_dir, base_name, stem)
