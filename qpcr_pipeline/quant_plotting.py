"""Dual PNG/Inkscape-SVG plotting for standard curves and LoB/LoD/LoQ hit-rate summaries."""

from pathlib import Path
from typing import Dict, List, Optional

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from qpcr_pipeline.control_roles import ROLE_NTC, ROLE_STANDARD
from qpcr_pipeline.io_utils import safe_filename_part
from qpcr_pipeline.plotting import NTC_PALETTE, SAMPLE_PALETTE, _unique_tag, save_dual
from qpcr_pipeline.thresholds import DEFAULT_THRESHOLDS, QCThresholds

plt.rcParams["svg.fonttype"] = "none"
plt.rcParams["font.family"] = "DejaVu Sans"


def _colliding_labels(values) -> set:
    """Return labels whose sanitized forms collide with another distinct label."""
    by_safe: Dict[str, set] = {}
    for raw in values:
        s = str(raw)
        by_safe.setdefault(safe_filename_part(s), set()).add(s)
    out = set()
    for raws in by_safe.values():
        if len(raws) > 1:
            out.update(raws)
    return out


def _safe_unique_part(raw: str, colliding: set) -> str:
    s = str(raw)
    cleaned = safe_filename_part(s)
    if cleaned != s or s in colliding:
        return _unique_tag(s)
    return cleaned


def _quant_curve_stem(prefix: str, oligo: str, temp, cid: str, multi_oligo: bool, col_oligos: set, col_cids: set) -> str:
    cid_part = _safe_unique_part(cid, col_cids)
    if not multi_oligo:
        return f"{prefix}_{cid_part}"
    oligo_part = _safe_unique_part(oligo, col_oligos)
    t_part = "na" if pd.isna(temp) else safe_filename_part(f"{float(temp):g}C")
    return f"{prefix}_{oligo_part}_{t_part}_{cid_part}"


def plot_standard_curves(
    wells_df: pd.DataFrame,
    curve_df: pd.DataFrame,
    png_dir: Path,
    svg_dir: Path,
    base_name: str,
    thresholds: QCThresholds = DEFAULT_THRESHOLDS,
    written_files: Optional[List[Path]] = None,
    color_map: Optional[Dict[str, str]] = None,
) -> List[Path]:
    """Render standard-curve OLS regression plots (with censored NaN markers) as PNG and SVG."""
    out_paths: List[Path] = []
    ok_curves = curve_df[curve_df["Status"] == "OK"] if not curve_df.empty else pd.DataFrame()
    if ok_curves.empty:
        return out_paths

    omitted = wells_df["Vendor_Omitted"].fillna(False).astype(bool) if "Vendor_Omitted" in wells_df.columns else pd.Series(False, index=wells_df.index)
    active = wells_df[~omitted].copy()
    multi_oligo = ok_curves["Oligo_Combination"].nunique() > 1 or ok_curves["Annealing_Temp_C"].nunique(dropna=False) > 1
    col_oligos = _colliding_labels(ok_curves["Oligo_Combination"].tolist())
    col_cids = _colliding_labels(ok_curves["Curve_ID"].tolist())

    for idx_row, (_, crow) in enumerate(ok_curves.iterrows()):
        oligo = crow["Oligo_Combination"]
        temp = crow["Annealing_Temp_C"]
        cid = str(crow["Curve_ID"])
        raw_u = crow.get("Conc_Unit")
        unit = "" if pd.isna(raw_u) else str(raw_u).strip()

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
            std_templates = list(
                dict.fromkeys(
                    amp_sub.sort_values("Concentration", ascending=False)["Template"].astype(str)
                )
            )
            for s_idx, tmpl in enumerate(std_templates):
                t_df = amp_sub[amp_sub["Template"].astype(str) == tmpl]
                dot_col = (
                    color_map[tmpl]
                    if color_map and tmpl in color_map
                    else SAMPLE_PALETTE[s_idx % len(SAMPLE_PALETTE)]
                )
                ax.scatter(
                    np.log10(t_df["Concentration"].astype(float)),
                    t_df["Cq"].astype(float),
                    color=dot_col, s=48, zorder=4, label=tmpl,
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
            label=f"Slope={crow['Slope']:.2f}, R²={crow['R_Squared']:.4f}, Eff={crow['Efficiency_Pct']:.1f}%",
        )

        t_lbl = "n/a" if pd.isna(temp) else f"{temp:g} °C"
        ax.set_title(f"Standard Curve: {oligo} ({t_lbl}) — {cid}", fontsize=11, fontweight="bold")
        ax.set_xlabel(f"log10(Concentration [{unit}])" if unit else "log10(Concentration)", fontsize=10)
        ax.set_ylabel("Cq", fontsize=10)
        ax.grid(True, linestyle="--", alpha=0.35)
        n_leg = len(ax.get_legend_handles_labels()[0])
        ax.legend(
            fontsize=8,
            loc="upper center",
            bbox_to_anchor=(0.5, -0.16),
            ncol=min(3, max(1, n_leg)),
            frameon=True,
        )
        fig.tight_layout()

        stem = _quant_curve_stem("Standard_Curve", str(oligo), temp, cid, multi_oligo, col_oligos, col_cids)
        out_paths.append(save_dual(fig, png_dir, svg_dir, base_name, stem, written_files=written_files))
    return out_paths


def plot_quant_cq_comparison(
    wells_df: pd.DataFrame,
    png_dir: Path,
    svg_dir: Path,
    base_name: str,
    thresholds: QCThresholds = DEFAULT_THRESHOLDS,
    written_files: Optional[List[Path]] = None,
) -> Optional[Path]:
    """Render Cq comparison grouped by concentration level and colored by Curve_ID (matrix), with NTCs in red."""
    if wells_df.empty or "Control_Role" not in wells_df.columns or "Concentration" not in wells_df.columns:
        return None
    omitted = wells_df["Vendor_Omitted"].fillna(False).astype(bool) if "Vendor_Omitted" in wells_df.columns else pd.Series(False, index=wells_df.index)
    active = wells_df[~omitted].copy()
    active["Curve_ID"] = active["Curve_ID"].fillna("default") if "Curve_ID" in active.columns else "default"

    std_all = active[(active["Control_Role"] == ROLE_STANDARD) & active["Concentration"].notna() & (active["Concentration"] > 0)]
    if std_all.empty:
        return None

    groups = list(std_all.groupby(["Oligo_Combination", "Annealing_Temp_C"], dropna=False, sort=False))
    fig, axes = plt.subplots(len(groups), 1, figsize=(11.5, max(4.2, 3.8 * len(groups))), squeeze=False)
    curves = list(dict.fromkeys(std_all["Curve_ID"]))
    curve_colors = {cid: SAMPLE_PALETTE[i % len(SAMPLE_PALETTE)] for i, cid in enumerate(curves)}

    for r_i, ((oligo, temp), _sub_std) in enumerate(groups):
        ax = axes[r_i, 0]
        t_mask = active["Annealing_Temp_C"].isna() if pd.isna(temp) else (active["Annealing_Temp_C"] == temp)
        sub_ot = active[(active["Oligo_Combination"] == oligo) & t_mask]
        sub_s = sub_ot[(sub_ot["Control_Role"] == ROLE_STANDARD) & sub_ot["Concentration"].notna() & (sub_ot["Concentration"] > 0)]
        ntc_s = sub_ot[sub_ot["Control_Role"] == ROLE_NTC]

        concs = sorted({float(c) for c in sub_s["Concentration"].unique()}, reverse=True)
        ntc_names = list(dict.fromkeys(ntc_s["Template"]))
        x_labels = [f"{c:.3g}" for c in concs] + ntc_names
        x_pos = np.arange(len(x_labels), dtype=float)
        n_c = max(1, len(curves))
        width = min(0.28, 0.78 / n_c)

        for c_idx, cid in enumerate(curves):
            offset = (c_idx - (n_c - 1) / 2.0) * width
            means, sds, xs = [], [], []
            for k_idx, conc in enumerate(concs):
                grp = sub_s[(sub_s["Curve_ID"] == cid) & (sub_s["Concentration"] == conc)]
                if grp.empty:
                    continue
                cqs = grp.loc[grp["Amplified"].astype(bool), "Cq"].dropna()
                m_val = float(cqs.mean()) if len(cqs) > 0 else thresholds.undetermined_cq
                s_val = float(cqs.std(ddof=1)) if len(cqs) > 1 else 0.0
                means.append(m_val)
                sds.append(s_val)
                xs.append(x_pos[k_idx] + offset)
                lbl = "ND" if len(cqs) == 0 else f"{m_val:.1f}"
                ax.text(x_pos[k_idx] + offset, m_val + s_val + 0.6, lbl, ha="center", va="bottom", fontsize=7.5, fontweight="bold", color=curve_colors[cid])
            if xs:
                ax.bar(xs, means, width=width, yerr=sds, capsize=2.5, color=curve_colors[cid], alpha=0.9, label=str(cid))

        for n_i, n_name in enumerate(ntc_names):
            pos = x_pos[len(concs) + n_i]
            grp = ntc_s[ntc_s["Template"] == n_name]
            cqs = grp.loc[grp["Amplified"].astype(bool), "Cq"].dropna()
            m_val = float(cqs.mean()) if len(cqs) > 0 else thresholds.undetermined_cq
            s_val = float(cqs.std(ddof=1)) if len(cqs) > 1 else 0.0
            ncol = NTC_PALETTE[n_i % len(NTC_PALETTE)]
            ax.bar([pos], [m_val], width=min(0.45, width * 1.4), yerr=[s_val], capsize=2.5, color=ncol, alpha=0.9, label=f"NTC: {n_name}")
            lbl = "ND" if len(cqs) == 0 else f"{m_val:.1f}"
            ax.text(pos, m_val + s_val + 0.6, lbl, ha="center", va="bottom", fontsize=7.5, fontweight="bold", color=ncol)

        ax.axhline(thresholds.undetermined_cq, color="#94A3B8", linestyle="--", linewidth=1.0)
        t_lbl = "n/a" if pd.isna(temp) else f"{temp:g} °C"
        ax.set_title(f"Cq Comparison by Concentration & Matrix: {oligo} ({t_lbl})", fontsize=11, fontweight="bold")
        ax.set_xticks(x_pos)
        ax.set_xticklabels(x_labels, fontsize=8.5, rotation=20 if len(x_labels) > 8 else 0)
        ax.set_ylabel("Mean Cq (cycles)", fontsize=9.5)
        ax.set_ylim(0, thresholds.undetermined_cq + 7.0)
        ax.grid(axis="y", linestyle=":", alpha=0.45)
        ax.legend(
            fontsize=8,
            ncol=min(5, len(curves) + len(ntc_names)),
            loc="upper center",
            bbox_to_anchor=(0.5, -0.15),
            frameon=True,
        )
        fig.tight_layout()

    fig.tight_layout()
    return save_dual(fig, png_dir, svg_dir, base_name, "Cq_Comparison_By_Matrix", written_files=written_files)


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
    col_oligos = _colliding_labels(lod_df["Oligo_Combination"].tolist())
    col_cids = _colliding_labels(lod_df["Curve_ID"].tolist())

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
        ax.axhline(95.0, color="#E11D48", linestyle="--", linewidth=1.5, label="95% Hit Rate")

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
        raw_u = lrow.get("Conc_Unit")
        u_str = "" if pd.isna(raw_u) else str(raw_u).strip()
        ax.set_xlabel(f"log10(Concentration [{u_str}])" if u_str else "log10(Concentration)", fontsize=10)
        ax.set_ylabel("Detection Rate (%)", fontsize=10)
        ax.set_ylim(-5, 108)
        ax.grid(True, linestyle="--", alpha=0.35)
        n_leg = len(ax.get_legend_handles_labels()[0])
        ax.legend(
            fontsize=8,
            loc="upper center",
            bbox_to_anchor=(0.5, -0.16),
            ncol=min(3, max(1, n_leg)),
            frameon=True,
        )
        fig.tight_layout()

        stem = _quant_curve_stem("LoD_Probit", str(oligo), temp, cid, multi_oligo, col_oligos, col_cids)
        out_paths.append(save_dual(fig, png_dir, svg_dir, base_name, stem, written_files=written_files))
    return out_paths


def plot_quant_cq_comparison(
    wells_df: pd.DataFrame,
    png_dir: Path,
    svg_dir: Path,
    base_name: str,
    thresholds: QCThresholds = DEFAULT_THRESHOLDS,
    written_files: Optional[List[Path]] = None,
) -> Optional[Path]:
    """Render Cq comparison grouped by concentration level and colored by Curve_ID (matrix), with NTCs in red."""
    if wells_df.empty or "Control_Role" not in wells_df.columns or "Concentration" not in wells_df.columns:
        return None
    omitted = wells_df["Vendor_Omitted"].fillna(False).astype(bool) if "Vendor_Omitted" in wells_df.columns else pd.Series(False, index=wells_df.index)
    active = wells_df[~omitted].copy()
    active["Curve_ID"] = active["Curve_ID"].fillna("default") if "Curve_ID" in active.columns else "default"

    std_all = active[(active["Control_Role"] == ROLE_STANDARD) & active["Concentration"].notna() & (active["Concentration"] > 0)]
    if std_all.empty:
        return None

    groups = list(std_all.groupby(["Oligo_Combination", "Annealing_Temp_C"], dropna=False, sort=False))
    fig, axes = plt.subplots(len(groups), 1, figsize=(11.5, max(4.2, 3.8 * len(groups))), squeeze=False)
    curves = list(dict.fromkeys(std_all["Curve_ID"]))
    curve_colors = {cid: SAMPLE_PALETTE[i % len(SAMPLE_PALETTE)] for i, cid in enumerate(curves)}

    for r_i, ((oligo, temp), _sub_std) in enumerate(groups):
        ax = axes[r_i, 0]
        t_mask = active["Annealing_Temp_C"].isna() if pd.isna(temp) else (active["Annealing_Temp_C"] == temp)
        sub_ot = active[(active["Oligo_Combination"] == oligo) & t_mask]
        sub_s = sub_ot[(sub_ot["Control_Role"] == ROLE_STANDARD) & sub_ot["Concentration"].notna() & (sub_ot["Concentration"] > 0)]
        ntc_s = sub_ot[sub_ot["Control_Role"] == ROLE_NTC]

        concs = sorted({float(c) for c in sub_s["Concentration"].unique()}, reverse=True)
        ntc_names = list(dict.fromkeys(ntc_s["Template"]))
        x_labels = [f"{c:.3g}" for c in concs] + ntc_names
        x_pos = np.arange(len(x_labels), dtype=float)
        n_c = max(1, len(curves))
        width = min(0.28, 0.78 / n_c)

        for c_idx, cid in enumerate(curves):
            offset = (c_idx - (n_c - 1) / 2.0) * width
            means, sds, xs = [], [], []
            for k_idx, conc in enumerate(concs):
                grp = sub_s[(sub_s["Curve_ID"] == cid) & (sub_s["Concentration"] == conc)]
                if grp.empty:
                    continue
                cqs = grp.loc[grp["Amplified"].astype(bool), "Cq"].dropna()
                m_val = float(cqs.mean()) if len(cqs) > 0 else thresholds.undetermined_cq
                s_val = float(cqs.std(ddof=1)) if len(cqs) > 1 else 0.0
                means.append(m_val)
                sds.append(s_val)
                xs.append(x_pos[k_idx] + offset)
                lbl = "ND" if len(cqs) == 0 else f"{m_val:.1f}"
                ax.text(x_pos[k_idx] + offset, m_val + s_val + 0.6, lbl, ha="center", va="bottom", fontsize=7.5, fontweight="bold", color=curve_colors[cid])
            if xs:
                ax.bar(xs, means, width=width, yerr=sds, capsize=2.5, color=curve_colors[cid], alpha=0.9, label=str(cid))

        for n_i, n_name in enumerate(ntc_names):
            pos = x_pos[len(concs) + n_i]
            grp = ntc_s[ntc_s["Template"] == n_name]
            cqs = grp.loc[grp["Amplified"].astype(bool), "Cq"].dropna()
            m_val = float(cqs.mean()) if len(cqs) > 0 else thresholds.undetermined_cq
            s_val = float(cqs.std(ddof=1)) if len(cqs) > 1 else 0.0
            ncol = NTC_PALETTE[n_i % len(NTC_PALETTE)]
            ax.bar([pos], [m_val], width=min(0.45, width * 1.4), yerr=[s_val], capsize=2.5, color=ncol, alpha=0.9, label=f"NTC: {n_name}")
            lbl = "ND" if len(cqs) == 0 else f"{m_val:.1f}"
            ax.text(pos, m_val + s_val + 0.6, lbl, ha="center", va="bottom", fontsize=7.5, fontweight="bold", color=ncol)

        ax.axhline(thresholds.undetermined_cq, color="#94A3B8", linestyle="--", linewidth=1.0)
        t_lbl = "n/a" if pd.isna(temp) else f"{temp:g} °C"
        ax.set_title(f"Cq Comparison by Concentration & Matrix: {oligo} ({t_lbl})", fontsize=11, fontweight="bold")
        ax.set_xticks(x_pos)
        ax.set_xticklabels(x_labels, fontsize=8.5, rotation=20 if len(x_labels) > 8 else 0)
        ax.set_ylabel("Mean Cq (cycles)", fontsize=9.5)
        ax.set_ylim(0, thresholds.undetermined_cq + 7.0)
        ax.grid(axis="y", linestyle=":", alpha=0.45)
        ax.legend(
            fontsize=8,
            ncol=min(5, len(curves) + len(ntc_names)),
            loc="upper center",
            bbox_to_anchor=(0.5, -0.15),
            frameon=True,
        )
        fig.tight_layout()

    fig.tight_layout()
    return save_dual(fig, png_dir, svg_dir, base_name, "Cq_Comparison_By_Matrix", written_files=written_files)
