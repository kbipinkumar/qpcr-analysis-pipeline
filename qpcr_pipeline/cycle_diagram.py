"""QuantStudio-style filled-area schematic PCR cycle diagram plotter (default enabled)."""

import logging
from pathlib import Path
from typing import List, Optional

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as patches

from qpcr_pipeline.layout_params import DEFAULT_LAYOUT_PARAMS, LayoutParams
from qpcr_pipeline.protocol_model import ProtocolModel

logger = logging.getLogger("qpcr_pipeline")

plt.rcParams["svg.fonttype"] = "none"

_BLUE_FILL = "#89C9F8"
_BLUE_EDGE = "#5DAEF0"
_AMBER_FILL = "#FDE68A"
_AMBER_EDGE = "#D97706"
_DIV_STAGE = "#B8C7D4"
_DIV_STEP = "#D5E2EC"
_FRAME_EDGE = "#CBD5E1"
_TEXT_DARK = "#111827"
_TEXT_MUTED = "#475569"
_STEP_LBL = "#EFF7FF"
_ICON_BLUE = "#1B7ED6"


def _fmt_hhmmss(duration_s: Optional[float]) -> str:
    if duration_s is None:
        return "n/a"
    dur_r = round(max(0.0, float(duration_s)), 3)
    whole = int(dur_r)
    frac_ms = int(round((dur_r - whole) * 1000))
    if frac_ms >= 1000:
        whole += 1
        frac_ms = 0
    hrs, rem = divmod(whole, 3600)
    mins, secs = divmod(rem, 60)
    base = f"{hrs:02d}:{mins:02d}:{secs:02d}"
    if frac_ms > 0:
        return f"{base}.{str(frac_ms).zfill(3).rstrip('0')}"
    return base


def _stage_title(raw_name: str, *, has_melt: bool = False, is_cycling: bool = False) -> str:
    n = (raw_name or "").strip()
    low = n.lower()
    if low == "hold":
        return "Hold"
    if low == "melt" or (has_melt and low in ("stage", "cycling")):
        return "Melt Curve"
    if low in ("pcr", "cycling") or (is_cycling and low == "stage"):
        return "PCR"
    return n or "Stage"


def _draw_camera_icon(ax, cx: float, cy: float, w: float = 0.19, h: float = 0.13) -> None:
    """Draw a crisp vector camera icon (no emoji fonts; Inkscape-editable)."""
    # White outer badge
    badge = patches.FancyBboxPatch(
        (cx - w * 0.62, cy - h * 0.68), w * 1.24, h * 1.36,
        boxstyle="round,pad=0.01,rounding_size=0.025",
        facecolor="#FFFFFF", edgecolor="#DBEAFE", linewidth=0.8, zorder=6,
    )
    ax.add_patch(badge)
    # Camera body
    body = patches.FancyBboxPatch(
        (cx - w * 0.44, cy - h * 0.36), w * 0.88, h * 0.66,
        boxstyle="round,pad=0.0,rounding_size=0.015",
        facecolor=_ICON_BLUE, edgecolor=_ICON_BLUE, linewidth=0.5, zorder=7,
    )
    ax.add_patch(body)
    # Top viewfinder bump
    bump = patches.Rectangle(
        (cx - w * 0.18, cy + h * 0.28), w * 0.36, h * 0.16,
        facecolor=_ICON_BLUE, edgecolor=_ICON_BLUE, zorder=7,
    )
    ax.add_patch(bump)
    # White lens ring
    lens = patches.Ellipse(
        (cx, cy - h * 0.03), w * 0.34, h * 0.40,
        facecolor="#FFFFFF", edgecolor=_ICON_BLUE, linewidth=0.5, zorder=8,
    )
    ax.add_patch(lens)


def plot_cycle_diagram(
    model: ProtocolModel,
    png_dir: Path,
    svg_dir: Path,
    base_name: str,
    *,
    layout: LayoutParams = DEFAULT_LAYOUT_PARAMS,
    warnings_out: Optional[List[str]] = None,
) -> Optional[Path]:
    """Render QuantStudio-style schematic PCR cycle diagram to PNG and SVG. Returns PNG path or None."""
    active_stages = [st for st in model.stages if st.steps]
    all_steps = [st for stage in active_stages for st in stage.steps]
    if not all_steps:
        msg = "No thermal cycling steps found; skipping --cycle-diagram."
        logger.warning(msg)
        if warnings_out is not None:
            warnings_out.append(msg)
        return None

    temps_seen = [s.temperature for s in all_steps if s.temperature is not None]
    for s in all_steps:
        if s.gradient is not None:
            temps_seen.extend([s.gradient[0], s.gradient[1]])
        if s.melt_end_temp is not None:
            temps_seen.append(s.melt_end_temp)
    t_min = min(temps_seen) if temps_seen else 50.0
    t_max = max(temps_seen) if temps_seen else 95.0
    span = max(20.0, t_max - t_min)

    # Normalized vertical layout in axes coordinates (0..1)
    y_bot = 0.13
    y_area_min = 0.46
    y_area_max = 0.78
    y_top_hdr = 0.90

    def temp_to_y(t_val: float) -> float:
        return y_area_min + ((t_val - t_min) / span) * (y_area_max - y_area_min)

    # RDML melt steps with derived melt_end_temp render as 2 linked columns (start -> end)
    n_cols = sum(2 if (s.melt and s.melt_end_temp is not None and s.temperature is not None and s.melt_end_temp > s.temperature) else 1 for s in all_steps)
    fig_w = max(11.5, min(14.5, 2.05 * n_cols))
    fig, ax = plt.subplots(figsize=(fig_w, 3.85))
    ax.set_xlim(0.0, float(n_cols))
    ax.set_ylim(0.0, 1.0)
    ax.axis("off")

    # Outer frame + top header / bottom footer bands
    ax.add_patch(patches.Rectangle((0.0, 0.0), float(n_cols), 1.0, facecolor="#FFFFFF", edgecolor=_FRAME_EDGE, linewidth=1.2, zorder=0))
    ax.plot([0.0, float(n_cols)], [y_top_hdr, y_top_hdr], color=_FRAME_EDGE, linewidth=1.0, zorder=5)
    ax.plot([0.0, float(n_cols)], [y_bot, y_bot], color=_FRAME_EDGE, linewidth=1.0, zorder=5)

    x_cur = 0.0
    # Visual starting temperature (slightly below first step if heating)
    first_t = next((s.temperature for s in all_steps if s.temperature is not None), 60.0)
    prev_y = max(y_bot + 0.05, temp_to_y(first_t) - 0.18)

    for s_idx, stage in enumerate(active_stages):
        stage_x0 = x_cur
        has_melt = any(st.melt for st in stage.steps)
        for st_idx, step in enumerate(stage.steps, start=1):
            x0, x1 = x_cur, x_cur + 1.0
            x_ramp_end = x0 + 0.44
            dur_txt = _fmt_hhmmss(step.duration_s)

            if step.gradient is not None:
                lo, hi = step.gradient
                y_lo, y_hi = temp_to_y(lo), temp_to_y(hi)
                # Fill base up to midpoint and highlight gradient band in amber
                ax.add_patch(patches.Rectangle((x0, y_bot), 1.0, y_lo - y_bot, facecolor=_BLUE_FILL, edgecolor="none", zorder=1))
                ax.add_patch(patches.Rectangle((x0, y_lo), 1.0, max(0.04, y_hi - y_lo), facecolor=_AMBER_FILL, edgecolor=_AMBER_EDGE, linewidth=1.2, zorder=2))
                ax.text(x0 + 0.5, (y_lo + y_hi) / 2.0, f"{lo:g}–{hi:g} °C\n(across rows)", ha="center", va="center", fontsize=8.0, fontweight="bold", color="#92400E", zorder=5)
                ax.text(x0 + 0.5, y_hi + 0.025, dur_txt, ha="center", va="bottom", fontsize=8.0, fontweight="bold", color=_TEXT_DARK, zorder=5)
                prev_y = (y_lo + y_hi) / 2.0
            elif step.melt and step.melt_end_temp is not None and step.temperature is not None and step.melt_end_temp > step.temperature:
                x_mid = x0 + 1.0
                x_end = x0 + 2.0
                x_ramp_end = x_mid + 0.44
                y_start = temp_to_y(step.temperature)
                y_finish = temp_to_y(step.melt_end_temp)
                # Column 1: start hold plateau (e.g., 58 °C, 00:00:05) with camera icon
                x_hold_end = x0 + 0.30
                poly1 = [(x0, y_bot), (x0, prev_y), (x_hold_end, y_start), (x_mid, y_start), (x_mid, y_bot)]
                ax.add_patch(patches.Polygon(poly1, closed=True, facecolor=_BLUE_FILL, edgecolor="none", zorder=1))
                ax.plot([x0, x_hold_end, x_mid], [prev_y, y_start, y_start], color=_BLUE_EDGE, linewidth=1.3, zorder=2)
                xp1 = (x_hold_end + x_mid) / 2.0
                ax.text(xp1, y_start + 0.032, f"{step.temperature:g} °C", ha="center", va="bottom", fontsize=9.0, fontweight="bold", color=_TEXT_DARK, zorder=5)
                ax.text(xp1, y_start - 0.030, dur_txt, ha="center", va="top", fontsize=8.5, fontweight="bold", color=_TEXT_DARK, zorder=5)
                if step.collects:
                    _draw_camera_icon(ax, xp1, y_start - 0.155, w=0.15, h=0.062)
                ax.text(x0 + 0.5, y_bot + 0.042, f"Step {st_idx}", ha="center", va="center", fontsize=8.5, fontweight="bold", color=_STEP_LBL, zorder=4)
                ax.plot([x_mid, x_mid], [y_bot, y_top_hdr], color=_DIV_STEP, linewidth=0.9, zorder=3)
                # Column 2: melt ramp up to end temp (derived from <mdp><tmp>)
                poly2 = [(x_mid, y_bot), (x_mid, y_start), (x_ramp_end, y_finish), (x_end, y_finish), (x_end, y_bot)]
                ax.add_patch(patches.Polygon(poly2, closed=True, facecolor=_BLUE_FILL, edgecolor="none", zorder=1))
                ax.plot([x_mid, x_ramp_end, x_end], [y_start, y_finish, y_finish], color=_BLUE_EDGE, linewidth=1.3, zorder=2)
                xp2 = (x_ramp_end + x_end) / 2.0
                ax.text(xp2, y_finish + 0.032, f"{step.melt_end_temp:g} °C", ha="center", va="bottom", fontsize=9.0, fontweight="bold", color=_TEXT_DARK, zorder=5)
                if step.temp_change is not None:
                    ax.text(xp2, y_finish - 0.030, f"+{step.temp_change:g} °C/step", ha="center", va="top", fontsize=8.0, fontweight="bold", color=_TEXT_DARK, zorder=5)
                    ax.text((x_mid + x_ramp_end) / 2.0, (y_start + y_finish) / 2.0 + 0.032, f"{step.temp_change:g} °C", ha="center", va="bottom", fontsize=7.8, fontweight="bold", color=_TEXT_DARK, zorder=5)
                elif step.ramp_rate is not None:
                    ax.text((x_mid + x_ramp_end) / 2.0, (y_start + y_finish) / 2.0 + 0.032, f"{step.ramp_rate:g} °C/s", ha="center", va="bottom", fontsize=8.0, fontweight="bold", color=_TEXT_DARK, zorder=5)
                if step.collects:
                    _draw_camera_icon(ax, (x_mid + x_ramp_end) / 2.0, (y_start + y_finish) / 2.0 - 0.058, w=0.15, h=0.062)
                ax.text(x_mid + 0.5, y_bot + 0.068, "Dissociation\n(from data)", ha="center", va="center", fontsize=8.0, fontweight="bold", color=_STEP_LBL, zorder=4)
                prev_y = y_finish
                x_cur = x_end
                continue
            elif step.temperature is not None:
                y_cur = temp_to_y(step.temperature)
                # Filled blue polygon from ramp start -> plateau -> bottom edge
                poly_pts = [
                    (x0, y_bot),
                    (x0, prev_y),
                    (x_ramp_end, y_cur),
                    (x1, y_cur),
                    (x1, y_bot),
                ]
                ax.add_patch(patches.Polygon(poly_pts, closed=True, facecolor=_BLUE_FILL, edgecolor="none", zorder=1))
                ax.plot([x0, x_ramp_end, x1], [prev_y, y_cur, y_cur], color=_BLUE_EDGE, linewidth=1.3, zorder=2)

                # Plateau temperature (above) & duration (below)
                x_plat_mid = (x_ramp_end + x1) / 2.0
                ax.text(x_plat_mid, y_cur + 0.032, f"{step.temperature:g} °C", ha="center", va="bottom", fontsize=9.0, fontweight="bold", color=_TEXT_DARK, zorder=5)
                ax.text(x_plat_mid, y_cur - 0.030, dur_txt, ha="center", va="top", fontsize=8.5, fontweight="bold", color=_TEXT_DARK, zorder=5)

                # Ramp rate above slope (only when actually recorded in protocol)
                if step.ramp_rate is not None:
                    rx = (x0 + x_ramp_end) / 2.0
                    ry = (prev_y + y_cur) / 2.0
                    ax.text(rx, ry + 0.032, f"{step.ramp_rate:g} °C/s", ha="center", va="bottom", fontsize=8.0, fontweight="bold", color=_TEXT_DARK, zorder=5)

                # Data collection camera badge (compact aspect-compensated size)
                if step.collects:
                    if step.melt:
                        _draw_camera_icon(ax, (x0 + x_ramp_end) / 2.0, (prev_y + y_cur) / 2.0 - 0.058, w=0.15, h=0.062)
                    else:
                        _draw_camera_icon(ax, x_plat_mid, y_cur - 0.155, w=0.15, h=0.062)

                prev_y = y_cur
            else:
                ax.add_patch(patches.Rectangle((x0, y_bot), 1.0, y_area_min - y_bot, facecolor=_BLUE_FILL, edgecolor="none", zorder=1))
                ax.text(x0 + 0.5, (y_area_min + y_area_max) / 2.0, f"n/a\n{dur_txt}", ha="center", va="center", fontsize=8.5, color=_TEXT_MUTED, zorder=5)

            # Subtle step label near bottom inside blue band
            step_lbl = f"Step {st_idx}\n(Dissociation)" if step.melt else f"Step {st_idx}"
            ax.text(x0 + 0.5, y_bot + (0.068 if step.melt else 0.042), step_lbl, ha="center", va="center", fontsize=8.5, fontweight="bold", color=_STEP_LBL, zorder=4)

            # Vertical divider inside stage
            if st_idx < len(stage.steps):
                ax.plot([x1, x1], [y_bot, y_top_hdr], color=_DIV_STEP, linewidth=0.9, zorder=3)
            x_cur = x1

        # Stage header title & vertical stage boundary
        ax.text((stage_x0 + x_cur) / 2.0, (y_top_hdr + 1.0) / 2.0, _stage_title(stage.name, has_melt=has_melt, is_cycling=stage.repeat > 1), ha="center", va="center", fontsize=10.5, fontweight="bold", color=_TEXT_DARK, zorder=5)
        if s_idx < len(active_stages) - 1:
            ax.plot([x_cur, x_cur], [0.0, 1.0], color=_DIV_STAGE, linewidth=1.2, zorder=4)

        # Bottom footer annotation (repeat count / Continuous melt)
        if stage.repeat > 1:
            ax.text((stage_x0 + x_cur) / 2.0, y_bot / 2.0, f"×{stage.repeat}", ha="center", va="center", fontsize=9.8, fontweight="bold", color=_TEXT_DARK, zorder=5)
        elif has_melt:
            mx = (stage_x0 + x_cur) / 2.0
            melt_lbl = "Stepped" if any(step.melt and step.temp_change for step in stage.steps) else "Continuous"
            ax.text(mx, y_bot / 2.0, melt_lbl, ha="center", va="center", fontsize=9.5, fontweight="bold", color=_ICON_BLUE, zorder=5)
            ax.plot([mx - 0.34, mx + 0.34], [y_bot / 2.0 - 0.022, y_bot / 2.0 - 0.022], color=_ICON_BLUE, linewidth=0.9, zorder=5)

    lid_lbl = f"Lid: {model.lid_temp_c} °C" if model.lid_temp_c else "Lid: not recorded"
    fig.text(0.5, 0.015, f"{lid_lbl}   |   Time axis is schematic (equal step widths)   |   Camera icon = fluorescence data collection", ha="center", va="bottom", fontsize=7.8, color=_TEXT_MUTED)
    fig.subplots_adjust(left=0.01, right=0.99, top=0.98, bottom=0.07)

    png_path = png_dir / f"{base_name} - PCR_Cycle.png"
    svg_path = svg_dir / f"{base_name} - PCR_Cycle.svg"
    fig.savefig(png_path, dpi=layout.cycle_diagram_dpi)
    fig.savefig(svg_path)
    plt.close(fig)
    return png_path
