"""Schematic PCR cycle diagram plotter (--cycle-diagram)."""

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


def plot_cycle_diagram(
    model: ProtocolModel,
    png_dir: Path,
    svg_dir: Path,
    base_name: str,
    *,
    layout: LayoutParams = DEFAULT_LAYOUT_PARAMS,
    warnings_out: Optional[List[str]] = None,
) -> Optional[Path]:
    """Render schematic PCR cycle diagram to PNG and SVG. Returns PNG path or None."""
    all_steps = [st for stage in model.stages for st in stage.steps]
    if not all_steps:
        msg = "No thermal cycling steps found; skipping --cycle-diagram."
        logger.warning(msg)
        if warnings_out is not None:
            warnings_out.append(msg)
        return None

    fig, ax = plt.subplots(figsize=(12.5, 4.8))
    x_cur = 0.0
    prev_temp: Optional[float] = None
    temps_seen = [s.temperature for s in all_steps if s.temperature is not None]
    for s in all_steps:
        if s.gradient is not None:
            temps_seen.extend([s.gradient[0], s.gradient[1]])
    y_min = min(temps_seen) - 10.0 if temps_seen else 30.0
    y_max = max(temps_seen) + 12.0 if temps_seen else 105.0

    for stage in model.stages:
        if not stage.steps:
            continue
        stage_x0 = x_cur
        for step in stage.steps:
            x0, x1 = x_cur, x_cur + 1.0
            dur_txt = f"{step.duration_s:g}s" if step.duration_s is not None else "n/a"

            if step.gradient is not None:
                lo, hi = step.gradient
                rect = patches.Rectangle((x0, lo), 1.0, max(1.0, hi - lo), facecolor="#FDE68A", edgecolor="#D97706", alpha=0.65)
                ax.add_patch(rect)
                ax.text(x0 + 0.5, (lo + hi) / 2.0, f"{lo:g}–{hi:g} °C\n(across rows)\n{dur_txt}", ha="center", va="center", fontsize=8, fontweight="bold", color="#92400E")
                prev_temp = (lo + hi) / 2.0
            elif step.melt and step.temperature is not None:
                t_start = prev_temp if prev_temp is not None else step.temperature
                ax.plot([x0, x1], [t_start, step.temperature], color="#DC2626", lw=2.5)
                rate_txt = f"{step.ramp_rate:g} °C/s" if step.ramp_rate is not None else "rate n/a"
                ax.text(x0 + 0.5, (t_start + step.temperature) / 2.0 + 3.0, f"Melt\n{rate_txt}", ha="center", va="bottom", fontsize=8, color="#991B1B")
                if step.collects:
                    ax.plot(x1, step.temperature, marker="*", markersize=9, color="#DC2626")
                prev_temp = step.temperature
            elif step.temperature is not None:
                t_val = step.temperature
                if prev_temp is not None:
                    ax.plot([x0, x0], [prev_temp, t_val], color="#0B4F6C", lw=1.8, linestyle="--")
                ax.plot([x0, x1], [t_val, t_val], color="#0B4F6C", lw=3.0)
                ax.text(x0 + 0.5, t_val + 2.0, f"{t_val:g}°C\n{dur_txt}", ha="center", va="bottom", fontsize=8, color="#1B365D")
                if step.collects:
                    ax.plot(x0 + 0.5, t_val, marker="o", markersize=7, color="#00897B")
                    ax.text(x0 + 0.5, t_val - 3.5, "Collect", ha="center", va="top", fontsize=7, color="#00695C")
                prev_temp = t_val
            else:
                ax.text(x0 + 0.5, (y_min + y_max) / 2.0, f"n/a\n{dur_txt}", ha="center", va="center", fontsize=8, color="#666666")
            x_cur = x1

        if stage.repeat > 1:
            bracket_y = y_max - 4.0
            ax.plot([stage_x0 + 0.05, stage_x0 + 0.05, x_cur - 0.05, x_cur - 0.05],
                    [bracket_y - 2.0, bracket_y, bracket_y, bracket_y - 2.0], color="#334155", lw=1.5)
            ax.text((stage_x0 + x_cur) / 2.0, bracket_y + 1.0, f"{stage.name} ×{stage.repeat}", ha="center", va="bottom", fontsize=9, fontweight="bold", color="#1E293B")

    lid_lbl = f"Lid: {model.lid_temp_c} °C" if model.lid_temp_c else "Lid: n/a"
    ax.set_xlim(-0.2, x_cur + 0.2)
    ax.set_ylim(y_min, y_max + 6.0)
    ax.set_ylabel("Temperature (°C)")
    ax.set_xticks([])
    ax.set_xlabel("Time axis is schematic (equal step widths)", fontsize=9, color="#475569")
    ax.set_title(f"Thermal Cycling Protocol ({lid_lbl})", fontsize=12, fontweight="bold")
    fig.tight_layout()

    png_path = png_dir / f"{base_name} - PCR_Cycle.png"
    svg_path = svg_dir / f"{base_name} - PCR_Cycle.svg"
    fig.savefig(png_path, dpi=layout.cycle_diagram_dpi)
    fig.savefig(svg_path)
    plt.close(fig)
    return png_path
