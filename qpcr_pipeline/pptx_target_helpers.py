"""Helpers for target/temperature overview and per-sample detail PPTX slides."""

import math
from typing import Dict, List, Optional

import pandas as pd
from pptx.enum.text import MSO_ANCHOR, PP_ALIGN
from pptx.util import Inches, Pt

from qpcr_pipeline.control_roles import NTC_LABEL, ROLE_NTC, ROLE_STANDARD
from qpcr_pipeline.pptx_helpers import (
    RGB_ALT_ROW,
    RGB_DARK,
    RGB_HDR,
    RGB_WHITE,
    _hex_to_rgb,
    add_pill,
)

_ROLE_LABELS = {
    ROLE_STANDARD: "Standard",
    "positive": "Positive",
    "sample": "Sample",
    "unknown": "Unknown",
    ROLE_NTC: NTC_LABEL,
}


def _role_rank(role: Optional[str]) -> int:
    r = (role or "").strip().lower()
    if r == ROLE_STANDARD:
        return 0
    if r == "positive":
        return 1
    if r in ("sample", "unknown", ""):
        return 2
    if r == ROLE_NTC:
        return 3
    return 2


def ordered_templates(
    templates: List[str],
    role_map: Optional[Dict[str, str]] = None,
) -> List[str]:
    """Order templates by role group (Standard -> Positive -> Sample -> NTC)."""
    if not role_map:
        return list(templates)
    return sorted(templates, key=lambda t: _role_rank(role_map.get(t)))


def compute_dynamic_pill_width(
    templates: List[str],
    font_pt: float = 10.0,
    pad_pt: float = 6.0,
    min_in: float = 0.78,
    max_in: float = 1.65,
) -> float:
    """Compute a uniform pill width from the longest template label with tight horizontal padding."""
    max_len = max((len(str(t)) for t in templates), default=4)
    est_in = (max_len * font_pt * 0.56 + pad_pt * 2.0) / 72.0
    return max(min_in, min(max_in, est_in))


def add_overview_pills(
    slide,
    templates: List[str],
    color_map: Dict[str, str],
    right_edge_in: float = 12.91,
) -> float:
    """Place right-side legend pills sized to the longest label; compact to 2 cols above y=4.15\" when >4.

    Returns the left x-coordinate (inches) occupied by the pill block.
    """
    if len(templates) <= 4:
        font_pt = 10.0
        pill_w = compute_dynamic_pill_width(templates, font_pt=font_pt, pad_pt=6.0, min_in=0.88, max_in=1.55)
        x_in = right_edge_in - pill_w
        for s_idx, tmpl in enumerate(templates):
            add_pill(
                slide,
                Inches(x_in),
                Inches(1.50 + s_idx * 0.56),
                Inches(pill_w),
                Inches(0.40),
                _hex_to_rgb(color_map[tmpl]),
                tmpl,
            )
            shape = slide.shapes[-1]
            shape.text_frame.margin_left = Pt(4)
            shape.text_frame.margin_right = Pt(4)
            shape.text_frame.paragraphs[0].font.size = Pt(font_pt)
        return x_in

    top_in = 1.08
    max_h_in = 3.04  # keeps bottom <= 4.12"
    nrows = math.ceil(len(templates) / 2)
    step_y = min(0.46, max_h_in / max(1, nrows))
    pill_h = min(0.36, max(0.24, step_y - 0.06))
    font_pt = 8.0 if any(len(str(t)) > 10 for t in templates) else 8.6
    pill_w = compute_dynamic_pill_width(templates, font_pt=font_pt, pad_pt=5.0, min_in=0.76, max_in=1.08)
    gap_x = 0.08
    x0 = right_edge_in - (2 * pill_w + gap_x)
    for s_idx, tmpl in enumerate(templates):
        col = s_idx // nrows
        row = s_idx % nrows
        x_in = x0 + col * (pill_w + gap_x)
        y_in = top_in + row * step_y
        add_pill(
            slide,
            Inches(x_in),
            Inches(y_in),
            Inches(pill_w),
            Inches(pill_h),
            _hex_to_rgb(color_map[tmpl]),
            tmpl,
        )
        shape = slide.shapes[-1]
        shape.text_frame.margin_left = Pt(4)
        shape.text_frame.margin_right = Pt(4)
        shape.text_frame.paragraphs[0].font.size = Pt(font_pt)
    return x0


def add_concise_sample_table(
    slide,
    summary_rows: pd.DataFrame,
    role_map: Optional[Dict[str, str]] = None,
    left: float = 0.55,
    top: float = 4.30,
    max_height: float = 2.55,
) -> None:
    """Render concise per-sample/standard summary table (no replicate clipping)."""
    headers = ["Sample", "Role", "Amp (n/N)", "Mean Cq ± SD", "%CV", "Melt Peak (Tm °C)"]
    widths = [Inches(2.35), Inches(1.45), Inches(1.30), Inches(2.15), Inches(1.10), Inches(3.88)]
    n_rows = len(summary_rows)
    row_h = min(0.36, max_height / max(1, n_rows + 1))
    tbl = slide.shapes.add_table(
        n_rows + 1, len(headers), Inches(left), Inches(top), sum(widths), Inches(row_h * (n_rows + 1))
    ).table
    for j, w in enumerate(widths):
        tbl.columns[j].width = w
    for j, h in enumerate(headers):
        c = tbl.cell(0, j)
        c.fill.solid()
        c.fill.fore_color.rgb = RGB_HDR
        c.vertical_anchor = MSO_ANCHOR.MIDDLE
        p = c.text_frame.paragraphs[0]
        p.text = h
        p.font.bold = True
        p.font.size = Pt(9.5)
        p.font.color.rgb = RGB_WHITE
        p.alignment = PP_ALIGN.CENTER

    font_pt = 8.5 if n_rows > 7 else 9.5
    for i, (_, r) in enumerate(summary_rows.iterrows(), start=1):
        tmpl = str(r["Template"])
        raw_role = (role_map or {}).get(tmpl, "")
        role_str = _ROLE_LABELS.get(raw_role, raw_role.title() if raw_role else "Sample")
        amp_str = str(r.get("Replicates_Amplified") or "n/a")
        if pd.isna(r["Mean_Cq"]):
            cq_str = "N/A"
            cv_str = "n/a"
        elif pd.isna(r["SD_Cq"]):
            cq_str = f"{float(r['Mean_Cq']):.2f} (SD n/a)"
            cv_str = "n/a"
        else:
            mean_cq = float(r["Mean_Cq"])
            sd_cq = float(r["SD_Cq"])
            cq_str = f"{mean_cq:.2f} ± {sd_cq:.2f}"
            cv_str = f"{100.0 * sd_cq / mean_cq:.1f}%" if mean_cq > 0 else "n/a"
        if amp_str.startswith("0/"):
            melt_str = "No amplicon peak"
        elif pd.isna(r["Mean_Tm_C"]):
            melt_str = "n/a"
        elif pd.isna(r["SD_Tm_C"]):
            melt_str = f"{float(r['Mean_Tm_C']):.2f} °C"
        else:
            melt_str = f"{float(r['Mean_Tm_C']):.2f} ± {float(r['SD_Tm_C']):.2f} °C"

        for j, val in enumerate([tmpl, role_str, amp_str, cq_str, cv_str, melt_str]):
            c = tbl.cell(i, j)
            c.fill.solid()
            c.fill.fore_color.rgb = RGB_ALT_ROW if i % 2 == 0 else RGB_WHITE
            c.vertical_anchor = MSO_ANCHOR.MIDDLE
            p = c.text_frame.paragraphs[0]
            p.text = val
            p.font.size = Pt(font_pt)
            p.font.color.rgb = RGB_DARK
            p.alignment = PP_ALIGN.CENTER if j in (1, 2, 4) else PP_ALIGN.LEFT if j in (0, 5) else PP_ALIGN.RIGHT


def add_replicate_table(
    slide,
    sub_t: pd.DataFrame,
    left: float = 0.55,
    top: float = 4.42,
    height: float = 2.35,
) -> None:
    """Render the well-wise replicate table for one target/temperature or sample."""
    tcols = ["Well", "Fluor", "Target", "Content", "Sample", "Cq", "Melt Temperature"]
    tw = [Inches(0.95), Inches(0.95), Inches(2.05), Inches(1.35), Inches(1.95), Inches(1.45), Inches(2.10)]
    tbl_h = min(height, max(0.75, 0.36 * (len(sub_t) + 1))) if len(sub_t) <= 6 else height
    tbl = slide.shapes.add_table(
        len(sub_t) + 1, len(tcols), Inches(left), Inches(top), sum(tw), Inches(tbl_h)
    ).table
    for j, w in enumerate(tw):
        tbl.columns[j].width = w
    for j, h in enumerate(tcols):
        c = tbl.cell(0, j)
        c.fill.solid()
        c.fill.fore_color.rgb = RGB_HDR
        c.vertical_anchor = MSO_ANCHOR.MIDDLE
        p = c.text_frame.paragraphs[0]
        p.text = h
        p.font.bold = True
        p.font.size = Pt(10)
        p.font.color.rgb = RGB_WHITE
        p.alignment = PP_ALIGN.RIGHT if j >= 5 else PP_ALIGN.CENTER
    for i, (_, r) in enumerate(sub_t.iterrows(), start=1):
        w_pad = f"{r['Row']}{int(r['Column']):02d}"
        cq_str = "N/A" if pd.isna(r["Cq"]) else f"{r['Cq']:.2f}"
        tm_str = "N/A" if pd.isna(r["Tm_C"]) else f"{float(r['Tm_C']):.2f}"
        fluor_val = r.get("Fluor")
        fluor_str = str(fluor_val).strip() if fluor_val is not None and not pd.isna(fluor_val) and str(fluor_val).strip() else "n/a"
        task_v = r.get("Task")
        stype_v = r.get("Sample_Type")
        if task_v is not None and not pd.isna(task_v) and str(task_v).strip():
            content_str = str(task_v).strip()
        elif stype_v is not None and not pd.isna(stype_v) and str(stype_v).strip():
            content_str = str(stype_v).strip()
        else:
            content_str = "n/a"
        for j, val in enumerate([w_pad, fluor_str, r["Oligo_Combination"], content_str, r["Template"], cq_str, tm_str]):
            c = tbl.cell(i, j)
            c.fill.solid()
            c.fill.fore_color.rgb = RGB_ALT_ROW if i % 2 == 0 else RGB_WHITE
            c.vertical_anchor = MSO_ANCHOR.MIDDLE
            p = c.text_frame.paragraphs[0]
            p.text = val
            p.font.size = Pt(9.5)
            p.font.color.rgb = RGB_DARK
            p.alignment = PP_ALIGN.RIGHT if j >= 5 else PP_ALIGN.CENTER
