"""Helper builders and styling constants for PowerPoint deck generation."""

from pathlib import Path
from typing import Dict, List, Optional

import pandas as pd
from PIL import Image
from pptx.dml.color import RGBColor
from pptx.enum.shapes import MSO_SHAPE
from pptx.enum.text import MSO_ANCHOR, PP_ALIGN
from pptx.util import Inches, Pt

from qpcr_pipeline.io_utils import format_meta_value, format_temp_label
from qpcr_pipeline.thresholds import QCThresholds

RGB_HDR = RGBColor(0x0B, 0x4F, 0x6C)
RGB_NAVY = RGBColor(0x1B, 0x36, 0x5D)
RGB_DARK = RGBColor(0x22, 0x22, 0x22)
RGB_MUTED = RGBColor(0x66, 0x66, 0x66)
RGB_ALT_ROW = RGBColor(0xF4, 0xF7, 0xF9)
RGB_WHITE = RGBColor(0xFF, 0xFF, 0xFF)
AMBER_BG = RGBColor(0xFF, 0xF8, 0xE1)
RED_BG = RGBColor(0xFF, 0xEB, 0xEE)


def _hex_to_rgb(hx: str) -> RGBColor:
    hx = hx.lstrip("#")
    return RGBColor(int(hx[0:2], 16), int(hx[2:4], 16), int(hx[4:6], 16))


def _add_picture_fit(slide, img_path: Path, left: float, top: float, max_w: float, max_h: float):
    """Add picture scaled to fit within (max_w, max_h) inches, centered horizontally."""
    with Image.open(img_path) as im:
        px_w, px_h = im.size
    aspect = px_w / max(1, px_h)
    w, h = max_w, max_w / aspect
    if h > max_h:
        h = max_h
        w = max_h * aspect
    x = left + (max_w - w) / 2.0
    slide.shapes.add_picture(str(img_path), Inches(x), Inches(top), width=Inches(w), height=Inches(h))


def add_footer(slide, page_num: int, run_date: str, meta: Dict, operator: str) -> None:
    tb_l = slide.shapes.add_textbox(Inches(0.55), Inches(7.05), Inches(3.0), Inches(0.3))
    p_l = tb_l.text_frame.paragraphs[0]
    p_l.text = run_date or format_meta_value(meta.get("date_made"), "")[:10] or "not recorded"
    p_l.font.size = Pt(9.5); p_l.font.color.rgb = RGB_MUTED

    tb_c = slide.shapes.add_textbox(Inches(3.5), Inches(7.05), Inches(6.3), Inches(0.3))
    p_c = tb_c.text_frame.paragraphs[0]
    p_c.text = f"Operator: {format_meta_value(operator)}"
    p_c.font.size = Pt(9.5); p_c.font.color.rgb = RGB_MUTED; p_c.alignment = PP_ALIGN.CENTER

    tb_r = slide.shapes.add_textbox(Inches(11.8), Inches(7.05), Inches(1.0), Inches(0.3))
    p_r = tb_r.text_frame.paragraphs[0]
    p_r.text = str(page_num)
    p_r.font.size = Pt(9.5); p_r.font.color.rgb = RGB_MUTED; p_r.alignment = PP_ALIGN.RIGHT


def add_title(slide, title_text: str, subtitle_text: str = "") -> None:
    tb = slide.shapes.add_textbox(Inches(0.55), Inches(0.28), Inches(12.2), Inches(0.75))
    tf = tb.text_frame; tf.word_wrap = True
    p = tf.paragraphs[0]
    p.text = title_text; p.font.size = Pt(22); p.font.bold = True; p.font.color.rgb = RGB_NAVY
    if subtitle_text:
        p2 = tf.add_paragraph()
        p2.text = subtitle_text; p2.font.size = Pt(12); p2.font.color.rgb = RGB_MUTED


def add_card_header(slide, left, top, width, title: str) -> None:
    hdr = slide.shapes.add_shape(MSO_SHAPE.RECTANGLE, left, top, width, Inches(0.36))
    hdr.fill.solid(); hdr.fill.fore_color.rgb = RGB_HDR; hdr.line.fill.background()
    tf = hdr.text_frame; tf.vertical_anchor = MSO_ANCHOR.MIDDLE
    p = tf.paragraphs[0]
    p.text = "  " + title; p.font.size = Pt(11.5); p.font.bold = True; p.font.color.rgb = RGB_WHITE


def add_pill(slide, left, top, width, height, fill_rgb: RGBColor, text: str) -> None:
    shape = slide.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, left, top, width, height)
    shape.adjustments[0] = 0.2
    shape.fill.solid(); shape.fill.fore_color.rgb = fill_rgb; shape.line.fill.background()
    tf = shape.text_frame; tf.vertical_anchor = MSO_ANCHOR.MIDDLE
    p = tf.paragraphs[0]
    p.text = text; p.alignment = PP_ALIGN.CENTER; p.font.size = Pt(11.5); p.font.bold = True; p.font.color.rgb = RGB_WHITE


def build_metadata_slide(
    prs, layout, slide_num: int, run_date: str, operator: str, meta: Dict, design_info: Dict,
    samples: List[str], oligos: List[str], wells_df: pd.DataFrame, summary_df: pd.DataFrame, qc_flags: List[Dict],
) -> int:
    s2 = prs.slides.add_slide(layout)
    add_title(s2, "Experiment Setup & Run Metadata", f"{format_meta_value(meta.get('plate_format'))} ({len(wells_df)} reactions populated)")
    add_footer(s2, slide_num, run_date, meta, operator)

    add_card_header(s2, Inches(0.55), Inches(1.18), Inches(5.85), "Run & Assay Metadata")
    meta_rows = [
        ("Objective", design_info.get("objective") or "qPCR specificity & gradient optimization"),
        ("Operator", format_meta_value(operator)),
        ("Instrument", format_meta_value(meta.get("instrument"))[:65]),
        ("Plate Layout", f"{format_meta_value(meta.get('plate_format'))}; {len(wells_df)} wells populated"),
        ("Master Mix", design_info.get("master_mix") or "Per setup recipe"),
        ("Templates", design_info.get("template_input") or ", ".join(samples)),
        ("Software", format_meta_value(meta.get("software"))[:55]),
    ]
    mtbl = s2.shapes.add_table(len(meta_rows), 2, Inches(0.55), Inches(1.56), Inches(5.85), Inches(4.15)).table
    mtbl.columns[0].width = Inches(1.55); mtbl.columns[1].width = Inches(4.30)
    for i, (k, v) in enumerate(meta_rows):
        bg = RGB_ALT_ROW if i % 2 == 0 else RGB_WHITE
        for j, tv in enumerate((k, v)):
            c = mtbl.cell(i, j); c.fill.solid(); c.fill.fore_color.rgb = bg; c.vertical_anchor = MSO_ANCHOR.MIDDLE
            p = c.text_frame.paragraphs[0]; p.text = str(tv); p.font.size = Pt(10)
            p.font.bold = (j == 0); p.font.color.rgb = RGB_NAVY if j == 0 else RGB_DARK

    add_card_header(s2, Inches(6.65), Inches(1.18), Inches(6.13), "Oligo Combinations & Temperature")
    row_map = meta.get("row_temp_map", {})
    is_multi_temp = False
    if row_map and len(row_map) > 1:
        is_multi_temp = True
        map_str = "\n".join(f"{idx}. Row {r} — {t:g} °C" for idx, (r, t) in enumerate(sorted(row_map.items()), start=1))
    elif row_map:
        r_only, t_only = next(iter(row_map.items()))
        map_str = f"{t_only:g} °C (Row {r_only})"
    else:
        u_temps = sorted(float(t) for t in wells_df["Annealing_Temp_C"].dropna().unique())
        if len(u_temps) > 1:
            is_multi_temp = True
            t_lines = []
            for idx, t_val in enumerate(u_temps, start=1):
                rows_for_t = sorted({str(rv) for rv in wells_df.loc[wells_df["Annealing_Temp_C"] == t_val, "Row"].dropna()})
                row_lbl = f"Row {'/'.join(rows_for_t)} — " if rows_for_t else ""
                t_lines.append(f"{idx}. {row_lbl}{t_val:g} °C")
            map_str = "\n".join(t_lines)
        else:
            map_str = f"{u_temps[0]:g} °C" if u_temps else "n/a"
    temp_hdr = "Temperature (gradient)" if is_multi_temp else "Temperature"

    oligo_lines = [f"{idx}. {name}" for idx, name in enumerate(oligos, start=1)]
    use_two_col = len(oligo_lines) > 16
    if use_two_col:
        mid = (len(oligo_lines) + 1) // 2
        left_oligos = "\n".join(oligo_lines[:mid])
        right_oligos = "\n".join(oligo_lines[mid:])
        otbl = s2.shapes.add_table(3, 2, Inches(6.65), Inches(1.56), Inches(6.13), Inches(4.15)).table
        otbl.columns[0].width = Inches(3.07); otbl.columns[1].width = Inches(3.06)
        otbl.rows[0].height = Inches(0.36)
        otbl.rows[1].height = Inches(3.37)
        otbl.rows[2].height = Inches(0.42)
        for j, h in enumerate(["Oligo Combinations (1–{})".format(mid), "Oligo Combinations ({}–{})".format(mid + 1, len(oligo_lines))]):
            c = otbl.cell(0, j); c.fill.solid(); c.fill.fore_color.rgb = RGBColor(0xE0, 0xEC, 0xF4); c.vertical_anchor = MSO_ANCHOR.MIDDLE
            p = c.text_frame.paragraphs[0]; p.text = h; p.font.bold = True; p.font.size = Pt(9.0); p.font.color.rgb = RGB_NAVY
        for j, val in enumerate([left_oligos, right_oligos]):
            c = otbl.cell(1, j); c.fill.solid(); c.fill.fore_color.rgb = RGB_WHITE; c.vertical_anchor = MSO_ANCHOR.TOP
            p = c.text_frame.paragraphs[0]; p.text = val; p.font.size = Pt(8.5); p.font.color.rgb = RGB_DARK
        otbl.cell(2, 0).merge(otbl.cell(2, 1))
        mc = otbl.cell(2, 0); mc.fill.solid(); mc.fill.fore_color.rgb = RGB_ALT_ROW; mc.vertical_anchor = MSO_ANCHOR.MIDDLE
        mp = mc.text_frame.paragraphs[0]; mp.text = f"{temp_hdr}: {map_str.replace(chr(10), ' | ')}"; mp.font.size = Pt(8.5); mp.font.color.rgb = RGB_NAVY; mp.font.bold = True
    else:
        oligo_text = "\n".join(oligo_lines) if oligo_lines else "n/a"
        oligo_font_pt = 9.0 if len(oligo_lines) > 10 else (9.5 if len(oligo_lines) > 4 else 10.0)
        otbl = s2.shapes.add_table(2, 2, Inches(6.65), Inches(1.56), Inches(6.13), Inches(4.15)).table
        otbl.columns[0].width = Inches(3.85); otbl.columns[1].width = Inches(2.28)
        otbl.rows[0].height = Inches(0.36)
        otbl.rows[1].height = Inches(3.79)
        for j, h in enumerate(["Oligo Combinations", temp_hdr]):
            c = otbl.cell(0, j); c.fill.solid(); c.fill.fore_color.rgb = RGBColor(0xE0, 0xEC, 0xF4); c.vertical_anchor = MSO_ANCHOR.MIDDLE
            p = c.text_frame.paragraphs[0]; p.text = h; p.font.bold = True; p.font.size = Pt(9.5); p.font.color.rgb = RGB_NAVY
        for j, val in enumerate([oligo_text, map_str]):
            c = otbl.cell(1, j); c.fill.solid(); c.fill.fore_color.rgb = RGB_WHITE
            c.vertical_anchor = MSO_ANCHOR.TOP
            p = c.text_frame.paragraphs[0]; p.text = val; p.font.size = Pt(oligo_font_pt); p.font.color.rgb = RGB_DARK

    n_amp = int(wells_df["Amplified"].sum())
    banner = s2.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, Inches(0.55), Inches(5.92), Inches(12.23), Inches(0.88))
    banner.adjustments[0] = 0.08; banner.fill.solid(); banner.fill.fore_color.rgb = AMBER_BG
    banner.line.color.rgb = RGBColor(0xD9, 0x77, 0x06); banner.line.width = Pt(1.2)
    btf = banner.text_frame; btf.word_wrap = True; btf.vertical_anchor = MSO_ANCHOR.MIDDLE
    bp = btf.paragraphs[0]
    r1 = bp.add_run(); r1.text = "Run Summary: "; r1.font.bold = True; r1.font.size = Pt(12); r1.font.color.rgb = RGBColor(0xB4, 0x53, 0x09)
    r2 = bp.add_run(); r2.text = f"{n_amp}/{len(wells_df)} wells amplified across {len(oligos)} oligo combinations and {len(samples)} samples; {len(qc_flags)}/{len(summary_df)} conditions flagged for replicate variation (see final QC slide)."
    r2.font.size = Pt(11.5); r2.font.color.rgb = RGB_DARK
    return slide_num + 1


def build_thermal_settings_slide(
    prs, layout, slide_num: int, run_date: str, meta: Dict, operator: str,
    cycle_diagram_png: Optional[Path] = None,
    wells_df: Optional[pd.DataFrame] = None,
) -> int:
    """Build Slide 3 combining Thermal & Detection Settings with the schematic PCR cycle diagram."""
    s = prs.slides.add_slide(layout)
    subtitle = "Schematic PCR cycle diagram & run detection settings" if cycle_diagram_png else "Thermal protocol & detection settings"
    add_title(s, "Thermal Protocol & Detection Settings", subtitle)
    add_footer(s, slide_num, run_date, meta, operator)

    lid_val = format_meta_value(meta.get("lid_temp_c"), "")
    lid_str = f"Lid {lid_val} °C" if lid_val else "Lid not recorded"
    u_temps = sorted(float(t) for t in wells_df["Annealing_Temp_C"].dropna().unique()) if (wells_df is not None and "Annealing_Temp_C" in wells_df.columns) else []
    grad_raw = meta.get("gradient_range")
    if len(u_temps) > 1 or (grad_raw is not None and str(grad_raw).strip() not in ("", "n/a")):
        temp_row_label = "Lid / Gradient"
        temp_row_val = f"{lid_str} | Gradient {format_meta_value(grad_raw, f'{u_temps[0]:g}–{u_temps[-1]:g} °C' if len(u_temps) > 1 else 'n/a')}"
    elif len(u_temps) == 1:
        temp_row_label = "Lid / Annealing"
        temp_row_val = f"{lid_str} | Annealing {u_temps[0]:g} °C"
    else:
        temp_row_label = "Lid Temp"
        temp_row_val = lid_str
    cq_m_val = format_meta_value(meta.get("cq_method"))
    if meta.get("cq_source") is not None:
        cq_m_val = f"{cq_m_val} (source: {meta['cq_source']})"
    rows_data = [
        ("Protocol", format_meta_value(meta.get("thermal_protocol"))),
        (temp_row_label, temp_row_val),
        ("Baseline Method", format_meta_value(meta.get("bg_method"))),
        ("Cq Method", cq_m_val),
    ]

    if cycle_diagram_png is not None and cycle_diagram_png.exists():
        _add_picture_fit(s, cycle_diagram_png, 0.55, 1.06, 12.23, 3.68)
        add_card_header(s, Inches(0.55), Inches(4.86), Inches(12.23), "Thermal & Detection Settings")
        ttbl = s.shapes.add_table(4, 2, Inches(0.55), Inches(5.22), Inches(12.23), Inches(1.56)).table
        ttbl.columns[0].width = Inches(2.55); ttbl.columns[1].width = Inches(9.68)
    else:
        add_card_header(s, Inches(0.55), Inches(1.40), Inches(12.23), "Thermal & Detection Settings")
        ttbl = s.shapes.add_table(4, 2, Inches(0.55), Inches(1.78), Inches(12.23), Inches(2.40)).table
        ttbl.columns[0].width = Inches(2.85); ttbl.columns[1].width = Inches(9.38)

    for i, (st, val) in enumerate(rows_data):
        bg = RGB_ALT_ROW if i % 2 == 0 else RGB_WHITE
        for j, tv in enumerate((st, val)):
            c = ttbl.cell(i, j); c.fill.solid(); c.fill.fore_color.rgb = bg; c.vertical_anchor = MSO_ANCHOR.MIDDLE
            p = c.text_frame.paragraphs[0]; p.text = str(tv); p.font.size = Pt(10.0)
            p.font.bold = (j == 0); p.font.color.rgb = RGB_NAVY if j == 0 else RGB_DARK
    return slide_num + 1


def build_recipe_slide(
    prs, layout, slide_num: int, run_date: str, meta: Dict, operator: str,
    recipe_cols: List[str], recipe_rows: List[List[str]], total_vol: str,
) -> int:
    s3 = prs.slides.add_slide(layout)
    vol_txt = f" ({total_vol} µL total reaction)" if total_vol else ""
    add_title(s3, "PCR Reaction Setup Recipe", f"Per-reaction volumes (µL){vol_txt}")
    add_footer(s3, slide_num, run_date, meta, operator)
    n_c = len(recipe_cols)
    w_comp = Inches(4.4)
    w_mix = Inches((12.4 - 4.4) / max(1, n_c - 1))
    rw = [w_comp] + [w_mix] * (n_c - 1)
    rtbl = s3.shapes.add_table(len(recipe_rows) + 1, n_c, Inches(0.45), Inches(1.12), sum(rw), Inches(5.7)).table
    for j, w in enumerate(rw):
        rtbl.columns[j].width = w
    for j, h in enumerate(recipe_cols):
        c = rtbl.cell(0, j); c.fill.solid(); c.fill.fore_color.rgb = RGB_HDR; c.vertical_anchor = MSO_ANCHOR.MIDDLE
        p = c.text_frame.paragraphs[0]; p.text = h; p.font.bold = True; p.font.size = Pt(9.5); p.font.color.rgb = RGB_WHITE
        p.alignment = PP_ALIGN.LEFT if j == 0 else PP_ALIGN.CENTER
    for i, rvals in enumerate(recipe_rows, start=1):
        is_tot = (i == len(recipe_rows))
        for j, val in enumerate(rvals):
            c = rtbl.cell(i, j); c.fill.solid()
            c.fill.fore_color.rgb = RGBColor(0xE0, 0xEC, 0xF4) if is_tot else (RGB_ALT_ROW if i % 2 == 0 else RGB_WHITE)
            c.vertical_anchor = MSO_ANCHOR.MIDDLE
            p = c.text_frame.paragraphs[0]; p.text = val; p.font.size = Pt(8.5)
            p.font.bold = is_tot or (j == 0); p.font.color.rgb = RGB_NAVY if is_tot else RGB_DARK
            p.alignment = PP_ALIGN.LEFT if j == 0 else PP_ALIGN.CENTER
    return slide_num + 1


def _build_conc_lookup(wells_df: Optional[pd.DataFrame]) -> Dict:
    """Map (Oligo_Combination, temp_key, Template) -> formatted concentration string or 'Mixed'."""
    if wells_df is None or wells_df.empty or "Concentration" not in wells_df.columns:
        return {}
    omitted = (
        wells_df["Vendor_Omitted"].fillna(False).astype(bool)
        if "Vendor_Omitted" in wells_df.columns
        else pd.Series(False, index=wells_df.index)
    )
    active = wells_df.loc[~omitted]
    if active.empty or not active["Concentration"].notna().any():
        return {}
    seen: Dict = {}
    for _, r in active.iterrows():
        conc = r.get("Concentration")
        if pd.isna(conc):
            continue
        t_val = r.get("Annealing_Temp_C")
        t_key = None if pd.isna(t_val) else float(t_val)
        key = (r["Oligo_Combination"], t_key, r["Template"])
        unit = r.get("Conc_Unit")
        seen.setdefault(key, set()).add((conc, None if pd.isna(unit) else unit))

    lookup = {}
    for key, pairs in seen.items():
        if len(pairs) == 1:
            conc, unit = next(iter(pairs))
            u_str = str(unit).strip() if unit is not None else ""
            lookup[key] = f"{float(conc):.3g} {u_str}" if u_str else f"{float(conc):.3g}"
        else:
            lookup[key] = "Mixed"
    return lookup


def build_summary_slides(
    prs, layout, slide_num: int, run_date: str, meta: Dict, operator: str,
    summary_df: pd.DataFrame, include_specificity: bool,
    wells_df: Optional[pd.DataFrame] = None,
    *,
    quant_active: bool = False,
) -> int:
    has_cls = "Target_Classification" in summary_df.columns
    conc_lookup = _build_conc_lookup(wells_df) if quant_active else {}
    has_conc = bool(quant_active and conc_lookup)
    scols = ["Oligo", "Temp", "Template", "Amp %", "Cq (Mean ± SD)", "Melt Curve Analysis"]
    sw = [Inches(1.65), Inches(0.75), Inches(1.25), Inches(0.80), Inches(2.05), Inches(5.90)]
    if include_specificity and has_cls:
        scols.extend(["Specificity Assessment", "Classification"])
        sw = [Inches(1.30), Inches(0.65), Inches(1.00), Inches(0.70), Inches(1.70), Inches(2.90), Inches(2.35), Inches(1.80)]
    elif include_specificity:
        scols.append("Specificity Assessment")
        sw = [Inches(1.45), Inches(0.70), Inches(1.10), Inches(0.75), Inches(1.85), Inches(3.55), Inches(3.00)]
    elif has_cls:
        scols.append("Classification")
        sw = [Inches(1.45), Inches(0.70), Inches(1.10), Inches(0.75), Inches(1.85), Inches(4.55), Inches(2.00)]

    if has_conc:
        scols.insert(3, "Concentration")
        sw[5] = Inches(sw[5].inches - 1.10)
        sw.insert(3, Inches(1.10))

    chunk_size = 10
    chunks = [summary_df.iloc[i:i + chunk_size] for i in range(0, len(summary_df), chunk_size)]
    for c_idx, chunk in enumerate(chunks):
        s = prs.slides.add_slide(layout)
        add_title(s, f"Summary of qPCR Results ({c_idx+1}/{len(chunks)})", "Technical replicate summary")
        add_footer(s, slide_num, run_date, meta, operator)
        slide_num += 1
        tbl = s.shapes.add_table(len(chunk) + 1, len(scols), Inches(0.45), Inches(1.18), sum(sw), Inches(5.5)).table
        for j, w in enumerate(sw):
            tbl.columns[j].width = w
        for j, h in enumerate(scols):
            c = tbl.cell(0, j); c.fill.solid(); c.fill.fore_color.rgb = RGB_HDR; c.vertical_anchor = MSO_ANCHOR.MIDDLE
            p = c.text_frame.paragraphs[0]; p.text = h; p.font.bold = True; p.font.size = Pt(9.5); p.font.color.rgb = RGB_WHITE
        for i, (_, r) in enumerate(chunk.iterrows(), start=1):
            sd_str = "n/a" if pd.isna(r["SD_Cq"]) else f"{r['SD_Cq']:.2f}"
            cq_str = "Undetermined" if pd.isna(r["Mean_Cq"]) else f"{r['Mean_Cq']:.2f} ± {sd_str}"
            vals = [r["Oligo_Combination"], format_temp_label(r["Annealing_Temp_C"]), r["Template"], f"{r['Amp_Pct']:.0f}%", cq_str, r["Melt_Curve_Analysis"]]
            if has_conc:
                t_k = None if pd.isna(r["Annealing_Temp_C"]) else float(r["Annealing_Temp_C"])
                vals.insert(3, conc_lookup.get((r["Oligo_Combination"], t_k, r["Template"]), "—"))
            if include_specificity:
                vals.append(r["Specificity_Assessment"])
            if has_cls:
                vals.append(r["Target_Classification"])
            for j, val in enumerate(vals):
                c = tbl.cell(i, j); c.vertical_anchor = MSO_ANCHOR.MIDDLE
                p = c.text_frame.paragraphs[0]; p.text = str(val); p.font.size = Pt(8.5); p.font.color.rgb = RGB_DARK
    return slide_num


def build_qc_slide(
    prs, layout, slide_num: int, run_date: str, meta: Dict, operator: str,
    wells_df: pd.DataFrame, summary_df: pd.DataFrame, qc_flags: List[Dict],
    thresholds: QCThresholds, provenance_footer: str,
    crossval_summary: Optional[Dict] = None,
) -> None:
    n_amp = int(wells_df["Amplified"].sum())
    s_qc = prs.slides.add_slide(layout)
    add_title(s_qc, "QC & Diagnostics — Replicate Variation Callouts", f"{n_amp}/{len(wells_df)} wells amplified | {len(qc_flags)}/{len(summary_df)} conditions flagged")
    add_footer(s_qc, slide_num, run_date, meta, operator)

    if qc_flags:
        show_flags = qc_flags[:14]
        qcols = ["Oligo", "Temp", "Template", f"QC Callout (SD_Cq >= {thresholds.cq_sd_flag:.1f}, CV >= {thresholds.cq_cv_flag_pct:g}%, or Tm SD > {thresholds.tm_sd_flag_c:.1f} °C)"]
        qw = [Inches(1.85), Inches(0.85), Inches(1.35), Inches(8.35)]
        qtbl = s_qc.shapes.add_table(len(show_flags) + 1, 4, Inches(0.45), Inches(1.15), sum(qw), Inches(5.65)).table
        for j, w in enumerate(qw):
            qtbl.columns[j].width = w
        for j, h in enumerate(qcols):
            c = qtbl.cell(0, j); c.fill.solid(); c.fill.fore_color.rgb = RGB_HDR; c.vertical_anchor = MSO_ANCHOR.MIDDLE
            p = c.text_frame.paragraphs[0]; p.text = h; p.font.bold = True; p.font.size = Pt(9.5); p.font.color.rgb = RGB_WHITE
        for i, q in enumerate(show_flags, start=1):
            t_disp = "—" if q["Temp"] in (None, "—") else f"{q['Temp']} °C"
            for j, val in enumerate([q["Oligo"], t_disp, q["Template"], q["Flag"]]):
                c = qtbl.cell(i, j); c.fill.solid(); c.fill.fore_color.rgb = AMBER_BG if j == 3 else (RGB_ALT_ROW if i % 2 == 0 else RGB_WHITE)
                c.vertical_anchor = MSO_ANCHOR.MIDDLE
                p = c.text_frame.paragraphs[0]; p.text = str(val); p.font.size = Pt(8.0); p.font.color.rgb = RGB_DARK
    else:
        tb_ok = s_qc.shapes.add_textbox(Inches(0.6), Inches(1.5), Inches(12.0), Inches(1.0))
        p_ok = tb_ok.text_frame.paragraphs[0]
        p_ok.text = "All technical replicate sets passed QC without wide Cq spread or Tm shifts."
        p_ok.font.size = Pt(14); p_ok.font.color.rgb = RGB_DARK

    if "Target_Classification" in summary_df.columns:
        cls_summary = " | ".join(f"{lbl}: {int(cnt)}" for lbl, cnt in summary_df["Target_Classification"].value_counts().items())
        tb_cls = s_qc.shapes.add_textbox(Inches(0.45), Inches(6.62), Inches(12.4), Inches(0.35))
        p_cls = tb_cls.text_frame.paragraphs[0]
        p_cls.text = f"Classification counts — {cls_summary}"
        p_cls.font.size = Pt(9.5); p_cls.font.bold = True; p_cls.font.color.rgb = RGB_NAVY

    if crossval_summary:
        dcq_m = "n/a" if crossval_summary["max_abs_dcq"] is None else f"{crossval_summary['max_abs_dcq']:.4f}"
        tb_cv = s_qc.shapes.add_textbox(Inches(0.45), Inches(6.28), Inches(12.4), Inches(0.32))
        p_cv = tb_cv.text_frame.paragraphs[0]
        p_cv.text = (
            f"RDML Cross-Validation: {crossval_summary['verdict']} | "
            f"max |ΔCq|={dcq_m} (n={crossval_summary['both_cq_count']}) | "
            f"discordant={len(crossval_summary['discordant_wells'])}, mismatches={len(crossval_summary['label_mismatch_wells'])}"
        )
        p_cv.font.size = Pt(9.0); p_cv.font.bold = True; p_cv.font.color.rgb = RGB_HDR

    if provenance_footer and s_qc.notes_slide.notes_text_frame is not None:
        s_qc.notes_slide.notes_text_frame.text = provenance_footer


def build_figure_slides(
    prs, layout, slide_num: int, run_date: str, meta: Dict, operator: str,
    title: str, subtitle: str, png_paths: List[Path],
) -> int:
    for idx, p in enumerate(png_paths, start=1):
        s = prs.slides.add_slide(layout)
        t_txt = f"{title} ({idx}/{len(png_paths)})" if len(png_paths) > 1 else title
        add_title(s, t_txt, subtitle)
        add_footer(s, slide_num, run_date, meta, operator)
        slide_num += 1
        _add_picture_fit(s, p, 0.55, 1.22, 12.23, 5.58)
    return slide_num
