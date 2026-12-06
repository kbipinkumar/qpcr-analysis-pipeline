"""PowerPoint deck generation following qpcr-analysis standards."""

import logging
import zipfile
from pathlib import Path
from typing import Dict, List, Optional

import pandas as pd
from PIL import Image
from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.enum.shapes import MSO_SHAPE
from pptx.enum.text import PP_ALIGN, MSO_ANCHOR
from pptx.exc import PackageNotFoundError
from pptx.util import Inches, Pt

from qpcr_pipeline.io_utils import format_meta_value, format_temp_label, unique_temps_sorted
from qpcr_pipeline.plotting import plot_single_panel
from qpcr_pipeline.thresholds import DEFAULT_THRESHOLDS, QCThresholds

logger = logging.getLogger("qpcr_pipeline")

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


def build_pptx(
    base_name: str,
    run_date: str,
    exp_title: str,
    operator: str,
    meta: Dict,
    design_info: Dict,
    recipe_cols: List[str],
    recipe_rows: List[List[str]],
    total_vol: str,
    summary_df: pd.DataFrame,
    wells_df: pd.DataFrame,
    wells_raw: List[Dict],
    qc_flags: List[Dict],
    include_specificity: bool,
    color_map: Dict[str, str],
    png_dir: Path,
    svg_dir: Path,
    pptx_dir: Path,
    template_pptx: Optional[Path] = None,
    thresholds: QCThresholds = DEFAULT_THRESHOLDS,
    written_files: Optional[List[Path]] = None,
    provenance_footer: str = "",
) -> Path:
    """Build the standardized qPCR PowerPoint deck."""
    if template_pptx and template_pptx.exists():
        try:
            prs = Presentation(str(template_pptx))
            for sldId in list(prs.slides._sldIdLst):
                prs.part.drop_rel(sldId.rId)
                prs.slides._sldIdLst.remove(sldId)
            blank_candidates = [l for l in prs.slide_layouts if "blank" in l.name.lower()]
            layout = blank_candidates[0] if blank_candidates else prs.slide_layouts[0]
        except (PackageNotFoundError, zipfile.BadZipFile, KeyError, IndexError, OSError, ValueError) as exc:
            logger.warning("Could not load PowerPoint template '%s' (%s); using blank 16:9 deck.", template_pptx, exc)
            prs = Presentation()
            prs.slide_width, prs.slide_height = Inches(13.333333), Inches(7.5)
            layout = prs.slide_layouts[6]
    else:
        prs = Presentation()
        prs.slide_width, prs.slide_height = Inches(13.333333), Inches(7.5)
        layout = prs.slide_layouts[6]

    wells_lookup = {w["Well"]: w for w in wells_raw}
    samples = list(dict.fromkeys(wells_df["Template"]))
    oligos = list(dict.fromkeys(wells_df["Oligo_Combination"]))

    def add_footer(slide, page_num: int):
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

    def add_title(slide, title_text: str, subtitle_text: str = ""):
        tb = slide.shapes.add_textbox(Inches(0.55), Inches(0.28), Inches(12.2), Inches(0.75))
        tf = tb.text_frame; tf.word_wrap = True
        p = tf.paragraphs[0]
        p.text = title_text; p.font.size = Pt(22); p.font.bold = True; p.font.color.rgb = RGB_NAVY
        if subtitle_text:
            p2 = tf.add_paragraph()
            p2.text = subtitle_text; p2.font.size = Pt(12); p2.font.color.rgb = RGB_MUTED

    def add_card_header(slide, left, top, width, title):
        hdr = slide.shapes.add_shape(MSO_SHAPE.RECTANGLE, left, top, width, Inches(0.36))
        hdr.fill.solid(); hdr.fill.fore_color.rgb = RGB_HDR; hdr.line.fill.background()
        tf = hdr.text_frame; tf.vertical_anchor = MSO_ANCHOR.MIDDLE
        p = tf.paragraphs[0]
        p.text = "  " + title; p.font.size = Pt(11.5); p.font.bold = True; p.font.color.rgb = RGB_WHITE

    def add_pill(slide, left, top, width, height, fill_rgb, text):
        shape = slide.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, left, top, width, height)
        shape.adjustments[0] = 0.2
        shape.fill.solid(); shape.fill.fore_color.rgb = fill_rgb; shape.line.fill.background()
        tf = shape.text_frame; tf.vertical_anchor = MSO_ANCHOR.MIDDLE
        p = tf.paragraphs[0]
        p.text = text; p.alignment = PP_ALIGN.CENTER; p.font.size = Pt(11.5); p.font.bold = True; p.font.color.rgb = RGB_WHITE

    # Slide 1: Title Slide (<Experiment Title> main title, <Date> sub-header, no footer)
    s1 = prs.slides.add_slide(layout)
    tb1 = s1.shapes.add_textbox(Inches(0.9), Inches(2.2), Inches(11.5), Inches(2.6))
    tf1 = tb1.text_frame; tf1.word_wrap = True
    p = tf1.paragraphs[0]
    p.text = exp_title; p.font.size = Pt(34); p.font.bold = True; p.font.color.rgb = RGB_NAVY
    p2 = tf1.add_paragraph()
    p2.text = f"\n{run_date}   |   Gradient qPCR Analysis" if run_date else "\nqPCR Analysis"
    p2.font.size = Pt(18); p2.font.color.rgb = RGB_DARK
    p3 = tf1.add_paragraph()
    inst_short = format_meta_value(meta.get("instrument")).split(",")[0]
    p3.text = f"\nInstrument: {inst_short}   |   Samples: {', '.join(samples)}   |   Operator: {format_meta_value(operator)}"
    p3.font.size = Pt(13); p3.font.color.rgb = RGB_MUTED

    slide_num = 2

    # Slide 2: Experiment Setup & Run Metadata (2-column cards + key finding banner)
    s2 = prs.slides.add_slide(layout)
    add_title(s2, "Experiment Setup & Run Metadata", f"{format_meta_value(meta.get('plate_format'))} ({len(wells_df)} reactions populated)")
    add_footer(s2, slide_num)
    slide_num += 1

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

    add_card_header(s2, Inches(6.65), Inches(1.18), Inches(6.13), "Oligo Combinations & Gradient Mapping")
    row_map = meta.get("row_temp_map", {})
    map_str = ", ".join(f"{r}={t:g}°C" for r, t in sorted(row_map.items())) if row_map else "Standard"
    otbl = s2.shapes.add_table(2, 2, Inches(6.65), Inches(1.56), Inches(6.13), Inches(1.30)).table
    otbl.columns[0].width = Inches(2.50); otbl.columns[1].width = Inches(3.63)
    for j, h in enumerate(["Oligo Combinations", "Row → Temperature Mapping"]):
        c = otbl.cell(0, j); c.fill.solid(); c.fill.fore_color.rgb = RGBColor(0xE0, 0xEC, 0xF4); c.vertical_anchor = MSO_ANCHOR.MIDDLE
        p = c.text_frame.paragraphs[0]; p.text = h; p.font.bold = True; p.font.size = Pt(10); p.font.color.rgb = RGB_NAVY
    for j, val in enumerate([", ".join(oligos), map_str]):
        c = otbl.cell(1, j); c.fill.solid(); c.fill.fore_color.rgb = RGB_WHITE; c.vertical_anchor = MSO_ANCHOR.MIDDLE
        p = c.text_frame.paragraphs[0]; p.text = val; p.font.size = Pt(10); p.font.color.rgb = RGB_DARK

    add_card_header(s2, Inches(6.65), Inches(3.05), Inches(6.13), "Thermal & Detection Settings")
    ttbl = s2.shapes.add_table(4, 2, Inches(6.65), Inches(3.43), Inches(6.13), Inches(2.28)).table
    ttbl.columns[0].width = Inches(2.05); ttbl.columns[1].width = Inches(4.08)
    lid_val = format_meta_value(meta.get("lid_temp_c"), "")
    lid_str = f"Lid {lid_val} °C" if lid_val else "Lid not recorded"
    cq_m_val = format_meta_value(meta.get("cq_method"))
    if meta.get("cq_source") is not None:
        cq_m_val = f"{cq_m_val} (source: {meta['cq_source']})"
    for i, (st, val) in enumerate([
        ("Protocol", format_meta_value(meta.get("thermal_protocol"))),
        ("Lid / Gradient", f"{lid_str} | Gradient {format_meta_value(meta.get('gradient_range'), 'n/a')}"),
        ("Baseline Method", format_meta_value(meta.get("bg_method"))),
        ("Cq Method", cq_m_val),
    ]):
        bg = RGB_ALT_ROW if i % 2 == 0 else RGB_WHITE
        for j, tv in enumerate((st, val)):
            c = ttbl.cell(i, j); c.fill.solid(); c.fill.fore_color.rgb = bg; c.vertical_anchor = MSO_ANCHOR.MIDDLE
            p = c.text_frame.paragraphs[0]; p.text = str(tv); p.font.size = Pt(9.5)
            p.font.bold = (j == 0); p.font.color.rgb = RGB_NAVY if j == 0 else RGB_DARK

    n_amp = int(wells_df["Amplified"].sum())
    banner = s2.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, Inches(0.55), Inches(5.92), Inches(12.23), Inches(0.88))
    banner.adjustments[0] = 0.08; banner.fill.solid(); banner.fill.fore_color.rgb = AMBER_BG
    banner.line.color.rgb = RGBColor(0xD9, 0x77, 0x06); banner.line.width = Pt(1.2)
    btf = banner.text_frame; btf.word_wrap = True; btf.vertical_anchor = MSO_ANCHOR.MIDDLE
    bp = btf.paragraphs[0]
    r1 = bp.add_run(); r1.text = "Run Summary: "; r1.font.bold = True; r1.font.size = Pt(12); r1.font.color.rgb = RGBColor(0xB4, 0x53, 0x09)
    r2 = bp.add_run(); r2.text = f"{n_amp}/{len(wells_df)} wells amplified across {len(oligos)} oligo combinations and {len(samples)} samples; {len(qc_flags)}/{len(summary_df)} conditions flagged for replicate variation (see final QC slide)."
    r2.font.size = Pt(11.5); r2.font.color.rgb = RGB_DARK

    # Slide 3: PCR Reaction Setup Recipe (when available)
    if recipe_cols and recipe_rows:
        s3 = prs.slides.add_slide(layout)
        vol_txt = f" ({total_vol} µL total reaction)" if total_vol else ""
        add_title(s3, "PCR Reaction Setup Recipe", f"Per-reaction volumes (µL){vol_txt}")
        add_footer(s3, slide_num)
        slide_num += 1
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

    # Summary Table Slides (10 rows per slide)
    scols = ["Oligo", "Temp", "Template", "Amp %", "Cq (Mean ± SD)", "Melt Curve Analysis"]
    sw = [Inches(1.65), Inches(0.75), Inches(1.25), Inches(0.80), Inches(2.05), Inches(5.90)]
    if include_specificity:
        scols.append("Specificity Assessment")
        sw = [Inches(1.45), Inches(0.70), Inches(1.10), Inches(0.75), Inches(1.85), Inches(3.55), Inches(3.00)]

    chunk_size = 10
    chunks = [summary_df.iloc[i:i + chunk_size] for i in range(0, len(summary_df), chunk_size)]
    for c_idx, chunk in enumerate(chunks):
        s = prs.slides.add_slide(layout)
        add_title(s, f"Summary of qPCR Results ({c_idx+1}/{len(chunks)})", "Technical replicate summary")
        add_footer(s, slide_num)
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
            if include_specificity:
                vals.append(r["Specificity_Assessment"])
            for j, val in enumerate(vals):
                c = tbl.cell(i, j); c.vertical_anchor = MSO_ANCHOR.MIDDLE
                p = c.text_frame.paragraphs[0]; p.text = str(val); p.font.size = Pt(8.5); p.font.color.rgb = RGB_DARK

    # Overview Chart Slide
    s_ov = prs.slides.add_slide(layout)
    add_title(s_ov, "Cq Comparison Across Oligo Combinations & Temperatures", f"Undetermined plotted at {thresholds.undetermined_cq:.1f}")
    add_footer(s_ov, slide_num)
    slide_num += 1
    _add_picture_fit(s_ov, png_dir / f"{base_name} - Cq_Comparison.png", 0.55, 1.22, 12.23, 5.58)

    # Individual Target + Temperature Slides
    tcols = ["Well", "Fluor", "Target", "Content", "Sample", "Cq", "Melt Temperature"]
    tw = [Inches(0.95), Inches(0.95), Inches(2.05), Inches(1.35), Inches(1.95), Inches(1.45), Inches(2.10)]
    for oligo in oligos:
        sub_o = wells_df[wells_df["Oligo_Combination"] == oligo]
        for temp in unique_temps_sorted(sub_o["Annealing_Temp_C"]):
            sub_t = (sub_o[sub_o["Annealing_Temp_C"].isna()] if pd.isna(temp) else sub_o[sub_o["Annealing_Temp_C"] == temp]).copy()
            sub_t = sub_t.sort_values(["Template", "Column"])
            row_ch = sub_t["Row"].iloc[0]

            amp_png, melt_png = plot_single_panel(oligo, temp, row_ch, sub_t, wells_lookup, png_dir, svg_dir, base_name, color_map)
            if written_files is not None:
                written_files.extend([
                    amp_png,
                    svg_dir / f"{amp_png.stem}.svg",
                    melt_png,
                    svg_dir / f"{melt_png.stem}.svg",
                ])

            s = prs.slides.add_slide(layout)
            t_hdr = "n/a" if pd.isna(temp) else f"{int(temp) if float(temp).is_integer() else temp}.0 °C"
            tb_t = s.shapes.add_textbox(Inches(0.55), Inches(0.28), Inches(11.5), Inches(0.55))
            p_t = tb_t.text_frame.paragraphs[0]
            p_t.text = f"{oligo} - {t_hdr} (Row {row_ch})"; p_t.font.size = Pt(24); p_t.font.bold = True; p_t.font.color.rgb = RGBColor(0x11, 0x11, 0x11)

            s.shapes.add_picture(str(amp_png), Inches(0.55), Inches(0.92), width=Inches(5.05))
            s.shapes.add_picture(str(melt_png), Inches(5.75), Inches(0.92), width=Inches(5.05))

            for s_idx, tmpl in enumerate(list(dict.fromkeys(sub_t["Template"]))):
                add_pill(s, Inches(11.10), Inches(1.45 + s_idx * 0.58), Inches(1.65), Inches(0.45), _hex_to_rgb(color_map[tmpl]), tmpl)

            tbl = s.shapes.add_table(len(sub_t) + 1, len(tcols), Inches(0.55), Inches(4.42), sum(tw), Inches(2.35)).table
            for j, w in enumerate(tw):
                tbl.columns[j].width = w
            for j, h in enumerate(tcols):
                c = tbl.cell(0, j); c.fill.solid(); c.fill.fore_color.rgb = RGB_HDR; c.vertical_anchor = MSO_ANCHOR.MIDDLE
                p = c.text_frame.paragraphs[0]; p.text = h; p.font.bold = True; p.font.size = Pt(10); p.font.color.rgb = RGB_WHITE
                p.alignment = PP_ALIGN.RIGHT if j >= 5 else PP_ALIGN.CENTER
            for i, (_, r) in enumerate(sub_t.iterrows(), start=1):
                w_pad = f"{r['Row']}{int(r['Column']):02d}"
                cq_str = "N/A" if pd.isna(r["Cq"]) else f"{r['Cq']:.2f}"
                tm_str = "N/A" if pd.isna(r["Tm_C"]) else f"{float(r['Tm_C']):.2f}"
                fluor_val = r.get("Fluor")
                fluor_str = str(fluor_val).strip() if fluor_val is not None and not pd.isna(fluor_val) and str(fluor_val).strip() else "n/a"
                for j, val in enumerate([w_pad, fluor_str, r["Oligo_Combination"], "Unkn", r["Template"], cq_str, tm_str]):
                    c = tbl.cell(i, j); c.fill.solid(); c.fill.fore_color.rgb = RGB_ALT_ROW if i % 2 == 0 else RGB_WHITE
                    c.vertical_anchor = MSO_ANCHOR.MIDDLE
                    p = c.text_frame.paragraphs[0]; p.text = val; p.font.size = Pt(9.5); p.font.color.rgb = RGB_DARK
                    p.alignment = PP_ALIGN.RIGHT if j >= 5 else PP_ALIGN.CENTER
            add_footer(s, slide_num)
            slide_num += 1

    # Final Slide: QC & Diagnostics
    s_qc = prs.slides.add_slide(layout)
    add_title(s_qc, "QC & Diagnostics — Replicate Variation Callouts", f"{n_amp}/{len(wells_df)} wells amplified | {len(qc_flags)}/{len(summary_df)} conditions flagged")
    add_footer(s_qc, slide_num)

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

    if provenance_footer and s_qc.notes_slide.notes_text_frame is not None:
        s_qc.notes_slide.notes_text_frame.text = provenance_footer

    out_pptx = pptx_dir / f"{base_name}.pptx"
    prs.save(str(out_pptx))
    return out_pptx
