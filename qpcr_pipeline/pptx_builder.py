"""PowerPoint deck generation following qpcr-analysis standards."""

import logging
import zipfile
from pathlib import Path
from typing import Dict, List, Optional

import pandas as pd
from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.enum.text import MSO_ANCHOR, PP_ALIGN
from pptx.exc import PackageNotFoundError
from pptx.util import Inches, Pt

from qpcr_pipeline.io_utils import format_meta_value, unique_temps_sorted
from qpcr_pipeline.plotting import plot_single_panel
from qpcr_pipeline.quant_sections import build_quant_slides
from qpcr_pipeline.pptx_helpers import (
    AMBER_BG,
    RED_BG,
    RGB_ALT_ROW,
    RGB_DARK,
    RGB_HDR,
    RGB_MUTED,
    RGB_NAVY,
    RGB_WHITE,
    _add_picture_fit,
    _hex_to_rgb,
    add_footer,
    add_pill,
    add_title,
    build_figure_slides,
    build_metadata_slide,
    build_qc_slide,
    build_recipe_slide,
    build_summary_slides,
)
from qpcr_pipeline.thresholds import DEFAULT_THRESHOLDS, QCThresholds

logger = logging.getLogger("qpcr_pipeline")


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
    control_chart_pngs: Optional[List[Path]] = None,
    cycle_diagram_png: Optional[Path] = None,
    crossval_summary: Optional[Dict] = None,
    curve_df: Optional[pd.DataFrame] = None,
    lod_df: Optional[pd.DataFrame] = None,
    quant_pngs: Optional[List[Path]] = None,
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

    # Slide 1: Title Slide (<Experiment Title> main title, <Date> sub-header, no footer)
    s1 = prs.slides.add_slide(layout)
    tb1 = s1.shapes.add_textbox(Inches(0.9), Inches(2.2), Inches(11.5), Inches(2.6))
    tf1 = tb1.text_frame; tf1.word_wrap = True
    p = tf1.paragraphs[0]
    p.text = exp_title; p.font.size = Pt(34); p.font.bold = True; p.font.color.rgb = RGB_NAVY
    p2 = tf1.add_paragraph()
    is_gradient = summary_df["Annealing_Temp_C"].dropna().nunique() > 1
    subtitle_label = "Gradient qPCR Analysis" if is_gradient else "qPCR Analysis"
    p2.text = f"\n{run_date}   |   {subtitle_label}" if run_date else f"\n{subtitle_label}"
    p2.font.size = Pt(18); p2.font.color.rgb = RGB_DARK
    p3 = tf1.add_paragraph()
    inst_short = format_meta_value(meta.get("instrument")).split(",")[0]
    p3.text = f"\nInstrument: {inst_short}   |   Samples: {', '.join(samples)}   |   Operator: {format_meta_value(operator)}"
    p3.font.size = Pt(13); p3.font.color.rgb = RGB_MUTED

    slide_num = build_metadata_slide(
        prs, layout, 2, run_date, operator, meta, design_info, samples, oligos, wells_df, summary_df, qc_flags,
    )
    if cycle_diagram_png is not None:
        slide_num = build_figure_slides(
            prs, layout, slide_num, run_date, meta, operator,
            "Thermal Protocol", "Schematic PCR cycle diagram (equal step widths)",
            [cycle_diagram_png],
        )
    if recipe_cols and recipe_rows:
        slide_num = build_recipe_slide(prs, layout, slide_num, run_date, meta, operator, recipe_cols, recipe_rows, total_vol)
    slide_num = build_summary_slides(prs, layout, slide_num, run_date, meta, operator, summary_df, include_specificity)

    # Overview Chart Slide
    s_ov = prs.slides.add_slide(layout)
    add_title(s_ov, "Cq Comparison Across Oligo Combinations & Temperatures", f"Undetermined plotted at {thresholds.undetermined_cq:.1f}")
    add_footer(s_ov, slide_num, run_date, meta, operator)
    slide_num += 1
    _add_picture_fit(s_ov, png_dir / f"{base_name} - Cq_Comparison.png", 0.55, 1.22, 12.23, 5.58)

    if control_chart_pngs:
        slide_num = build_figure_slides(
            prs, layout, slide_num, run_date, meta, operator,
            "Positive vs. Negative Control Summary",
            f"Positive control mean Cq (ND at {thresholds.undetermined_cq:.1f}) and NTC amplification rate",
            control_chart_pngs,
        )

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
                task_v = r.get("Task")
                stype_v = r.get("Sample_Type")
                if task_v is not None and not pd.isna(task_v) and str(task_v).strip():
                    content_str = str(task_v).strip()
                elif stype_v is not None and not pd.isna(stype_v) and str(stype_v).strip():
                    content_str = str(stype_v).strip()
                else:
                    content_str = "n/a"
                for j, val in enumerate([w_pad, fluor_str, r["Oligo_Combination"], content_str, r["Template"], cq_str, tm_str]):
                    c = tbl.cell(i, j); c.fill.solid(); c.fill.fore_color.rgb = RGB_ALT_ROW if i % 2 == 0 else RGB_WHITE
                    c.vertical_anchor = MSO_ANCHOR.MIDDLE
                    p = c.text_frame.paragraphs[0]; p.text = val; p.font.size = Pt(9.5); p.font.color.rgb = RGB_DARK
                    p.alignment = PP_ALIGN.RIGHT if j >= 5 else PP_ALIGN.CENTER
            add_footer(s, slide_num, run_date, meta, operator)
            slide_num += 1

    slide_num = build_quant_slides(prs, layout, slide_num, run_date, meta, operator, curve_df, lod_df, quant_pngs or [])
    build_qc_slide(prs, layout, slide_num, run_date, meta, operator, wells_df, summary_df, qc_flags, thresholds, provenance_footer, crossval_summary=crossval_summary)

    out_pptx = pptx_dir / f"{base_name}.pptx"
    prs.save(str(out_pptx))
    return out_pptx
