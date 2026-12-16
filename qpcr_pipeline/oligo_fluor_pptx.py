"""Standardized 16:9 PowerPoint deck builder for oligo fluorescence acquisitions."""

from pathlib import Path
from typing import Any, Dict, List, Optional

import pandas as pd
from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.enum.text import MSO_ANCHOR, PP_ALIGN
from pptx.util import Inches, Pt

from qpcr_pipeline.io_utils import format_meta_value
from qpcr_pipeline.oligo_fluor_metrics import usable_mask
from qpcr_pipeline.pptx_helpers import (
    RGB_ALT_ROW,
    RGB_DARK,
    RGB_HDR,
    RGB_MUTED,
    RGB_NAVY,
    RGB_WHITE,
    _add_picture_fit,
    add_footer,
    add_title,
)


def _fmt_rfu(v: Any) -> str:
    if v is None or pd.isna(v):
        return "—"
    return f"{float(v):,.0f}"


def build_oligo_pptx(
    base_name: str,
    run_date: str,
    exp_title: str,
    operator: str,
    meta: Dict[str, Any],
    df_wells: pd.DataFrame,
    comp_df: pd.DataFrame,
    pptx_dir: Path,
    *,
    has_quencher: bool,
    has_n3: bool,
    n3_approx: bool = False,
    plot_paths: Dict[str, Optional[Path]],
    stage_plots: List[Dict[str, Any]],
    provenance_footer: str = "",
) -> Path:
    """Build 16:9 oligo fluorescence deck matching the reference template structure."""
    prs = Presentation()
    prs.slide_width, prs.slide_height = Inches(13.333333), Inches(7.5)
    layout = prs.slide_layouts[6]

    reads = meta.get("reads") or []
    n_assigned = int(df_wells.loc[df_wells["Assigned"], "Well"].nunique()) if not df_wells.empty else 0
    usable_ns = sorted({
        int(cnt)
        for cnt in df_wells[usable_mask(df_wells)].groupby(["Read_Index", "Target", "Sample_Name", "Dye"])["Well"].nunique()
    }) if not df_wells.empty else []
    if len(usable_ns) == 1:
        n_label = f"n = {usable_ns[0]}"
    elif len(usable_ns) > 1:
        n_label = f"n = {usable_ns[0]}–{usable_ns[-1]} (varies)"
    else:
        n_label = "n = 0"

    # Slide 1: Title Slide
    s1 = prs.slides.add_slide(layout)
    tb1 = s1.shapes.add_textbox(Inches(0.9), Inches(2.0), Inches(11.5), Inches(3.2))
    tf1 = tb1.text_frame; tf1.word_wrap = True
    p = tf1.paragraphs[0]
    stage_mode = "Multi-Stage" if len(reads) > 1 else "Single-Stage"
    p.text = f"{exp_title} — {stage_mode} Analysis"
    p.font.size = Pt(32); p.font.bold = True; p.font.color.rgb = RGB_NAVY
    p2 = tf1.add_paragraph()
    p2.text = "\nSingle-File Acquisition: " + " | ".join(r["label"] for r in reads)
    p2.font.size = Pt(15); p2.font.color.rgb = RGB_DARK
    p3 = tf1.add_paragraph()
    n_desc = f"Primary ({n_label})" + (" & Secondary (n = 3)" if has_n3 else "")
    p3.text = f"\nDate: {run_date or 'not recorded'} | {format_meta_value(meta.get('instrument'))} (SN {format_meta_value(meta.get('instrument_serial'))}) | {n_desc}"
    p3.font.size = Pt(13); p3.font.color.rgb = RGB_MUTED

    # Slide 2: Experimental Setup & Thermal Protocol
    slide_num = 2
    s2 = prs.slides.add_slide(layout)
    sub2 = f"{n_assigned} assigned wells, {format_meta_value(meta.get('sample_volume'), 'n/a')} uL, {' / '.join(meta.get('active_dyes') or [])}, {len(reads)} thermal collection point(s)"
    add_title(s2, "Experimental Setup & Single-File Thermal Protocol", sub2)
    add_footer(s2, slide_num, run_date, meta, operator)
    slide_num += 1

    setup_rows = [
        ("Source File", f"{base_name}.eds ({len(reads)} thermal read(s))"),
        ("Instrument & Plate", f"{format_meta_value(meta.get('instrument'))}, {format_meta_value(meta.get('plate_format'))}, SN {format_meta_value(meta.get('instrument_serial'))}, FW {format_meta_value(meta.get('firmware'))}"),
        ("Dyes / Passive Ref", f"{', '.join(meta.get('active_dyes') or [])} / {format_meta_value(meta.get('passive_reference'))}"),
        ("Thermal Stages", " -> ".join(r["label"] for r in reads)),
    ]
    for tgt in list(dict.fromkeys(df_wells[df_wells["Assigned"]]["Target"])):
        t_samples = list(dict.fromkeys(df_wells[df_wells["Assigned"] & (df_wells["Target"] == tgt)]["Sample_Name"]))
        setup_rows.append((f"{tgt} Group", ", ".join(t_samples)))

    stbl = s2.shapes.add_table(len(setup_rows) + 1, 2, Inches(0.55), Inches(1.20), Inches(12.23), Inches(min(5.5, 0.55 * (len(setup_rows) + 1)))).table
    stbl.columns[0].width = Inches(2.60); stbl.columns[1].width = Inches(9.63)
    for j, h in enumerate(["Parameter", "Details"]):
        c = stbl.cell(0, j); c.fill.solid(); c.fill.fore_color.rgb = RGB_HDR; c.vertical_anchor = MSO_ANCHOR.MIDDLE
        p = c.text_frame.paragraphs[0]; p.text = h; p.font.bold = True; p.font.size = Pt(11); p.font.color.rgb = RGB_WHITE
    for i, (k, v) in enumerate(setup_rows, start=1):
        bg = RGB_ALT_ROW if i % 2 == 1 else RGB_WHITE
        for j, tv in enumerate((k, v)):
            c = stbl.cell(i, j); c.fill.solid(); c.fill.fore_color.rgb = bg; c.vertical_anchor = MSO_ANCHOR.MIDDLE
            p = c.text_frame.paragraphs[0]; p.text = str(tv); p.font.size = Pt(10.5)
            p.font.bold = (j == 0); p.font.color.rgb = RGB_NAVY if j == 0 else RGB_DARK

    # Slide 3: Combined Primary Fluorescence
    if plot_paths.get("combined_primary") is not None:
        s3 = prs.slides.add_slide(layout)
        add_title(s3, f"Fluorescence Across Thermal Stages (Primary, {n_label})", "Mean +/- SD grouped by target")
        add_footer(s3, slide_num, run_date, meta, operator); slide_num += 1
        _add_picture_fit(s3, plot_paths["combined_primary"], 0.55, 1.22, 12.23, 5.58)

    # Slide 4: Conditional Quenching Chart
    if has_quencher and plot_paths.get("quenching") is not None:
        s4 = prs.slides.add_slide(layout)
        add_title(s4, f"Quenching Efficiency & Residual Signal ({n_label})", "Conditional quencher analysis vs Oligo baseline")
        add_footer(s4, slide_num, run_date, meta, operator); slide_num += 1
        _add_picture_fit(s4, plot_paths["quenching"], 0.55, 1.22, 12.23, 5.58)

    # Slide 5: Conditional Secondary n=3 Chart
    if has_n3 and plot_paths.get("combined_n3") is not None:
        s5 = prs.slides.add_slide(layout)
        n3_sub = (
            "Approximate 3 consistent replicates (combination search capped)"
            if n3_approx
            else "Best 3 consistent replicates minimizing max %CV"
        )
        add_title(s5, "Fluorescence Across Thermal Stages (Secondary, n = 3)", n3_sub)
        add_footer(s5, slide_num, run_date, meta, operator); slide_num += 1
        _add_picture_fit(s5, plot_paths["combined_n3"], 0.55, 1.22, 12.23, 5.58)

    # Slide 6+: Cross-Stage Comparison Summary Table (paginated)
    if not comp_df.empty:
        read_ids = [int(r["read_index"]) for r in reads]
        read_shorts = [str(r["short_label"]) for r in reads]
        cols = ["Target", "Dye", "Sample"] + [f"{rs} (F/F0)" for rs in read_shorts]
        if len(reads) >= 3:
            cols.append(f"{read_shorts[1]} vs {read_shorts[0]} (%)")
        if len(reads) >= 2:
            cols.extend(["Post vs Pre (%)", "p (Post vs Pre)"])

        _rows_per_slide = 10
        comp_chunks = [comp_df.iloc[i:i + _rows_per_slide] for i in range(0, len(comp_df), _rows_per_slide)]
        for p_idx, chunk_df in enumerate(comp_chunks):
            s6 = prs.slides.add_slide(layout)
            page_sfx = f" ({p_idx + 1}/{len(comp_chunks)})" if len(comp_chunks) > 1 else ""
            add_title(s6, f"Cross-Stage Comparison Summary (Primary, {n_label}){page_sfx}", "Mean fluorescence, F/F0 ratio, and % of pre-read")
            add_footer(s6, slide_num, run_date, meta, operator); slide_num += 1

            ctbl = s6.shapes.add_table(len(chunk_df) + 1, len(cols), Inches(0.45), Inches(1.22), Inches(12.43), Inches(min(5.5, 0.48 * (len(chunk_df) + 1)))).table
            for j, h in enumerate(cols):
                c = ctbl.cell(0, j); c.fill.solid(); c.fill.fore_color.rgb = RGB_HDR; c.vertical_anchor = MSO_ANCHOR.MIDDLE
                p = c.text_frame.paragraphs[0]; p.text = h; p.font.bold = True; p.font.size = Pt(9.5); p.font.color.rgb = RGB_WHITE
                p.alignment = PP_ALIGN.LEFT if j < 3 else PP_ALIGN.CENTER

            for i, (_, r) in enumerate(chunk_df.iterrows(), start=1):
                bg = RGB_ALT_ROW if i % 2 == 1 else RGB_WHITE
                row_vals = [str(r["Target"]), str(r.get("Dye") or ""), str(r.get("Condition") or r["Sample_Name"])]
                for ri in read_ids:
                    m_v = _fmt_rfu(r.get(f"r{ri}_Mean"))
                    rat_v = r.get(f"r{ri}_Ratio")
                    rat_s = f" ({float(rat_v):.2f}x)" if rat_v is not None and pd.notna(rat_v) else ""
                    row_vals.append(f"{m_v}{rat_s}")
                if len(reads) >= 3:
                    mv = r.get("Mid_vs_Pre_Pct")
                    row_vals.append("—" if pd.isna(mv) else f"{float(mv):.1f}%")
                if len(reads) >= 2:
                    pv = r.get("Post_vs_Pre_Pct")
                    row_vals.append("—" if pd.isna(pv) else f"{float(pv):.1f}%")
                    pval = r.get("p_Post_vs_Pre")
                    row_vals.append("—" if pd.isna(pval) else f"{float(pval):.4f}")
                for j, tv in enumerate(row_vals):
                    c = ctbl.cell(i, j); c.fill.solid(); c.fill.fore_color.rgb = bg; c.vertical_anchor = MSO_ANCHOR.MIDDLE
                    p = c.text_frame.paragraphs[0]; p.text = tv; p.font.size = Pt(9.5); p.font.color.rgb = RGB_DARK
                    p.alignment = PP_ALIGN.LEFT if j < 3 else PP_ALIGN.CENTER

    # Slide 7: Full-Plate QC Heatmap
    if plot_paths.get("heatmap") is not None:
        s7 = prs.slides.add_slide(layout)
        add_title(s7, f"Full-Plate {format_meta_value(meta.get('plate_format'))} QC Heatmap", f"{n_assigned} assigned wells; log10(RFU) signal matrix")
        add_footer(s7, slide_num, run_date, meta, operator); slide_num += 1
        _add_picture_fit(s7, plot_paths["heatmap"], 0.55, 1.22, 12.23, 5.58)

    # Addendum Slides: Per-stage Primary (left) vs Secondary n=3 (right)
    for sp in stage_plots:
        sa = prs.slides.add_slide(layout)
        sub_txt = f"Primary ({n_label}, left) vs Secondary (n = 3, right)" if sp.get("secondary") else f"Primary ({n_label})"
        add_title(sa, f"Addendum: {sp['label']}", sub_txt)
        add_footer(sa, slide_num, run_date, meta, operator); slide_num += 1
        if sp.get("secondary") is not None:
            _add_picture_fit(sa, sp["primary"], 0.45, 1.28, 6.10, 5.40)
            _add_picture_fit(sa, sp["secondary"], 6.78, 1.28, 6.10, 5.40)
        else:
            _add_picture_fit(sa, sp["primary"], 0.55, 1.22, 12.23, 5.58)

    if provenance_footer and len(prs.slides) > 0:
        prs.slides[-1].notes_slide.notes_text_frame.text = provenance_footer

    out_pptx = pptx_dir / f"{base_name}.pptx"
    prs.save(str(out_pptx))
    return out_pptx
