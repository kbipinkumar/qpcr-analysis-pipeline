"""Markdown, LaTeX, and PowerPoint section helpers for standard-curve and LoB/LoD/LoQ outputs."""

from pathlib import Path
from typing import Dict, List

import pandas as pd
from pptx.util import Inches, Pt

from qpcr_pipeline.pptx_helpers import (
    RGB_ALT_ROW,
    RGB_DARK,
    RGB_HDR,
    RGB_WHITE,
    add_footer,
    add_title,
    build_figure_slides,
)
from qpcr_pipeline.report_sections import tex_escape
from pptx.enum.text import MSO_ANCHOR, PP_ALIGN


def _fmt_num(val, fmt: str = ".3g") -> str:
    if val is None or pd.isna(val):
        return "N/A"
    return f"{float(val):{fmt}}"


def format_quant_md(
    curve_df: pd.DataFrame,
    lod_df: pd.DataFrame,
    quant_pngs: List[Path],
) -> List[str]:
    """Return Markdown lines for Standard Curve & LoB/LoD/LoQ results."""
    if (curve_df is None or curve_df.empty) and (lod_df is None or lod_df.empty):
        return []
    lines = ["## Quantitative Standard Curve & Sensitivity Analysis", ""]
    if curve_df is not None and not curve_df.empty:
        lines.extend([
            "### Standard Curve Regression",
            "",
            "| Oligo | Temp | Curve_ID | Unit | Slope | R² | Efficiency % | Levels (Fit Wells) | Status |",
            "| :--- | :---: | :--- | :--- | :---: | :---: | :---: | :---: | :--- |",
        ])
        for _, r in curve_df.iterrows():
            t_disp = "n/a" if pd.isna(r["Annealing_Temp_C"]) else f"{r['Annealing_Temp_C']:g} °C"
            unit_d = r["Conc_Unit"] or "n/a"
            lines.append(
                f"| {r['Oligo_Combination']} | {t_disp} | {r['Curve_ID']} | {unit_d} | "
                f"{_fmt_num(r['Slope'], '.2f')} | {_fmt_num(r['R_Squared'], '.4f')} | {_fmt_num(r['Efficiency_Pct'], '.1f')} | "
                f"{int(r['N_Levels'])} ({int(r['N_Wells_Fit'])}) | {r['Status']} |"
            )
        lines.append("")

    if lod_df is not None and not lod_df.empty:
        lines.extend([
            "### LoB, LoD, & LoQ Summary (CLSI EP17-A2 / Probit)",
            "",
            "| Oligo | Temp | Curve_ID | Unit | LoB | LoD (EP17) | EP17 Method (N Flag) | LoD (Probit) | Probit Status | LoQ |",
            "| :--- | :---: | :--- | :--- | :---: | :---: | :--- | :---: | :--- | :---: |",
        ])
        for _, r in lod_df.iterrows():
            t_disp = "n/a" if pd.isna(r["Annealing_Temp_C"]) else f"{r['Annealing_Temp_C']:g} °C"
            unit_d = r["Conc_Unit"] or "n/a"
            lines.append(
                f"| {r['Oligo_Combination']} | {t_disp} | {r['Curve_ID']} | {unit_d} | "
                f"{_fmt_num(r['LoB'])} | {_fmt_num(r['LoD_EP17'])} | {r['LoD_EP17_Method']} ({r['EP17_Sample_Size_Flag']}) | "
                f"{_fmt_num(r['LoD_Probit'])} | {r['Probit_Status']} | {_fmt_num(r['LoQ'])} |"
            )
        lines.append("")

    for p in quant_pngs:
        enc_name = p.name.replace(" ", "%20")
        lines.append(f"![{p.stem}](../png/{enc_name})")
        lines.append("")
    return lines


def format_quant_tex(
    curve_df: pd.DataFrame,
    lod_df: pd.DataFrame,
    quant_pngs: List[Path],
) -> str:
    """Return LaTeX section string for Standard Curve & LoB/LoD/LoQ results."""
    if (curve_df is None or curve_df.empty) and (lod_df is None or lod_df.empty):
        return ""
    parts = ["\n\\clearpage\n\\section*{Quantitative Standard Curve \\& Sensitivity Analysis}\n"]
    if curve_df is not None and not curve_df.empty:
        parts.append(
            "\\subsection*{Standard Curve Regression}\n\\footnotesize\n"
            "\\begin{tabular}{@{}l c l l c c c c l@{}}\n\\toprule\n"
            "\\textbf{Oligo} & \\textbf{Temp} & \\textbf{Curve\\_ID} & \\textbf{Unit} & "
            "\\textbf{Slope} & \\textbf{R\\textsuperscript{2}} & \\textbf{Eff \\%} & \\textbf{N} & \\textbf{Status} \\\\\n\\midrule\n"
        )
        for _, r in curve_df.iterrows():
            t_disp = "n/a" if pd.isna(r["Annealing_Temp_C"]) else f"{r['Annealing_Temp_C']:g} °C"
            unit_d = r["Conc_Unit"] or "n/a"
            parts.append(
                f"{tex_escape(str(r['Oligo_Combination']))} & {tex_escape(t_disp)} & {tex_escape(str(r['Curve_ID']))} & "
                f"{tex_escape(str(unit_d))} & {_fmt_num(r['Slope'], '.2f')} & {_fmt_num(r['R_Squared'], '.4f')} & "
                f"{_fmt_num(r['Efficiency_Pct'], '.1f')} & {int(r['N_Levels'])} ({int(r['N_Wells_Fit'])}) & {tex_escape(str(r['Status']))} \\\\\n"
            )
        parts.append("\\bottomrule\n\\end{tabular}\n\\normalsize\n")

    if lod_df is not None and not lod_df.empty:
        parts.append(
            "\n\\subsection*{LoB, LoD, \\& LoQ Summary}\n\\footnotesize\n"
            "\\begin{tabular}{@{}l c l l c c l c l c@{}}\n\\toprule\n"
            "\\textbf{Oligo} & \\textbf{Temp} & \\textbf{Curve\\_ID} & \\textbf{Unit} & \\textbf{LoB} & "
            "\\textbf{LoD (EP17)} & \\textbf{Method} & \\textbf{LoD (Probit)} & \\textbf{Probit} & \\textbf{LoQ} \\\\\n\\midrule\n"
        )
        for _, r in lod_df.iterrows():
            t_disp = "n/a" if pd.isna(r["Annealing_Temp_C"]) else f"{r['Annealing_Temp_C']:g} °C"
            unit_d = r["Conc_Unit"] or "n/a"
            parts.append(
                f"{tex_escape(str(r['Oligo_Combination']))} & {tex_escape(t_disp)} & {tex_escape(str(r['Curve_ID']))} & {tex_escape(str(unit_d))} & "
                f"{_fmt_num(r['LoB'])} & {_fmt_num(r['LoD_EP17'])} & {tex_escape(str(r['LoD_EP17_Method']))} & "
                f"{_fmt_num(r['LoD_Probit'])} & {tex_escape(str(r['Probit_Status']))} & {_fmt_num(r['LoQ'])} \\\\\n"
            )
        parts.append("\\bottomrule\n\\end{tabular}\n\\normalsize\n")

    for p in quant_pngs:
        parts.append(
            "\n\\begin{center}\n"
            f"\\includegraphics[width=0.88\\textwidth]{{{p.as_posix()}}}\n"
            "\\end{center}\n"
        )
    return "".join(parts)


def build_quant_slides(
    prs,
    layout,
    slide_num: int,
    run_date: str,
    meta: Dict,
    operator: str,
    curve_df: pd.DataFrame,
    lod_df: pd.DataFrame,
    quant_pngs: List[Path],
) -> int:
    """Append quantitative summary table and plot slides before QC & Diagnostics."""
    if (curve_df is None or curve_df.empty) and (lod_df is None or lod_df.empty):
        return slide_num

    def _tkey(val):
        return None if pd.isna(val) else float(val)

    rows_data: List[List[str]] = []
    lod_lookup = {
        (r["Oligo_Combination"], _tkey(r.get("Annealing_Temp_C")), str(r["Curve_ID"])): r
        for _, r in (lod_df.iterrows() if lod_df is not None else [])
    }
    for _, cr in (curve_df.iterrows() if curve_df is not None else []):
        t_val = cr.get("Annealing_Temp_C")
        lr = lod_lookup.get((cr["Oligo_Combination"], _tkey(t_val), str(cr["Curve_ID"])))
        t_disp = "n/a" if pd.isna(t_val) else f"{float(t_val):g} °C"
        rows_data.append([
            str(cr["Oligo_Combination"]),
            t_disp,
            str(cr["Curve_ID"]),
            str(cr["Conc_Unit"] or "n/a"),
            _fmt_num(cr["Slope"], ".2f"),
            _fmt_num(cr["Efficiency_Pct"], ".1f") + "%",
            _fmt_num(cr["R_Squared"], ".4f"),
            _fmt_num(lr["LoB"]) if lr is not None else "N/A",
            _fmt_num(lr["LoD_EP17"]) if lr is not None else "N/A",
            _fmt_num(lr["LoQ"]) if lr is not None else "N/A",
        ])

    chunk_size = 12
    chunks = [rows_data[i:i + chunk_size] for i in range(0, len(rows_data), chunk_size)] if rows_data else [[]]
    headers = ["Oligo", "Temp", "Curve_ID", "Unit", "Slope", "Eff %", "R²", "LoB", "LoD (EP17)", "LoQ"]
    widths = [Inches(1.65), Inches(0.75), Inches(1.25), Inches(0.95), Inches(0.85), Inches(0.85), Inches(0.85), Inches(1.15), Inches(1.35), Inches(1.35)]
    for c_idx, display_rows in enumerate(chunks):
        s = prs.slides.add_slide(layout)
        t_lbl = (
            f"Quantitative Standard Curve & LoB / LoD / LoQ ({c_idx + 1}/{len(chunks)})"
            if len(chunks) > 1
            else "Quantitative Standard Curve & LoB / LoD / LoQ"
        )
        add_title(s, t_lbl, "CLSI EP17-A2 & Linear-Range OLS Summary")
        if display_rows:
            tbl = s.shapes.add_table(len(display_rows) + 1, len(headers), Inches(0.55), Inches(1.25), sum(widths), Inches(0.42 * (len(display_rows) + 1))).table
            for j, w in enumerate(widths):
                tbl.columns[j].width = w
            for j, h in enumerate(headers):
                c = tbl.cell(0, j); c.fill.solid(); c.fill.fore_color.rgb = RGB_HDR; c.vertical_anchor = MSO_ANCHOR.MIDDLE
                p = c.text_frame.paragraphs[0]; p.text = h; p.font.bold = True; p.font.size = Pt(10); p.font.color.rgb = RGB_WHITE
                p.alignment = PP_ALIGN.CENTER
            for i, rvals in enumerate(display_rows, start=1):
                for j, val in enumerate(rvals):
                    c = tbl.cell(i, j); c.fill.solid(); c.fill.fore_color.rgb = RGB_ALT_ROW if i % 2 == 0 else RGB_WHITE
                    c.vertical_anchor = MSO_ANCHOR.MIDDLE
                    p = c.text_frame.paragraphs[0]; p.text = val; p.font.size = Pt(9.5); p.font.color.rgb = RGB_DARK
                    p.alignment = PP_ALIGN.CENTER
        add_footer(s, slide_num, run_date, meta, operator)
        slide_num += 1

    if quant_pngs:
        slide_num = build_figure_slides(
            prs, layout, slide_num, run_date, meta, operator,
            "Standard Curve & Sensitivity Plots", "Linear-Range OLS & Detection Profile", quant_pngs,
        )
    return slide_num
