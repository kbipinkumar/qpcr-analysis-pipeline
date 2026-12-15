"""Markdown, LaTeX, and PDF report generation for oligo fluorescence runs."""

from pathlib import Path
import platform
import sys
from typing import Any, Dict, List, Optional
from urllib.parse import quote

import matplotlib
import numpy as np
import openpyxl
import pandas as pd
import pptx

from qpcr_pipeline.io_utils import format_meta_value
from qpcr_pipeline.report_sections import build_tex_recipe_section, compile_tex_to_pdf, tex_escape


def _fmt_num(val: Any, fmt: str = ",.0f") -> str:
    if val is None or pd.isna(val):
        return "—"
    return format(float(val), fmt)


def _md_cell(val: Any) -> str:
    return str(val).replace("\r\n", " ").replace("\n", " ").replace("|", "\\|")


def _tex_graphics_path(path: Path) -> str:
    return path.as_posix().replace("%", "\\%").replace("#", "\\#")


def _split_tables_md(summary_df: pd.DataFrame, has_quencher: bool) -> List[str]:
    lines: List[str] = []
    reads = summary_df[["Read_Index", "Read_Label"]].drop_duplicates().sort_values("Read_Index")
    for _, rk in reads.iterrows():
        ri = int(rk["Read_Index"])
        sub = summary_df[summary_df["Read_Index"] == ri]
        lines.extend(["", f"### {rk['Read_Label']}", ""])
        hdr = ["Dye", "Target", "Sample", "n", "Mean ± SD (RFU)", "CV %", "F/F₀", "ΔF"]
        if has_quencher:
            hdr.append("Quenching Eff. %")
        lines.append("| " + " | ".join(hdr) + " |")
        lines.append("| " + " | ".join([":---"] * 3 + [":---:"] * (len(hdr) - 3)) + " |")
        for _, r in sub.iterrows():
            cv_s = "—" if pd.isna(r["CV_Pct"]) else f"{r['CV_Pct']:.1f}%"
            rat_s = "—" if pd.isna(r["Ratio_vs_Oligo"]) else f"{r['Ratio_vs_Oligo']:.2f}x"
            row = [
                _md_cell(r["Dye"]), _md_cell(r["Target"]), _md_cell(r.get("Condition") or r["Sample_Name"]), str(int(r["N"])),
                f"{_fmt_num(r['Mean'])} ± {_fmt_num(r['SD'])}", cv_s, rat_s, _fmt_num(r["Delta_vs_Oligo"]),
            ]
            if has_quencher:
                qe = r.get("Quenching_Eff_Pct")
                row.append("—" if pd.isna(qe) else f"{float(qe):.1f}%")
            lines.append("| " + " | ".join(row) + " |")
    return lines


def build_oligo_markdown(
    base_name: str,
    run_date: str,
    exp_title: str,
    operator: str,
    meta: Dict[str, Any],
    design_info: Dict[str, Any],
    recipe_cols: List[str],
    recipe_rows: List[List[str]],
    total_vol: str,
    df_wells: pd.DataFrame,
    summary_primary: pd.DataFrame,
    comp_df: pd.DataFrame,
    *,
    has_quencher: bool,
    has_n3: bool,
    plot_paths: Dict[str, Optional[Path]],
    provenance_footer: str = "",
) -> str:
    """Build Markdown report for non-qPCR oligo fluorescence acquisitions."""
    n_assigned = int(df_wells.loc[df_wells["Assigned"], "Well"].nunique()) if not df_wells.empty else 0
    lines = [
        f"# {exp_title} — Oligo Fluorescence Analysis",
        f"**Date:** {run_date or format_meta_value(meta.get('date_made'), '')[:10] or 'not recorded'} | **Operator:** {format_meta_value(operator)}",
        "",
        "## 1. Experimental Setup & Instrument Metadata",
        "",
        "| Parameter | Value |",
        "| :--- | :--- |",
        f"| **Instrument** | {_md_cell(format_meta_value(meta.get('instrument')))} |",
        f"| **Serial / Firmware** | {_md_cell(format_meta_value(meta.get('instrument_serial')))} / {_md_cell(format_meta_value(meta.get('firmware')))} |",
        f"| **Plate Format** | {_md_cell(format_meta_value(meta.get('plate_format')))} ({n_assigned} assigned wells) |",
        f"| **Dyes / Passive Ref** | {_md_cell(', '.join(meta.get('active_dyes') or []))} / {_md_cell(format_meta_value(meta.get('passive_reference')))} |",
        f"| **Lid / Sample Vol** | {_md_cell(format_meta_value(meta.get('lid_temp_c')))} °C / {_md_cell(format_meta_value(meta.get('sample_volume')))} µL |",
        f"| **Thermal Reads** | {_md_cell(' -> '.join(r['label'] for r in (meta.get('reads') or [])))} |",
    ]

    if recipe_cols and recipe_rows:
        lines.extend(["", f"## 2. Reaction Setup Recipe ({total_vol} µL)", ""])
        lines.append("| " + " | ".join(_md_cell(c) for c in recipe_cols) + " |")
        lines.append("| " + " | ".join([":---"] + [":---:"] * (len(recipe_cols) - 1)) + " |")
        for r in recipe_rows:
            lines.append("| " + " | ".join(_md_cell(c) for c in r) + " |")

    lines.extend(["", "## 3. Stage-Wise Fluorescence Summary (Primary)"])
    lines.extend(_split_tables_md(summary_primary, has_quencher))

    if not comp_df.empty:
        lines.extend(["", "## 4. Cross-Stage Parameter Comparison", ""])
        c_cols = list(comp_df.columns)
        lines.append("| " + " | ".join(c_cols) + " |")
        lines.append("| " + " | ".join([":---", ":---"] + [":---:"] * (len(c_cols) - 2)) + " |")
        for _, r in comp_df.iterrows():
            vals = []
            for c in c_cols:
                v = r[c]
                if isinstance(v, (int, float, np.floating)):
                    if pd.isna(v):
                        vals.append("—")
                    elif "Ratio" in c:
                        vals.append(f"{float(v):.2f}x")
                    elif "Pct" in c:
                        vals.append(f"{float(v):.1f}%")
                    elif c.startswith("p_"):
                        vals.append(f"{float(v):.4f}")
                    elif "Gain" in c:
                        vals.append(f"{float(v):+.1f} pp")
                    else:
                        vals.append(_fmt_num(v))
                else:
                    vals.append(_md_cell(v))
            lines.append("| " + " | ".join(vals) + " |")

    lines.extend(["", "## 5. Graphical Overview", ""])
    for key, title in (
        ("combined_primary", "Primary Fluorescence Across Thermal Stages"),
        ("combined_stacked", "Primary Fluorescence (Vertical Stack)"),
        ("quenching", "Quenching Efficiency & Residual Background"),
        ("combined_n3", "Secondary (n = 3) Fluorescence Across Thermal Stages"),
        ("heatmap", "Full-Plate QC Signal Heatmap"),
    ):
        p = plot_paths.get(key)
        if p is not None:
            lines.append(f"### {title}")
            lines.append("")
            lines.append(f"![{title}](../png/{quote(p.name)})")
            lines.append("")

    lines.extend([
        "## 6. EDS Extraction Methodology & Software Versions",
        "",
        "- **Extraction**: Read-only ZIP parsing of QuantStudio `.eds` multicomponent dye signals across thermal `QUANT` hold collection points (isothermal/multi-hold fluorescence mode).",
        f"- **Software / Environment**: Python {platform.python_version()}, numpy {np.__version__}, pandas {pd.__version__}, matplotlib {matplotlib.__version__}, openpyxl {openpyxl.__version__}, python-pptx {pptx.__version__}.",
    ])
    if provenance_footer:
        lines.extend(["", "---", "", f"*{provenance_footer}*"])
    return "\n".join(lines)


def _split_tables_tex(summary_df: pd.DataFrame, has_quencher: bool) -> str:
    blocks: List[str] = []
    reads = summary_df[["Read_Index", "Read_Label"]].drop_duplicates().sort_values("Read_Index")
    for _, rk in reads.iterrows():
        ri = int(rk["Read_Index"])
        sub = summary_df[summary_df["Read_Index"] == ri]
        cols = ["Dye", "Target", "Sample", "n", "Mean $\\pm$ SD", "CV \\%", "$F/F_0$", "$\\Delta F$"]
        if has_quencher:
            cols.append("Quench \\%")
        spec = "l l l c r r r r" + (" r" if has_quencher else "")
        hdr = " & ".join(f"\\textbf{{{c}}}" for c in cols) + " \\\\"
        r_lines = []
        for _, r in sub.iterrows():
            cv_s = "---" if pd.isna(r["CV_Pct"]) else f"{r['CV_Pct']:.1f}\\%"
            rat_s = "---" if pd.isna(r["Ratio_vs_Oligo"]) else f"{r['Ratio_vs_Oligo']:.2f}x"
            cells = [
                tex_escape(r["Dye"]), tex_escape(r["Target"]), tex_escape(r.get("Condition") or r["Sample_Name"]),
                str(int(r["N"])), f"{_fmt_num(r['Mean'])} $\\pm$ {_fmt_num(r['SD'])}",
                cv_s, rat_s, _fmt_num(r["Delta_vs_Oligo"]),
            ]
            if has_quencher:
                qe = r.get("Quenching_Eff_Pct")
                cells.append("---" if pd.isna(qe) else f"{float(qe):.1f}\\%")
            r_lines.append(" & ".join(cells) + " \\\\")
        _chunk_size = 32
        chunks = [r_lines[i:i + _chunk_size] for i in range(0, len(r_lines), _chunk_size)] or [[]]
        for c_idx, chunk in enumerate(chunks):
            cap_lbl = str(rk["Read_Label"]) if c_idx == 0 else f"{rk['Read_Label']} (cont. {c_idx + 1}/{len(chunks)})"
            tbl = (
                "\\begin{table}[H]\n\\centering\n"
                f"\\caption{{{tex_escape(cap_lbl)}}}\n"
                "\\resizebox{\\textwidth}{!}{%\n"
                f"\\begin{{tabular}}{{{spec}}}\n\\toprule\n{hdr}\n\\midrule\n"
                + "\n".join(chunk)
                + "\n\\bottomrule\n\\end{tabular}}\n\\end{table}\n"
            )
            blocks.append(tbl)
    return "\n".join(blocks)


def build_oligo_latex_and_pdf(
    base_name: str,
    run_date: str,
    exp_title: str,
    operator: str,
    meta: Dict[str, Any],
    recipe_cols: List[str],
    recipe_rows: List[List[str]],
    total_vol: str,
    df_wells: pd.DataFrame,
    summary_primary: pd.DataFrame,
    latex_dir: Path,
    pdf_dir: Path,
    *,
    has_quencher: bool,
    plot_paths: Dict[str, Optional[Path]],
    provenance_footer: str = "",
    written_files: Optional[List[Path]] = None,
) -> Optional[Path]:
    """Generate LaTeX report and compile PDF for oligo fluorescence acquisitions."""
    n_assigned = int(df_wells.loc[df_wells["Assigned"], "Well"].nunique()) if not df_wells.empty else 0
    recipe_tex = build_tex_recipe_section(recipe_cols, recipe_rows, total_vol)
    split_tex = _split_tables_tex(summary_primary, has_quencher)
    figs_tex_parts: List[str] = []
    for key, title in (
        ("combined_stacked", "Primary Fluorescence Across Thermal Stages"),
        ("quenching", "Quenching Efficiency and Residual Background"),
        ("combined_n3", "Secondary (n = 3) Fluorescence Across Thermal Stages"),
        ("heatmap", "Full-Plate QC Signal Heatmap"),
    ):
        p = plot_paths.get(key)
        if p is None and key == "combined_stacked":
            p = plot_paths.get("combined_primary")
        if p is not None:
            figs_tex_parts.append(
                f"\\subsection*{{{tex_escape(title)}}}\n"
                f"\\begin{{center}}\\includegraphics[width=0.95\\textwidth,height=0.78\\textheight,keepaspectratio]{{{_tex_graphics_path(p)}}}\\end{{center}}\n"
            )

    figs_tex = "\n".join(figs_tex_parts)
    reads_str = " -> ".join(r["label"] for r in (meta.get("reads") or []))
    date_disp = run_date or format_meta_value(meta.get("date_made"), "")[:10] or "not recorded"
    footer_tex = (
        "\n\\vspace{8pt}\\noindent\\footnotesize\\textit{" + tex_escape(provenance_footer) + "}\\normalsize"
        if provenance_footer
        else ""
    )

    tex_src = rf"""\documentclass[10pt,a4paper]{{article}}
\usepackage[margin=0.6in]{{geometry}}
\usepackage{{microtype}}
\usepackage{{booktabs}}
\usepackage{{float}}
\usepackage{{array}}
\usepackage{{graphicx}}
\usepackage{{hyperref}}
\setlength{{\emergencystretch}}{{3em}}

\title{{\textbf{{{tex_escape(exp_title)}}}\\[4pt]\large Oligo Fluorescence Acquisition Analysis}}
\author{{Operator: {tex_escape(format_meta_value(operator))} \quad|\quad {tex_escape(format_meta_value(meta.get('plate_format')))}}}
\date{{{tex_escape(date_disp)}}}

\begin{{document}}
\maketitle

\section*{{Experimental Setup \& Instrument Metadata}}
\begin{{tabular}}{{p{{3.8cm}}p{{13.0cm}}}}
\toprule
\textbf{{Parameter}} & \textbf{{Value}} \\
\midrule
Source File & \texttt{{{tex_escape(base_name)}.eds}} \\
Instrument & {tex_escape(format_meta_value(meta.get('instrument')))} (SN {tex_escape(format_meta_value(meta.get('instrument_serial')))}, FW {tex_escape(format_meta_value(meta.get('firmware')))}) \\
Plate & {tex_escape(format_meta_value(meta.get('plate_format')))} ({n_assigned} assigned wells) \\
Dyes / Passive Ref & {tex_escape(', '.join(meta.get('active_dyes') or []))} / {tex_escape(format_meta_value(meta.get('passive_reference')))} \\
Thermal Reads & {tex_escape(reads_str)} \\
\bottomrule
\end{{tabular}}

{recipe_tex}
\section*{{Stage-Wise Fluorescence Summary}}
{split_tex}

\clearpage
\section*{{Graphical Overview}}
{figs_tex}

\section*{{EDS Extraction Methodology \& Software Versions}}
\begin{{itemize}}
  \item Read-only ZIP extraction of QuantStudio multicomponent dye signals at discrete \texttt{{QUANT}} hold steps (non-qPCR mode; melt/Cq excluded).
  \item Python {tex_escape(platform.python_version())}, numpy \nolinkurl{{{tex_escape(np.__version__)}}}, pandas \nolinkurl{{{tex_escape(pd.__version__)}}}, matplotlib \nolinkurl{{{tex_escape(matplotlib.__version__)}}}, openpyxl \nolinkurl{{{tex_escape(openpyxl.__version__)}}}, python-pptx \nolinkurl{{{tex_escape(pptx.__version__)}}}.
\end{{itemize}}
{footer_tex}
\end{{document}}
"""
    return compile_tex_to_pdf(base_name, tex_src, latex_dir, pdf_dir, written_files=written_files)
