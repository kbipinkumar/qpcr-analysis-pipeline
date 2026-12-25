"""Markdown, LaTeX, and PDF report generation."""

from pathlib import Path
from typing import Dict, List, Optional

import pandas as pd

from qpcr_pipeline.io_utils import (
    atomic_write_text,
    format_meta_value,
    format_temp_label,
    safe_filename_part,
    unique_temps_sorted,
)
from qpcr_pipeline.quant_sections import format_quant_md, format_quant_tex
from qpcr_pipeline.report_sections import (
    _meta_disp,
    build_tex_recipe_section,
    compile_tex_to_pdf,
    format_crossval_md,
    format_crossval_tex,
    format_telemetry_md,
    format_telemetry_tex,
    tex_escape,
)
from qpcr_pipeline.target_report_sections import (
    format_target_assignments_md,
    format_target_assignments_tex,
    md_escape_cell,
)
from qpcr_pipeline.thresholds import DEFAULT_THRESHOLDS, QCThresholds


def build_markdown(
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
    qc_flags: List[Dict],
    include_specificity: bool,
    png_dir: Path,
    thresholds: QCThresholds = DEFAULT_THRESHOLDS,
    provenance_footer: str = "",
    control_chart_pngs: Optional[List[Path]] = None,
    cycle_diagram_png: Optional[Path] = None,
    crossval_summary: Optional[Dict] = None,
    telemetry_summary: Optional[Dict] = None,
    curve_df: Optional[pd.DataFrame] = None,
    lod_df: Optional[pd.DataFrame] = None,
    quant_pngs: Optional[List[Path]] = None,
    target_assignments: Optional[Dict] = None,
    enriched_summary_df: Optional[pd.DataFrame] = None,
) -> str:
    """Generate the Markdown summary report."""
    date_disp = run_date or format_meta_value(meta.get("date_made"), "")[:10] or "not recorded"
    lid_disp = format_meta_value(meta.get("lid_temp_c"), "")
    lid_str = f"{lid_disp} °C" if lid_disp else "not recorded"
    lines = [
        f"# {exp_title}",
        f"**Run Date:** {date_disp} | **Operator:** {format_meta_value(operator)}",
        "",
        "## 1. Run & Assay Metadata",
        "",
        "| Parameter | Value |",
        "| :--- | :--- |",
        f"| **Operator** | {format_meta_value(operator)} |",
        f"| **Experiment / Run** | {format_meta_value(meta.get('experiment_id'))} (`{format_meta_value(meta.get('run_id'))}`) |",
        f"| **Date Made / Updated** | {format_meta_value(meta.get('date_made'))} / {format_meta_value(meta.get('date_updated'))} |",
        f"| **Instrument** | {format_meta_value(meta.get('instrument'))} |",
        f"| **Plate Format** | {format_meta_value(meta.get('plate_format'))} ({len(wells_df)} reactions populated) |",
        f"| **Software** | {_meta_disp(meta, 'software')} |",
        f"| **Thermal Protocol** | `{_meta_disp(meta, 'thermal_protocol')}` (Lid: {lid_str}) |",
        f"| **Baseline / Cq Method** | {_meta_disp(meta, 'bg_method')} / {_meta_disp(meta, 'cq_method')} |",
    ]
    if design_info.get("master_mix"):
        lines.append(f"| **Master Mix** | {design_info['master_mix']} |")
    if design_info.get("template_input"):
        lines.append(f"| **Template Input** | {design_info['template_input']} |")
    for opt_key, opt_lbl in (
        ("read_step_temp_c", "Read Step Temp (°C)"),
        ("sample_volume", "Sample Volume"),
        ("passive_reference", "Passive Reference"),
        ("instrument_serial", "Instrument Serial"),
        ("firmware", "Firmware"),
        ("cq_source", "Cq Source"),
    ):
        if meta.get(opt_key) is not None:
            lines.append(f"| **{opt_lbl}** | {meta[opt_key]} |")
    if (meta.get("_sources") or {}).get("annealing_temp_c") == "assumed":
        lines.append("| **Annealing Temp Note** | linear gradient across rows, orientation unverified |")

    if cycle_diagram_png is not None:
        lines.extend([
            "",
            "## Thermal protocol",
            "",
            f"![PCR Cycle](../png/{cycle_diagram_png.name.replace(' ', '%20')})",
        ])

    if target_assignments:
        lines.append(format_target_assignments_md(target_assignments, enriched_summary_df))
    elif recipe_cols and recipe_rows:
        vol_lbl = f" ({total_vol} µL / reaction)" if total_vol else ""
        lines.extend([
            "",
            f"## 2. PCR Reaction Setup Recipe{vol_lbl}",
            "",
            "| " + " | ".join(recipe_cols) + " |",
            "| :--- |" + " :---: |" * (len(recipe_cols) - 1),
        ])
        for r in recipe_rows:
            if "total" in r[0].lower():
                lines.append("| **" + "** | **".join(r) + "** |")
            else:
                lines.append("| " + " | ".join(r) + " |")

    lines.extend(["", "## 3. Summary of Results", ""])
    has_cls = "Target_Classification" in summary_df.columns
    hdr_cols = ["Oligo Combination", "Annealing Temp (°C)", "Template Type", "Amp %", "Cq Value (Mean ± SD)", "Melt Curve Analysis"]
    if include_specificity:
        hdr_cols.append("Specificity Assessment")
    if has_cls:
        hdr_cols.append("Classification")
    lines.append("| " + " | ".join(hdr_cols) + " |")
    lines.append(
        "| :--- | :---: | :--- | :---: | :---: | :--- |"
        + (" :--- |" if include_specificity else "")
        + (" :--- |" if has_cls else "")
    )

    for _, r in summary_df.iterrows():
        sd_str = "n/a" if pd.isna(r["SD_Cq"]) else f"{r['SD_Cq']:.2f}"
        cq_str = f"Undetermined ({r['Replicates_Amplified']})" if pd.isna(r["Mean_Cq"]) else f"{r['Mean_Cq']:.2f} ± {sd_str} ({r['Replicates_Amplified']})"
        row_cells = [
            md_escape_cell(r["Oligo_Combination"]),
            format_temp_label(r["Annealing_Temp_C"]),
            md_escape_cell(r["Template"]),
            f"{r['Amp_Pct']:.0f}%",
            cq_str,
            md_escape_cell(r["Melt_Curve_Analysis"]),
        ]
        if include_specificity:
            row_cells.append(str(r["Specificity_Assessment"]))
        if has_cls:
            row_cells.append(str(r["Target_Classification"]))
        lines.append("| " + " | ".join(row_cells) + " |")

    lines.extend([
        "",
        "## 4. Graphical Overview",
        "",
        f"![Cq Comparison](../png/{base_name.replace(' ', '%20')}%20-%20Cq_Comparison.png)",
    ])
    for cp in (control_chart_pngs or []):
        lines.extend(["", f"![Control Summary](../png/{cp.name.replace(' ', '%20')})"])
    lines.extend([
        "",
        "## 5. Individual Target & Temperature Plots",
        "",
    ])

    oligos = list(dict.fromkeys(wells_df["Oligo_Combination"]))
    for oligo in oligos:
        sub_o = wells_df[wells_df["Oligo_Combination"] == oligo]
        lines.extend([f"### {oligo}", ""])
        for temp in unique_temps_sorted(sub_o["Annealing_Temp_C"]):
            sub_t = sub_o[sub_o["Annealing_Temp_C"].isna()] if pd.isna(temp) else sub_o[sub_o["Annealing_Temp_C"] == temp]
            row_ch = sub_t["Row"].iloc[0]
            t_str = "na" if pd.isna(temp) else (f"{int(temp)}" if float(temp).is_integer() else f"{temp}")
            t_hdr = "n/a" if pd.isna(temp) else f"{t_str}.0 °C"
            safe_oligo = safe_filename_part(oligo)
            amp_url = f"../png/{base_name}%20-%20{safe_oligo}_{t_str}C_Row{row_ch}_amp.png".replace(" ", "%20")
            melt_url = f"../png/{base_name}%20-%20{safe_oligo}_{t_str}C_Row{row_ch}_melt.png".replace(" ", "%20")
            lines.extend([
                f"#### {oligo} — {t_hdr} (Row {row_ch})",
                "",
                "| Amplification | Melt Peak |",
                "| :---: | :---: |",
                f"| ![Amplification]({amp_url}) | ![Melt Peak]({melt_url}) |",
                "",
            ])

    cls_tex = ""
    if has_cls:
        cls_rows = [
            f"{tex_escape(lbl)} & {int(cnt)} \\\\"
            for lbl, cnt in summary_df["Target_Classification"].value_counts().items()
        ]
        cls_tex = (
            "\n\\subsection*{Target Classification Counts}\n\\footnotesize\n"
            "\\begin{tabular}{l c}\n\\toprule\n\\textbf{Classification} & \\textbf{Count} \\\\\n\\midrule\n"
            + "\n".join(cls_rows)
            + "\n\\bottomrule\n\\end{tabular}\n\\normalsize\n"
        )
    cv_tex = format_crossval_tex(crossval_summary)
    tel_tex = format_telemetry_tex(telemetry_summary)
    quant_tex = format_quant_tex(curve_df, lod_df, quant_pngs or [])

    n_amp_total = int(wells_df["Amplified"].sum())
    quant_md = format_quant_md(curve_df, lod_df, quant_pngs or [])
    if quant_md:
        lines.extend(quant_md)
    lines.extend([
        "## 6. QC & Diagnostics",
        "",
        f"- **Total Reactions Analyzed**: {n_amp_total}/{len(wells_df)} wells amplified ({100.0 * n_amp_total / max(1, len(wells_df)):.1f}% call rate).",
        f"- **Replicate Variation Callouts**: {len(qc_flags)}/{len(summary_df)} conditions flagged for wide `Cq` spread (`SD >= {thresholds.cq_sd_flag:.1f}` or `CV >= {thresholds.cq_cv_flag_pct:g}%`), `Tm` shifts (`SD > {thresholds.tm_sd_flag_c:.1f} °C`), or partial dropouts.",
        "",
    ])
    if qc_flags:
        lines.extend([
            "| Oligo | Temp | Template | QC Callout |",
            "| :--- | :---: | :--- | :--- |",
        ])
        for q in qc_flags:
            t_disp = "—" if q["Temp"] in (None, "—") else f"{q['Temp']} °C"
            lines.append(f"| {q['Oligo']} | {t_disp} | {q['Template']} | {q['Flag']} |")

    if has_cls:
        cls_counts = summary_df["Target_Classification"].value_counts()
        lines.extend(["", "### Target Classification Counts", "", "| Classification | Count |", "| :--- | :---: |"])
        for lbl, cnt in cls_counts.items():
            lines.append(f"| {lbl} | {int(cnt)} |")
    lines.extend(format_crossval_md(crossval_summary))
    lines.extend(format_telemetry_md(telemetry_summary))

    if provenance_footer:
        lines.extend(["", "---", "", f"*{provenance_footer}*"])

    return "\n".join(lines)


def build_latex_and_pdf(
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
    qc_flags: List[Dict],
    include_specificity: bool,
    png_dir: Path,
    latex_dir: Path,
    pdf_dir: Path,
    thresholds: QCThresholds = DEFAULT_THRESHOLDS,
    provenance_footer: str = "",
    written_files: Optional[List[Path]] = None,
    control_chart_pngs: Optional[List[Path]] = None,
    cycle_diagram_png: Optional[Path] = None,
    crossval_summary: Optional[Dict] = None,
    telemetry_summary: Optional[Dict] = None,
    curve_df: Optional[pd.DataFrame] = None,
    lod_df: Optional[pd.DataFrame] = None,
    quant_pngs: Optional[List[Path]] = None,
    target_assignments: Optional[Dict] = None,
    enriched_summary_df: Optional[pd.DataFrame] = None,
) -> Optional[Path]:
    """Generate LaTeX report and compile to PDF using pdflatex."""
    if target_assignments:
        recipe_section = format_target_assignments_tex(target_assignments, enriched_summary_df, tex_escape)
    else:
        recipe_section = build_tex_recipe_section(recipe_cols, recipe_rows, total_vol)

    has_cls = "Target_Classification" in summary_df.columns
    rows_tex = []
    for _, r in summary_df.iterrows():
        sd_str = "n/a" if pd.isna(r["SD_Cq"]) else f"{r['SD_Cq']:.2f}"
        cq_str = "Undetermined" if pd.isna(r["Mean_Cq"]) else f"{r['Mean_Cq']:.2f} $\\pm$ {sd_str} ({r['Replicates_Amplified']})"
        t_tex = "n/a" if pd.isna(r["Annealing_Temp_C"]) else f"{r['Annealing_Temp_C']} $^\\circ$C"
        cells = [
            tex_escape(r["Oligo_Combination"]),
            t_tex,
            tex_escape(r["Template"]),
            f"{r['Amp_Pct']:.0f}\\%",
            cq_str,
            tex_escape(r["Melt_Curve_Analysis"]),
        ]
        if include_specificity:
            cells.append(tex_escape(r["Specificity_Assessment"]))
        if has_cls:
            cells.append(tex_escape(r["Target_Classification"]))
        rows_tex.append(" & ".join(cells) + " \\\\")

    if include_specificity and has_cls:
        sum_spec = "p{1.8cm} c p{1.4cm} c p{2.1cm} p{3.6cm} p{2.8cm} p{2.2cm}"
        sum_hdr = "\\textbf{Oligo} & \\textbf{Temp} & \\textbf{Template} & \\textbf{Amp \\%} & \\textbf{Cq (Mean $\\pm$ SD)} & \\textbf{Melt Curve Analysis} & \\textbf{Specificity} & \\textbf{Classification} \\\\"
    elif include_specificity:
        sum_spec = "p{2.1cm} c p{1.5cm} c p{2.4cm} p{4.2cm} p{3.5cm}"
        sum_hdr = "\\textbf{Oligo} & \\textbf{Temp} & \\textbf{Template} & \\textbf{Amp \\%} & \\textbf{Cq (Mean $\\pm$ SD)} & \\textbf{Melt Curve Analysis} & \\textbf{Specificity} \\\\"
    elif has_cls:
        sum_spec = "p{2.1cm} c p{1.5cm} c p{2.4cm} p{5.2cm} p{2.6cm}"
        sum_hdr = "\\textbf{Oligo} & \\textbf{Temp} & \\textbf{Template} & \\textbf{Amp \\%} & \\textbf{Cq (Mean $\\pm$ SD)} & \\textbf{Melt Curve Analysis} & \\textbf{Classification} \\\\"
    else:
        sum_spec = "p{2.4cm} c p{1.8cm} c p{2.6cm} p{6.8cm}"
        sum_hdr = "\\textbf{Oligo} & \\textbf{Temp} & \\textbf{Template} & \\textbf{Amp \\%} & \\textbf{Cq (Mean $\\pm$ SD)} & \\textbf{Melt Curve Analysis} \\\\"

    png_cq = (png_dir / f"{base_name} - Cq_Comparison.png").as_posix()
    ctrl_figs_tex = "".join(
        f"\n\\begin{{center}}\n\\includegraphics[width=0.98\\textwidth]{{{p.as_posix()}}}\n\\end{{center}}"
        for p in (control_chart_pngs or [])
    )
    cycle_tex = (
        f"\n\\section*{{Thermal protocol}}\n\\begin{{center}}\n"
        f"\\includegraphics[width=0.98\\textwidth]{{{cycle_diagram_png.as_posix()}}}\n\\end{{center}}\n"
        if cycle_diagram_png is not None
        else ""
    )
    oligo_figs = []
    for oligo in list(dict.fromkeys(wells_df["Oligo_Combination"])):
        sub_o = wells_df[wells_df["Oligo_Combination"] == oligo]
        oligo_figs.append(f"\\subsection*{{{tex_escape(oligo)}}}")
        for idx, temp in enumerate(unique_temps_sorted(sub_o["Annealing_Temp_C"])):
            sub_t = sub_o[sub_o["Annealing_Temp_C"].isna()] if pd.isna(temp) else sub_o[sub_o["Annealing_Temp_C"] == temp]
            row_ch = sub_t["Row"].iloc[0]
            t_str = "na" if pd.isna(temp) else (f"{int(temp)}" if float(temp).is_integer() else f"{temp}")
            t_hdr = "n/a" if pd.isna(temp) else f"{t_str}.0 $^\\circ$C"
            safe_oligo = safe_filename_part(oligo)
            p_amp = (png_dir / f"{base_name} - {safe_oligo}_{t_str}C_Row{row_ch}_amp.png").as_posix()
            p_melt = (png_dir / f"{base_name} - {safe_oligo}_{t_str}C_Row{row_ch}_melt.png").as_posix()
            oligo_figs.append(
                f"\\subsubsection*{{{tex_escape(oligo)} --- {t_hdr} (Row {row_ch})}}\n"
                f"\\begin{{center}}\n\\includegraphics[width=0.48\\textwidth]{{{p_amp}}}\\hfill\n"
                f"\\includegraphics[width=0.48\\textwidth]{{{p_melt}}}\n\\end{{center}}"
            )
            if (idx + 1) % 2 == 0:
                oligo_figs.append("\\clearpage")

    qc_table = ""
    if qc_flags:
        qc_rows = []
        for q in qc_flags:
            q_temp = "---" if q["Temp"] in (None, "—") else f"{q['Temp']} $^\\circ$C"
            qc_rows.append(
                f"{tex_escape(q['Oligo'])} & {q_temp} & {tex_escape(q['Template'])} & {tex_escape(q['Flag'])} \\\\"
            )
        qc_table = (
            "\\footnotesize\n\\begin{longtable}{p{2.2cm} c p{1.6cm} p{10.5cm}}\n\\toprule\n"
            "\\textbf{Oligo} & \\textbf{Temp} & \\textbf{Template} & \\textbf{QC Callout} \\\\\n\\midrule\n\\endhead\n"
            + "\n".join(qc_rows)
            + "\n\\bottomrule\n\\end{longtable}\n\\normalsize"
        )

    cls_tex = ""
    if has_cls:
        cls_rows = [
            f"{tex_escape(lbl)} & {int(cnt)} \\\\"
            for lbl, cnt in summary_df["Target_Classification"].value_counts().items()
        ]
        cls_tex = (
            "\n\\subsection*{Target Classification Counts}\n\\footnotesize\n"
            "\\begin{tabular}{l c}\n\\toprule\n\\textbf{Classification} & \\textbf{Count} \\\\\n\\midrule\n"
            + "\n".join(cls_rows)
            + "\n\\bottomrule\n\\end{tabular}\n\\normalsize\n"
        )
    cv_tex = format_crossval_tex(crossval_summary)
    tel_tex = format_telemetry_tex(telemetry_summary)
    quant_tex = format_quant_tex(curve_df, lod_df, quant_pngs or [])

    n_amp_total = int(wells_df["Amplified"].sum())
    footer_tex = (
        "\n\\vspace{10pt}\\noindent\\footnotesize\\textit{"
        + tex_escape(provenance_footer)
        + "}\\normalsize"
        if provenance_footer
        else ""
    )
    date_tex = run_date or format_meta_value(meta.get("date_made"), "")[:10] or "not recorded"
    lid_tex_val = format_meta_value(meta.get("lid_temp_c"), "")
    lid_tex = f"{tex_escape(lid_tex_val)} $^\\circ$C" if lid_tex_val else "not recorded"
    is_gradient = summary_df["Annealing_Temp_C"].dropna().nunique() > 1
    tex_subtitle = "Gradient qPCR Analysis Summary" if is_gradient else "qPCR Analysis Summary"
    read_step_tex = (
        f"Read Step Temp ($^\\circ$C) & {tex_escape(str(meta['read_step_temp_c']))} \\\\\n"
        if meta.get("read_step_temp_c") is not None
        else ""
    )
    anneal_note_tex = (
        "Annealing Temp Note & linear gradient across rows, orientation unverified \\\\\n"
        if (meta.get("_sources") or {}).get("annealing_temp_c") == "assumed"
        else ""
    )
    tex_src = rf"""\documentclass[10pt,a4paper]{{article}}
\usepackage[margin=0.6in]{{geometry}}
\usepackage{{booktabs}}
\usepackage{{longtable}}
\usepackage{{array}}
\usepackage{{graphicx}}
\usepackage{{hyperref}}

\title{{\textbf{{{tex_escape(exp_title)}}}\\[4pt]\large {tex_subtitle}}}
\author{{Operator: {tex_escape(format_meta_value(operator))} \quad|\quad {tex_escape(format_meta_value(meta.get('plate_format')))}}}
\date{{{tex_escape(date_tex)}}}

\begin{{document}}
\maketitle

\section*{{1. Run \& Assay Metadata}}
\begin{{tabular}}{{p{{3.8cm}}p{{13.2cm}}}}
\toprule
\textbf{{Parameter}} & \textbf{{Value}} \\
\midrule
Operator & {tex_escape(format_meta_value(operator))} \\
Experiment / Run & {tex_escape(format_meta_value(meta.get('experiment_id')))} ({tex_escape(format_meta_value(meta.get('run_id')))}) \\
Date Made / Updated & {tex_escape(format_meta_value(meta.get('date_made')))} / {tex_escape(format_meta_value(meta.get('date_updated')))} \\
Instrument & {tex_escape(format_meta_value(meta.get('instrument')))} \\
Plate Format & {tex_escape(format_meta_value(meta.get('plate_format')))} ({len(wells_df)} wells populated) \\
Software & {tex_escape(_meta_disp(meta, 'software'))} \\
Thermal Protocol & {tex_escape(_meta_disp(meta, 'thermal_protocol'))} (Lid: {lid_tex}) \\
Baseline / Cq Method & {tex_escape(_meta_disp(meta, 'bg_method'))} / {tex_escape(_meta_disp(meta, 'cq_method'))} \\
{read_step_tex}{anneal_note_tex}\bottomrule
\end{{tabular}}

{recipe_section}{cycle_tex}

\clearpage
\section*{{3. Summary of Results}}
\footnotesize
\begin{{longtable}}{{{sum_spec}}}
\toprule
{sum_hdr}
\midrule
\endhead
{chr(10).join(rows_tex)}
\bottomrule
\end{{longtable}}
\normalsize

\section*{{4. Graphical Overview}}
\begin{{center}}
\includegraphics[width=0.98\textwidth]{{{png_cq}}}
\end{{center}}{ctrl_figs_tex}

\clearpage
\section*{{5. Individual Target \& Temperature Plots}}
{chr(10).join(oligo_figs)}
{quant_tex}
\clearpage
\section*{{6. QC \& Diagnostics}}
\begin{{itemize}}
  \item \textbf{{Total Wells}}: {n_amp_total}/{len(wells_df)} amplified ({100.0 * n_amp_total / max(1, len(wells_df)):.1f}\% call rate).
  \item \textbf{{Replicate Variation Callouts}}: {len(qc_flags)}/{len(summary_df)} conditions flagged for wide Cq spread (SD $\ge$ {thresholds.cq_sd_flag:.1f} or CV $\ge$ {thresholds.cq_cv_flag_pct:g}\%), Tm shifts (SD $>$ {thresholds.tm_sd_flag_c:.1f} $^\circ$C), or partial dropouts.
\end{{itemize}}
{qc_table}
{cls_tex}{cv_tex}{tel_tex}{footer_tex}
\end{{document}}
"""
    return compile_tex_to_pdf(base_name, tex_src, latex_dir, pdf_dir, written_files=written_files)
