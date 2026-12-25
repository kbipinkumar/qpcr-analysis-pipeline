"""Structured Typst report generation for qPCR and oligo fluorescence runs."""

from pathlib import Path
import platform
from typing import Any, Dict, List, Optional

import matplotlib
import numpy as np
import openpyxl
import pandas as pd
import pptx

from qpcr_pipeline.io_utils import format_meta_value, safe_filename_part, unique_temps_sorted
from qpcr_pipeline.report_sections import _meta_disp
from qpcr_pipeline.target_report_sections import format_target_assignments_typst
from qpcr_pipeline.thresholds import DEFAULT_THRESHOLDS, QCThresholds
from qpcr_pipeline.typst_helpers import (
    build_typst_preamble,
    build_typst_recipe_section,
    compile_typst_to_pdf,
    format_crossval_typst,
    format_quant_typst,
    format_telemetry_typst,
    typst_escape,
    typst_image_path,
    typst_table,
)


def _fmt_oligo_num(val: Any, fmt: str = ",.0f") -> str:
    if val is None or pd.isna(val):
        return "—"
    return format(float(val), fmt)


def build_qpcr_typst_and_pdf(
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
    typst_dir: Path,
    pdf_dir: Path,
    out_root: Path,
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
    """Generate structured Typst report and compile to PDF using upstream ``typst`` CLI."""
    date_disp = run_date or format_meta_value(meta.get("date_made"), "")[:10] or "not recorded"
    lid_val = format_meta_value(meta.get("lid_temp_c"), "")
    lid_str = f"{lid_val} °C" if lid_val else "not recorded"
    is_gradient = summary_df["Annealing_Temp_C"].dropna().nunique() > 1
    subtitle = "Gradient qPCR Analysis Summary" if is_gradient else "qPCR Analysis Summary"

    meta_rows = [
        ["Operator", format_meta_value(operator)],
        ["Experiment / Run", f"{format_meta_value(meta.get('experiment_id'))} ({format_meta_value(meta.get('run_id'))})"],
        ["Date Made / Updated", f"{format_meta_value(meta.get('date_made'))} / {format_meta_value(meta.get('date_updated'))}"],
        ["Instrument", format_meta_value(meta.get("instrument"))],
        ["Plate Format", f"{format_meta_value(meta.get('plate_format'))} ({len(wells_df)} wells populated)"],
        ["Software", _meta_disp(meta, "software")],
        ["Thermal Protocol", f"{_meta_disp(meta, 'thermal_protocol')} (Lid: {lid_str})"],
        ["Baseline / Cq Method", f"{_meta_disp(meta, 'bg_method')} / {_meta_disp(meta, 'cq_method')}"],
    ]
    if design_info.get("master_mix"):
        meta_rows.append(["Master Mix", str(design_info["master_mix"])])
    if design_info.get("template_input"):
        meta_rows.append(["Template Input", str(design_info["template_input"])])
    if meta.get("read_step_temp_c") is not None:
        meta_rows.append(["Read Step Temp (°C)", str(meta["read_step_temp_c"])])
    if (meta.get("_sources") or {}).get("annealing_temp_c") == "assumed":
        meta_rows.append(["Annealing Temp Note", "linear gradient across rows, orientation unverified"])

    meta_table = typst_table(
        ["Parameter", "Value"],
        meta_rows,
        columns="(4.2cm, 1fr)",
        align="(left, left)",
        font_size="8.5pt",
    )

    if target_assignments:
        recipe_section = format_target_assignments_typst(target_assignments, enriched_summary_df, typst_table)
    else:
        recipe_section = build_typst_recipe_section(recipe_cols, recipe_rows, total_vol)
    cycle_section = (
        f"\n= Thermal protocol\n"
        f'#align(center)[#image({typst_image_path(cycle_diagram_png, out_root)}, width: 95%, height: 75%, fit: "contain")]\n'
        if cycle_diagram_png is not None
        else ""
    )

    has_cls = "Target_Classification" in summary_df.columns
    sum_headers = ["Oligo", "Temp", "Template", "Amp %", "Cq (Mean ± SD)", "Melt Curve Analysis"]
    sum_cols_list = ["1.2fr", "auto", "0.9fr", "auto", "1.1fr", "2.2fr"]
    sum_align_list = ["left", "center", "left", "center", "center", "left"]
    if include_specificity:
        sum_headers.append("Specificity")
        sum_cols_list.append("1.3fr")
        sum_align_list.append("left")
    if has_cls:
        sum_headers.append("Classification")
        sum_cols_list.append("1fr")
        sum_align_list.append("left")

    sum_rows: List[List[str]] = []
    for _, r in summary_df.iterrows():
        sd_str = "n/a" if pd.isna(r["SD_Cq"]) else f"{r['SD_Cq']:.2f}"
        cq_str = "Undetermined" if pd.isna(r["Mean_Cq"]) else f"{r['Mean_Cq']:.2f} ± {sd_str} ({r['Replicates_Amplified']})"
        t_disp = "n/a" if pd.isna(r["Annealing_Temp_C"]) else f"{r['Annealing_Temp_C']} °C"
        row_cells = [
            str(r["Oligo_Combination"]),
            t_disp,
            str(r["Template"]),
            f"{r['Amp_Pct']:.0f}%",
            cq_str,
            str(r["Melt_Curve_Analysis"]),
        ]
        if include_specificity:
            row_cells.append(str(r["Specificity_Assessment"]))
        if has_cls:
            row_cells.append(str(r["Target_Classification"]))
        sum_rows.append(row_cells)

    sum_table = typst_table(
        sum_headers,
        sum_rows,
        columns="(" + ", ".join(sum_cols_list) + ")",
        align="(" + ", ".join(sum_align_list) + ")",
        font_size="7.5pt",
    )

    cq_png = png_dir / f"{base_name} - Cq_Comparison.png"
    ctrl_figs = "".join(
        f'#align(center)[#image({typst_image_path(p, out_root)}, width: 95%, height: 75%, fit: "contain")]\n'
        for p in (control_chart_pngs or [])
    )

    oligo_figs: List[str] = []
    for oligo in list(dict.fromkeys(wells_df["Oligo_Combination"])):
        sub_o = wells_df[wells_df["Oligo_Combination"] == oligo]
        oligo_figs.append(f"== {typst_escape(oligo)}\n")
        for temp in unique_temps_sorted(sub_o["Annealing_Temp_C"]):
            sub_t = sub_o[sub_o["Annealing_Temp_C"].isna()] if pd.isna(temp) else sub_o[sub_o["Annealing_Temp_C"] == temp]
            sub_t = sub_t.sort_values(["Template", "Column"])
            row_ch = sub_t["Row"].iloc[0]
            t_str = "na" if pd.isna(temp) else (f"{int(temp)}" if float(temp).is_integer() else f"{temp}")
            t_hdr = "n/a" if pd.isna(temp) else f"{t_str}.0 °C"
            safe_oligo = safe_filename_part(oligo)
            p_amp = png_dir / f"{base_name} - {safe_oligo}_{t_str}C_Row{row_ch}_amp.png"
            p_melt = png_dir / f"{base_name} - {safe_oligo}_{t_str}C_Row{row_ch}_melt.png"
            oligo_figs.append(
                f"=== {typst_escape(oligo)} — {typst_escape(t_hdr)} (Row {typst_escape(row_ch)})\n"
                "#grid(\n"
                "  columns: (1fr, 1fr),\n"
                "  column-gutter: 8pt,\n"
                f'  image({typst_image_path(p_amp, out_root)}, width: 100%, height: 35%, fit: "contain"),\n'
                f'  image({typst_image_path(p_melt, out_root)}, width: 100%, height: 35%, fit: "contain"),\n'
                ")\n"
            )

    qc_table = ""
    if qc_flags:
        qc_rows = [
            [
                str(q["Oligo"]),
                "—" if q["Temp"] in (None, "—") else f"{q['Temp']} °C",
                str(q["Template"]),
                str(q["Flag"]),
            ]
            for q in qc_flags
        ]
        qc_table = typst_table(
            ["Oligo", "Temp", "Template", "QC Callout"],
            qc_rows,
            columns="(1.2fr, auto, 1fr, 3fr)",
            align="(left, center, left, left)",
            font_size="7.5pt",
        )

    cls_section = ""
    if has_cls:
        cls_rows = [[str(lbl), str(int(cnt))] for lbl, cnt in summary_df["Target_Classification"].value_counts().items()]
        cls_section = "\n== Target Classification Counts\n" + typst_table(
            ["Classification", "Count"],
            cls_rows,
            columns="(auto, auto)",
            align="(left, center)",
            font_size="8pt",
        )

    quant_section = format_quant_typst(curve_df, lod_df, quant_pngs or [], out_root)
    cv_section = format_crossval_typst(crossval_summary)
    tel_section = format_telemetry_typst(telemetry_summary)

    n_amp_total = int(wells_df["Amplified"].sum())
    call_rate = 100.0 * n_amp_total / max(1, len(wells_df))
    footer_block = (
        f"\n#v(10pt)\n#line(length: 100%, stroke: 0.4pt + luma(180))\n"
        f"#text(size: 7.5pt, style: \"italic\", fill: luma(80))[{typst_escape(provenance_footer)}]\n"
        if provenance_footer
        else ""
    )

    preamble = build_typst_preamble(
        exp_title,
        subtitle,
        format_meta_value(operator),
        format_meta_value(meta.get("plate_format")),
        date_disp,
    )
    typ_src = (
        preamble
        + "\n= 1. Run & Assay Metadata\n"
        + meta_table
        + recipe_section
        + cycle_section
        + "\n#pagebreak()\n= 3. Summary of Results\n"
        + sum_table
        + "\n= 4. Graphical Overview\n"
        + f'#align(center)[#image({typst_image_path(cq_png, out_root)}, width: 95%, height: 75%, fit: "contain")]\n'
        + ctrl_figs
        + "\n#pagebreak()\n= 5. Individual Target & Temperature Plots\n"
        + "\n".join(oligo_figs)
        + quant_section
        + "\n#pagebreak()\n= 6. QC & Diagnostics\n"
        + f"- *Total Wells*: {n_amp_total}/{len(wells_df)} amplified ({call_rate:.1f}% call rate).\n"
        + (
            f"- *Replicate Variation Callouts*: {len(qc_flags)}/{len(summary_df)} conditions flagged "
            f"for wide Cq spread (SD ≥ {thresholds.cq_sd_flag:.1f} or CV ≥ {thresholds.cq_cv_flag_pct:g}%), "
            f"Tm shifts (SD > {thresholds.tm_sd_flag_c:.1f} °C), or partial dropouts.\n\n"
        )
        + qc_table
        + cls_section
        + cv_section
        + tel_section
        + footer_block
    )
    return compile_typst_to_pdf(base_name, typ_src, typst_dir, pdf_dir, out_root, written_files=written_files)


def _split_tables_typst(summary_df: pd.DataFrame, has_quencher: bool) -> str:
    blocks: List[str] = []
    reads = summary_df[["Read_Index", "Read_Label"]].drop_duplicates().sort_values("Read_Index")
    for _, rk in reads.iterrows():
        ri = int(rk["Read_Index"])
        sub = summary_df[summary_df["Read_Index"] == ri]
        headers = ["Dye", "Target", "Sample", "n", "Mean ± SD", "CV %", "F/F₀", "ΔF"]
        cols = ["auto", "1fr", "1.3fr", "auto", "1.2fr", "auto", "auto", "auto"]
        align = ["left", "left", "left", "center", "right", "right", "right", "right"]
        if has_quencher:
            headers.append("Quench %")
            cols.append("auto")
            align.append("right")
        rows: List[List[str]] = []
        for _, r in sub.iterrows():
            cv_s = "—" if pd.isna(r["CV_Pct"]) else f"{r['CV_Pct']:.1f}%"
            rat_s = "—" if pd.isna(r["Ratio_vs_Oligo"]) else f"{r['Ratio_vs_Oligo']:.2f}x"
            cells = [
                str(r["Dye"]),
                str(r["Target"]),
                str(r.get("Condition") or r["Sample_Name"]),
                str(int(r["N"])),
                f"{_fmt_oligo_num(r['Mean'])} ± {_fmt_oligo_num(r['SD'])}",
                cv_s,
                rat_s,
                _fmt_oligo_num(r["Delta_vs_Oligo"]),
            ]
            if has_quencher:
                qe = r.get("Quenching_Eff_Pct")
                cells.append("—" if pd.isna(qe) else f"{float(qe):.1f}%")
            rows.append(cells)
        blocks.append(f"== {typst_escape(rk['Read_Label'])}\n")
        blocks.append(typst_table(
            headers,
            rows,
            columns="(" + ", ".join(cols) + ")",
            align="(" + ", ".join(align) + ")",
            font_size="7.5pt",
        ))
    return "\n".join(blocks)


def build_oligo_typst_and_pdf(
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
    typst_dir: Path,
    pdf_dir: Path,
    out_root: Path,
    *,
    has_quencher: bool,
    plot_paths: Dict[str, Optional[Path]],
    provenance_footer: str = "",
    written_files: Optional[List[Path]] = None,
) -> Optional[Path]:
    """Generate structured Typst report and compile PDF for oligo fluorescence acquisitions."""
    n_assigned = int(df_wells.loc[df_wells["Assigned"], "Well"].nunique()) if not df_wells.empty else 0
    date_disp = run_date or format_meta_value(meta.get("date_made"), "")[:10] or "not recorded"
    reads_str = " → ".join(r["label"] for r in (meta.get("reads") or []))

    meta_rows = [
        ["Source File", f"{base_name}.eds"],
        [
            "Instrument",
            f"{format_meta_value(meta.get('instrument'))} (SN {format_meta_value(meta.get('instrument_serial'))}, FW {format_meta_value(meta.get('firmware'))})",
        ],
        ["Plate", f"{format_meta_value(meta.get('plate_format'))} ({n_assigned} assigned wells)"],
        ["Dyes / Passive Ref", f"{', '.join(meta.get('active_dyes') or [])} / {format_meta_value(meta.get('passive_reference'))}"],
        ["Thermal Reads", reads_str],
    ]
    meta_table = typst_table(
        ["Parameter", "Value"],
        meta_rows,
        columns="(4.2cm, 1fr)",
        align="(left, left)",
        font_size="8.5pt",
    )
    recipe_section = build_typst_recipe_section(recipe_cols, recipe_rows, total_vol)
    split_section = _split_tables_typst(summary_primary, has_quencher)

    figs_parts: List[str] = []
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
            figs_parts.append(
                f"== {typst_escape(title)}\n"
                f'#align(center)[#image({typst_image_path(p, out_root)}, width: 95%, height: 75%, fit: "contain")]\n'
            )

    sw_line = (
        f"Python {platform.python_version()}, numpy {np.__version__}, pandas {pd.__version__}, "
        f"matplotlib {matplotlib.__version__}, openpyxl {openpyxl.__version__}, python-pptx {pptx.__version__}."
    )
    footer_block = (
        f"\n#v(8pt)\n#line(length: 100%, stroke: 0.4pt + luma(180))\n"
        f"#text(size: 7.5pt, style: \"italic\", fill: luma(80))[{typst_escape(provenance_footer)}]\n"
        if provenance_footer
        else ""
    )

    preamble = build_typst_preamble(
        exp_title,
        "Oligo Fluorescence Acquisition Analysis",
        format_meta_value(operator),
        format_meta_value(meta.get("plate_format")),
        date_disp,
    )
    typ_src = (
        preamble
        + "\n= Experimental Setup & Instrument Metadata\n"
        + meta_table
        + recipe_section
        + "\n= Stage-Wise Fluorescence Summary\n"
        + split_section
        + "\n#pagebreak()\n= Graphical Overview\n"
        + "\n".join(figs_parts)
        + "\n= EDS Extraction Methodology & Software Versions\n"
        + "- Read-only ZIP extraction of QuantStudio multicomponent dye signals at discrete `QUANT` hold steps (non-qPCR mode; melt/Cq excluded).\n"
        + f"- {typst_escape(sw_line)}\n"
        + footer_block
    )
    return compile_typst_to_pdf(base_name, typ_src, typst_dir, pdf_dir, out_root, written_files=written_files)
