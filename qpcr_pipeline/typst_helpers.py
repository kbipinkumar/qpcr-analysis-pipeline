"""Low-level Typst formatting, compilation, and shared report sections."""

import logging
import os
from pathlib import Path
import shutil
import subprocess
from typing import Any, Dict, List, Optional

import pandas as pd

from qpcr_pipeline.io_utils import atomic_write_text

logger = logging.getLogger("qpcr_pipeline")

_TYPST_MARKUP_CHARS = ("\\", "/", "#", "$", "@", "*", "_", "<", ">", "[", "]", "`")


def typst_str(s: Any) -> str:
    """Return a double-quoted Typst string literal with backslash and quote escaping."""
    text = str(s).replace("\r\n", "\n").replace("\r", "\n")
    text = text.replace("\\", "\\\\").replace('"', '\\"')
    return f'"{text}"'


def typst_escape(s: Any) -> str:
    """Escape Typst markup-context special characters while preserving UTF-8 symbols."""
    text = str(s)
    for ch in _TYPST_MARKUP_CHARS:
        text = text.replace(ch, f"\\{ch}")
    return text


def typst_image_path(img_path: Path, out_root: Path) -> str:
    """Return a Typst string literal path relative to ``<out_root>/typst/`` for ``--root``."""
    typst_dir = (out_root / "typst").resolve()
    rel = os.path.relpath(img_path.resolve(), typst_dir).replace("\\", "/")
    return typst_str(rel)


def resolve_pdf_engine(requested: str) -> str:
    """Resolve ``--pdf-engine`` ('pdflatex', 'typst', or 'auto') to an effective engine."""
    if requested == "pdflatex":
        return "pdflatex"
    if requested == "typst":
        return "typst"
    if requested == "auto":
        if shutil.which("typst") is not None:
            return "typst"
        logger.warning("typst not found on PATH; falling back to pdflatex.")
        return "pdflatex"
    raise ValueError(f"Unsupported PDF engine: {requested!r}")


def compile_typst_to_pdf(
    base_name: str,
    typ_src: str,
    typst_dir: Path,
    pdf_dir: Path,
    out_root: Path,
    written_files: Optional[List[Path]] = None,
) -> Optional[Path]:
    """Write ``<base_name>.typ`` and compile it to PDF in a single pass via ``typst`` CLI."""
    typst_dir.mkdir(parents=True, exist_ok=True)
    pdf_dir.mkdir(parents=True, exist_ok=True)

    typ_path = typst_dir / f"{base_name}.typ"
    atomic_write_text(typ_path, typ_src)
    if written_files is not None:
        written_files.append(typ_path)

    pdf_path = pdf_dir / f"{base_name}.pdf"
    pdf_ok = False
    try:
        res = subprocess.run(
            ["typst", "compile", "--root", str(out_root), str(typ_path), str(pdf_path)],
            capture_output=True,
            text=True,
            check=False,
        )
        if res.returncode == 0 and pdf_path.exists():
            pdf_ok = True
        else:
            tail = [ln.strip() for ln in (res.stderr or res.stdout or "").splitlines() if ln.strip()][-5:]
            detail = f" ({' | '.join(tail)})" if tail else ""
            logger.warning("typst failed (exit code %s); PDF output was not generated.%s", res.returncode, detail)
    except FileNotFoundError:
        logger.warning("typst not found; PDF compilation skipped.")

    if pdf_ok and written_files is not None:
        written_files.append(pdf_path)
    return pdf_path if pdf_ok else None


def build_typst_preamble(
    title: str,
    subtitle: str,
    operator: str,
    plate_format: str,
    date_disp: str,
) -> str:
    """Return A4 Typst document preamble and centered title block."""
    return (
        "#set page(\n"
        '  paper: "a4",\n'
        "  margin: 0.6in,\n"
        "  footer: context [\n"
        "    #set text(size: 7.5pt, fill: luma(100))\n"
        "    #line(length: 100%, stroke: 0.3pt + luma(190))\n"
        "    #v(-4pt)\n"
        "    #grid(\n"
        "      columns: (1fr, 2fr, 1fr),\n"
        f"      align(left)[#({typst_str(date_disp)})],\n"
        f"      align(center)[#({typst_str(title)})],\n"
        '      align(right)[#counter(page).display("1 / 1", both: true)],\n'
        "    )\n"
        "  ],\n"
        ")\n"
        '#set text(font: ("New Computer Modern", "Libertinus Serif"), size: 9.5pt)\n'
        "#set heading(numbering: none)\n"
        "#set table(\n"
        "  inset: (x: 5pt, y: 4pt),\n"
        '  fill: (_, y) => if y == 0 { white } else if calc.odd(y) { rgb("#e8eff5") } else { white },\n'
        "  stroke: (_, y) => (\n"
        '    top: if y == 0 { 0.8pt + rgb("#1f2937") } else { 0pt },\n'
        '    bottom: if y == 0 { 0.6pt + rgb("#1f2937") } else { 0pt },\n'
        "  ),\n"
        ")\n"
        "#show heading.where(level: 1): it => {\n"
        "  v(8pt)\n"
        "  block(below: 5pt, text(size: 13pt, weight: \"bold\", it.body))\n"
        "}\n"
        "#show heading.where(level: 2): it => {\n"
        "  v(6pt)\n"
        "  block(below: 4pt, text(size: 10.5pt, weight: \"bold\", it.body))\n"
        "}\n"
        "#align(center)[\n"
        f"  #text(size: 17pt, weight: \"bold\")[{typst_escape(title)}]\n"
        f"  #v(2pt)\n  #text(size: 11pt, fill: luma(60))[{typst_escape(subtitle)}]\n"
        f"  #v(4pt)\n  #text(size: 9.5pt)[Operator: {typst_escape(operator)} | {typst_escape(plate_format)} | {typst_escape(date_disp)}]\n"
        "]\n"
        "#v(4pt)\n"
        "#line(length: 100%, stroke: 0.5pt + luma(160))\n"
    )


def typst_table(
    headers: List[str],
    rows: List[List[str]],
    columns: str,
    align: Optional[str] = None,
    bold_last_row: bool = False,
    font_size: str = "8.5pt",
    inset: Optional[str] = None,
    cell_overflow_break: bool = False,
) -> str:
    """Build a Typst ``#table`` with repeating header and safely escaped string cells."""
    def _hdr_text(text: str) -> str:
        if cell_overflow_break:
            text = text.replace("-", "-\u200b").replace("(", "\u200b(")
        return text

    hdr_cells = ", ".join(f"strong({typst_str(_hdr_text(h))})" for h in headers)
    body_lines: List[str] = []
    for idx, row in enumerate(rows):
        is_bold = bold_last_row and idx == len(rows) - 1
        if is_bold:
            cells = ", ".join(f"strong({typst_str(c)})" for c in row)
            body_lines.append(f"  table.hline(stroke: 0.5pt),\n  {cells},")
        else:
            cells = ", ".join(typst_str(c) for c in row)
            body_lines.append(f"  {cells},")
    align_arg = f"\n  align: {align}," if align else ""
    inset_arg = f"\n  inset: {inset}," if inset else ""
    body = "\n".join(body_lines)
    n_cols = len(headers)
    return (
        f"#text(size: {font_size})[\n"
        f"#table(\n"
        f"  columns: {columns},{align_arg}{inset_arg}\n"
        f'  table.vline(x: 0, stroke: 0.7pt + rgb("#1f2937")),\n'
        f'  table.vline(x: {n_cols}, stroke: 0.7pt + rgb("#1f2937")),\n'
        f"  table.header({hdr_cells}),\n"
        f"{body}\n"
        f'  table.hline(stroke: 0.8pt + rgb("#1f2937")),\n'
        f")\n]\n"
    )


def build_typst_recipe_section(recipe_cols: List[str], recipe_rows: List[List[str]], total_vol: str) -> str:
    """Return Typst section for the PCR reaction setup recipe."""
    if not (recipe_cols and recipe_rows):
        return ""
    n = len(recipe_cols)
    cols = "(" + ", ".join(["auto"] + ["1fr"] * (n - 1)) + ")" if n > 1 else "(1fr,)"
    align = "(" + ", ".join(["left"] + ["center"] * (n - 1)) + ")"
    if n >= 10:
        font_size = "5.8pt"
        inset = "(x: 2pt, y: 3pt)"
    elif n >= 7:
        font_size = "6.8pt"
        inset = "(x: 3pt, y: 3pt)"
    else:
        font_size = "8pt"
        inset = None
    vol_lbl = f" ({total_vol} µL / reaction)" if total_vol else ""
    tbl = typst_table(
        recipe_cols,
        recipe_rows,
        columns=cols,
        align=align,
        bold_last_row=True,
        font_size=font_size,
        inset=inset,
        cell_overflow_break=(n >= 7),
    )
    return f"= 2. PCR Reaction Setup Recipe{typst_escape(vol_lbl)}\n{tbl}\n"


def format_crossval_typst(cv: Optional[Dict]) -> str:
    """Return Typst subsection summarizing RDML cross-validation."""
    if not cv:
        return ""
    dcq_max = "n/a" if cv["max_abs_dcq"] is None else f"{cv['max_abs_dcq']:.4f}"
    dcq_mean = "n/a" if cv["mean_abs_dcq"] is None else f"{cv['mean_abs_dcq']:.4f}"
    dtm_med = "n/a" if cv["median_abs_dtm"] is None else f"{cv['median_abs_dtm']:.2f}"
    dtm_max = "n/a" if cv["max_abs_dtm"] is None else f"{cv['max_abs_dtm']:.2f}"
    tol_str = "none (report only)" if cv["tolerance"] is None else f"{cv['tolerance']:g}"
    return (
        "\n== RDML Cross-Validation\n"
        f"- *Verdict*: {typst_escape(cv['verdict'])} (tolerance: {typst_escape(tol_str)})\n"
        f"- *Reactions*: EDS={cv['eds_reactions']}, RDML={cv['rdml_reactions']}; cycles: EDS={cv['eds_n_cycles']}, RDML={cv['rdml_n_cycles']}\n"
        f"- *Well Differences*: EDS-only={typst_escape(', '.join(cv['eds_only_wells']) or 'none')}; RDML-only={typst_escape(', '.join(cv['rdml_only_wells']) or 'none')}\n"
        f"- *Mismatches / Discordant*: labels={typst_escape(', '.join(cv['label_mismatch_wells']) or 'none')}; discordant={typst_escape(', '.join(cv['discordant_wells']) or 'none')}\n"
        f"- *|ΔCq| (n={cv['both_cq_count']})*: max={dcq_max}, mean={dcq_mean}; informational |ΔTm|: median={dtm_med}, max={dtm_max} °C\n"
    )


def format_telemetry_typst(tel: Optional[Dict]) -> str:
    """Return Typst subsection summarizing optional qslib instrument telemetry."""
    if not tel:
        return ""
    cov = tel.get("cover_temp_c") or {}
    cov_str = f"median={cov['median']} °C (min={cov['min']}, max={cov['max']})" if cov else "n/a"
    dur = f"{tel['duration_seconds']} s" if tel.get("duration_seconds") is not None else "n/a"
    diff = f"{tel['max_abs_sample_block_diff_c']} °C" if tel.get("max_abs_sample_block_diff_c") is not None else "n/a"
    return (
        "\n== Instrument Telemetry (qslib)\n"
        f"- *qslib Version*: {typst_escape(tel.get('qslib_version') or 'unknown')}\n"
        f"- *Active Window*: {typst_escape(tel.get('activestarttime') or 'n/a')} to {typst_escape(tel.get('activeendtime') or 'n/a')} (duration: {typst_escape(dur)})\n"
        f"- *Cover Temperature*: {typst_escape(cov_str)}\n"
        f"- *Max |Sample − Block|*: {typst_escape(diff)}\n"
        f"- *Stages / Events / Filter Rows*: {len(tel.get('stages') or [])} stages, {tel.get('event_count') if tel.get('event_count') is not None else 'n/a'} events, {tel.get('filter_data_rows') if tel.get('filter_data_rows') is not None else 'n/a'} filter rows\n"
    )


def _fmt_quant_num(val: Any, fmt: str = ".3g") -> str:
    if val is None or pd.isna(val):
        return "N/A"
    return f"{float(val):{fmt}}"


def format_quant_typst(
    curve_df: Optional[pd.DataFrame],
    lod_df: Optional[pd.DataFrame],
    quant_pngs: List[Path],
    out_root: Path,
) -> str:
    """Return Typst section for quantitative standard-curve and LoB/LoD/LoQ outputs."""
    if (curve_df is None or curve_df.empty) and (lod_df is None or lod_df.empty):
        return ""
    parts = ["\n#pagebreak()\n= Quantitative Standard Curve & Sensitivity Analysis\n"]
    if curve_df is not None and not curve_df.empty:
        c_rows = []
        for _, r in curve_df.iterrows():
            t_disp = "n/a" if pd.isna(r["Annealing_Temp_C"]) else f"{r['Annealing_Temp_C']:g} °C"
            c_rows.append([
                str(r["Oligo_Combination"]),
                t_disp,
                str(r["Curve_ID"]),
                str(r["Conc_Unit"] or "n/a"),
                _fmt_quant_num(r["Slope"], ".2f"),
                _fmt_quant_num(r["R_Squared"], ".4f"),
                _fmt_quant_num(r["Efficiency_Pct"], ".1f"),
                f"{int(r['N_Levels'])} ({int(r['N_Wells_Fit'])})",
                str(r["Status"]),
            ])
        parts.append("== Standard Curve Regression\n")
        parts.append(typst_table(
            ["Oligo", "Temp", "Curve_ID", "Unit", "Slope", "R²", "Eff %", "N", "Status"],
            c_rows,
            columns="(1.4fr, auto, 1.1fr, auto, auto, auto, auto, auto, 1fr)",
            align="(left, center, left, left, center, center, center, center, left)",
            font_size="7.5pt",
        ))

    if lod_df is not None and not lod_df.empty:
        l_rows = []
        for _, r in lod_df.iterrows():
            t_disp = "n/a" if pd.isna(r["Annealing_Temp_C"]) else f"{r['Annealing_Temp_C']:g} °C"
            l_rows.append([
                str(r["Oligo_Combination"]),
                t_disp,
                str(r["Curve_ID"]),
                str(r["Conc_Unit"] or "n/a"),
                _fmt_quant_num(r["LoB"]),
                _fmt_quant_num(r["LoD_EP17"]),
                str(r["LoD_EP17_Method"]),
                _fmt_quant_num(r["LoD_Probit"]),
                str(r["Probit_Status"]),
                _fmt_quant_num(r["LoQ"]),
            ])
        parts.append("\n== LoB, LoD, & LoQ Summary (CLSI EP17-A2 / Probit)\n")
        parts.append(typst_table(
            ["Oligo", "Temp", "Curve_ID", "Unit", "LoB", "LoD (EP17)", "Method", "LoD (Probit)", "Probit", "LoQ"],
            l_rows,
            columns="(1.2fr, auto, 1fr, auto, auto, auto, 1.2fr, auto, 0.9fr, auto)",
            align="(left, center, left, left, center, center, left, center, left, center)",
            font_size="7pt",
        ))

    for p in quant_pngs:
        parts.append(
            f'\n#align(center)[#image({typst_image_path(p, out_root)}, width: 92%, height: 75%, fit: "contain")]\n'
        )
    return "".join(parts)
