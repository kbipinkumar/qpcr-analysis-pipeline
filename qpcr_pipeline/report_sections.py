"""Helper formatting and pdflatex compilation for Markdown/LaTeX reports."""

import logging
import subprocess
from pathlib import Path
from typing import Dict, List, Optional

from qpcr_pipeline.io_utils import format_meta_value

logger = logging.getLogger("qpcr_pipeline")


def tex_escape(s: str) -> str:
    """Escape LaTeX special characters and common scientific symbols."""
    s = str(s)
    repls = [
        ("\\", r"\textbackslash{}"),
        ("&", r"\&"),
        ("%", r"\%"),
        ("$", r"\$"),
        ("#", r"\#"),
        ("_", r"\_"),
        ("{", r"\{"),
        ("}", r"\}"),
        ("~", r"\textasciitilde{}"),
        ("^", r"\textasciicircum{}"),
        ("°", r"$^\circ$"),
        ("±", r"$\pm$"),
        ("µ", r"$\mu$"),
        ("Δ", r"$\Delta$"),
        ("→", r"$\rightarrow$"),
        ("—", r"---"),
    ]
    for k, v in repls:
        s = s.replace(k, v)
    return s


def _meta_disp(meta: Dict, key: str) -> str:
    val = meta.get(key)
    if val is not None and str(val).strip():
        return format_meta_value(val)
    if (meta.get("_sources") or {}).get(key) == "not_parsed":
        return "not parsed"
    return "not recorded"


def build_tex_recipe_section(recipe_cols: List[str], recipe_rows: List[List[str]], total_vol: str) -> str:
    if not (recipe_cols and recipe_rows):
        return ""
    wide = len(recipe_cols) > 6
    if wide:
        n_data = len(recipe_cols) - 1
        col_cm = max(1.0, (17.5 - 2.4 - 0.18 * n_data) / n_data)
        col_spec = "@{}l" + (f">{{\\centering\\arraybackslash}}p{{{col_cm:.2f}cm}}" * n_data) + "@{}"
        hdr_cells = []
        for c in recipe_cols:
            wrapped = tex_escape(c).replace("-", "-\\hspace{0pt}").replace("(", "\\hspace{0pt}(")
            hdr_cells.append(f"\\textbf{{{wrapped}}}")
        hdr_tex = " & ".join(hdr_cells) + " \\\\"
        font_open = "\\begingroup\\setlength{\\tabcolsep}{2.5pt}\\fontsize{6}{7.5}\\selectfont\n"
        font_close = "\n\\endgroup\n"
    else:
        col_spec = "@{}l" + "c" * (len(recipe_cols) - 1) + "@{}"
        hdr_tex = " & ".join(f"\\textbf{{{tex_escape(c)}}}" for c in recipe_cols) + " \\\\"
        font_open = "\\footnotesize\n"
        font_close = "\n\\normalsize\n"
    r_lines = []
    for i, r in enumerate(recipe_rows):
        esc = [tex_escape(x) for x in r]
        if i == len(recipe_rows) - 1:
            r_lines.append("\\midrule\n" + " & ".join(f"\\textbf{{{x}}}" for x in esc) + " \\\\")
        else:
            r_lines.append(" & ".join(esc) + " \\\\")
    vol_lbl = f" ({tex_escape(total_vol)} $\\mu$L / reaction)" if total_vol else ""
    return (
        f"\\section*{{2. PCR Reaction Setup Recipe{vol_lbl}}}\n"
        f"{font_open}\\begin{{tabular}}{{{col_spec}}}\n\\toprule\n{hdr_tex}\n\\midrule\n"
        + "\n".join(r_lines)
        + f"\n\\bottomrule\n\\end{{tabular}}{font_close}"
    )


def compile_tex_to_pdf(
    base_name: str,
    tex_src: str,
    latex_dir: Path,
    pdf_dir: Path,
    written_files: Optional[List[Path]] = None,
) -> Optional[Path]:
    tex_path = latex_dir / f"{base_name}.tex"
    tex_path.write_text(tex_src, encoding="utf-8")
    if written_files is not None:
        written_files.append(tex_path)

    pdf_path = pdf_dir / f"{base_name}.pdf"
    pdf_ok = False
    try:
        last_res = None
        for _ in range(2):
            last_res = subprocess.run(
                ["pdflatex", "-interaction=nonstopmode", "-output-directory", str(pdf_dir), str(tex_path)],
                capture_output=True, text=True,
            )
        if last_res is not None and last_res.returncode == 0 and pdf_path.exists():
            pdf_ok = True
        elif last_res is not None:
            tail = [ln.strip() for ln in (last_res.stdout or last_res.stderr or "").splitlines() if ln.strip()][-5:]
            detail = f" ({' | '.join(tail)})" if tail else ""
            logger.warning("pdflatex failed (exit code %s); PDF output was not generated.%s", last_res.returncode, detail)
    except FileNotFoundError:
        logger.warning("pdflatex not found; PDF compilation skipped.")

    if pdf_ok and written_files is not None:
        written_files.append(pdf_path)

    cleanup_exts = (".aux", ".log", ".out") if pdf_ok else (".aux", ".out")
    for ext in cleanup_exts:
        aux = pdf_dir / f"{base_name}{ext}"
        if aux.exists():
            aux.unlink()
    return pdf_path if pdf_ok else None


def format_crossval_md(cv: Optional[Dict]) -> List[str]:
    if not cv:
        return []
    dcq_max = "n/a" if cv["max_abs_dcq"] is None else f"{cv['max_abs_dcq']:.4f}"
    dcq_mean = "n/a" if cv["mean_abs_dcq"] is None else f"{cv['mean_abs_dcq']:.4f}"
    dtm_med = "n/a" if cv["median_abs_dtm"] is None else f"{cv['median_abs_dtm']:.2f}"
    dtm_max = "n/a" if cv["max_abs_dtm"] is None else f"{cv['max_abs_dtm']:.2f}"
    tol_str = "none (report only)" if cv["tolerance"] is None else f"{cv['tolerance']:g}"
    return [
        "",
        "### RDML Cross-Validation",
        "",
        f"- **Verdict**: {cv['verdict']} (tolerance: {tol_str})",
        f"- **Reactions**: EDS={cv['eds_reactions']}, RDML={cv['rdml_reactions']}; cycles: EDS={cv['eds_n_cycles']}, RDML={cv['rdml_n_cycles']}",
        f"- **EDS-only wells**: {', '.join(cv['eds_only_wells']) or 'none'}; **RDML-only wells**: {', '.join(cv['rdml_only_wells']) or 'none'}",
        f"- **Label mismatches**: {', '.join(cv['label_mismatch_wells']) or 'none'}; **Discordant Cq calls**: {', '.join(cv['discordant_wells']) or 'none'}",
        f"- **|ΔCq| (n={cv['both_cq_count']})**: max={dcq_max}, mean={dcq_mean}",
        f"- **Informational |ΔTm| (°C)**: median={dtm_med}, max={dtm_max}",
    ]


def format_crossval_tex(cv: Optional[Dict]) -> str:
    if not cv:
        return ""
    dcq_max = "n/a" if cv["max_abs_dcq"] is None else f"{cv['max_abs_dcq']:.4f}"
    dcq_mean = "n/a" if cv["mean_abs_dcq"] is None else f"{cv['mean_abs_dcq']:.4f}"
    dtm_med = "n/a" if cv["median_abs_dtm"] is None else f"{cv['median_abs_dtm']:.2f}"
    dtm_max = "n/a" if cv["max_abs_dtm"] is None else f"{cv['max_abs_dtm']:.2f}"
    tol_str = "none (report only)" if cv["tolerance"] is None else f"{cv['tolerance']:g}"
    return (
        "\n\\subsection*{RDML Cross-Validation}\n\\begin{itemize}\n"
        f"  \\item \\textbf{{Verdict}}: {tex_escape(cv['verdict'])} (tolerance: {tex_escape(tol_str)})\n"
        f"  \\item \\textbf{{Reactions}}: EDS={cv['eds_reactions']}, RDML={cv['rdml_reactions']}; cycles: EDS={cv['eds_n_cycles']}, RDML={cv['rdml_n_cycles']}\n"
        f"  \\item \\textbf{{Well Differences}}: EDS-only={tex_escape(', '.join(cv['eds_only_wells']) or 'none')}; RDML-only={tex_escape(', '.join(cv['rdml_only_wells']) or 'none')}\n"
        f"  \\item \\textbf{{Mismatches / Discordant}}: labels={tex_escape(', '.join(cv['label_mismatch_wells']) or 'none')}; discordant={tex_escape(', '.join(cv['discordant_wells']) or 'none')}\n"
        f"  \\item \\textbf{{$|\\Delta Cq|$ (n={cv['both_cq_count']})}}: max={dcq_max}, mean={dcq_mean}; informational $|\\Delta T_m|$: median={dtm_med}, max={dtm_max} $^\\circ$C\n"
        "\\end{itemize}\n"
    )


def format_telemetry_md(tel: Optional[Dict]) -> List[str]:
    if not tel:
        return []
    cov = tel.get("cover_temp_c") or {}
    cov_str = f"median={cov['median']} °C (min={cov['min']}, max={cov['max']})" if cov else "n/a"
    dur = f"{tel['duration_seconds']} s" if tel.get("duration_seconds") is not None else "n/a"
    diff = f"{tel['max_abs_sample_block_diff_c']} °C" if tel.get("max_abs_sample_block_diff_c") is not None else "n/a"
    return [
        "",
        "### Instrument Telemetry (`qslib`)",
        "",
        f"- **qslib Version**: {tel.get('qslib_version') or 'unknown'}",
        f"- **Active Window**: {tel.get('activestarttime') or 'n/a'} to {tel.get('activeendtime') or 'n/a'} (duration: {dur})",
        f"- **Cover Temperature**: {cov_str}",
        f"- **Max |Sample - Block| Temp**: {diff}",
        f"- **Stages / Events / Filter Rows**: {len(tel.get('stages') or [])} stages, {tel.get('event_count') if tel.get('event_count') is not None else 'n/a'} events, {tel.get('filter_data_rows') if tel.get('filter_data_rows') is not None else 'n/a'} filter rows",
    ]


def format_telemetry_tex(tel: Optional[Dict]) -> str:
    if not tel:
        return ""
    cov = tel.get("cover_temp_c") or {}
    cov_str = f"median={cov['median']} $^\\circ$C (min={cov['min']}, max={cov['max']})" if cov else "n/a"
    dur = f"{tel['duration_seconds']} s" if tel.get("duration_seconds") is not None else "n/a"
    diff = f"{tel['max_abs_sample_block_diff_c']} $^\\circ$C" if tel.get("max_abs_sample_block_diff_c") is not None else "n/a"
    return (
        "\n\\subsection*{Instrument Telemetry (qslib)}\n\\begin{itemize}\n"
        f"  \\item \\textbf{{qslib Version}}: {tex_escape(tel.get('qslib_version') or 'unknown')}\n"
        f"  \\item \\textbf{{Active Window}}: {tex_escape(tel.get('activestarttime') or 'n/a')} to {tex_escape(tel.get('activeendtime') or 'n/a')} (duration: {tex_escape(dur)})\n"
        f"  \\item \\textbf{{Cover Temperature}}: {cov_str}\n"
        f"  \\item \\textbf{{Max $|$Sample $-$ Block$|$}}: {diff}\n"
        f"  \\item \\textbf{{Stages / Events / Filter Rows}}: {len(tel.get('stages') or [])} stages, {tel.get('event_count') if tel.get('event_count') is not None else 'n/a'} events, {tel.get('filter_data_rows') if tel.get('filter_data_rows') is not None else 'n/a'} filter rows\n"
        "\\end{itemize}\n"
    )
