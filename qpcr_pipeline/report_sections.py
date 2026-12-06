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
    col_spec = "@{}l" + "c" * (len(recipe_cols) - 1) + "@{}"
    hdr_tex = " & ".join(f"\\textbf{{{tex_escape(c)}}}" for c in recipe_cols) + " \\\\"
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
        f"\\footnotesize\n\\begin{{tabular}}{{{col_spec}}}\n\\toprule\n{hdr_tex}\n\\midrule\n"
        + "\n".join(r_lines)
        + "\n\\bottomrule\n\\end{tabular}\n\\normalsize\n"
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
