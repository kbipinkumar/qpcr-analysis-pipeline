"""Command-line entry point (`qpcr-analyze`) for unified qPCR analysis."""

import argparse
import json
import sys
from pathlib import Path
from typing import Optional

import pandas as pd

from qpcr_pipeline.design_parser import parse_md_design, parse_run_name, parse_xlsx_recipe
from qpcr_pipeline.eds_parser import parse_eds
from qpcr_pipeline.errors import InputError
from qpcr_pipeline.plotting import get_sample_color_map, plot_cq_comparison, plot_oligo_combined
from qpcr_pipeline.pptx_builder import build_pptx
from qpcr_pipeline.qc_metrics import build_summary_and_qc
from qpcr_pipeline.rdml_parser import parse_rdml
from qpcr_pipeline.report_writer import build_latex_and_pdf, build_markdown


def auto_discover(input_path: Path, ext: str) -> Optional[Path]:
    """Find companion file with matching stem, or single matching file in same directory."""
    candidate = input_path.with_suffix(ext)
    if candidate.exists():
        return candidate
    matches = sorted(input_path.parent.glob(f"*{ext}"))
    return matches[0] if len(matches) == 1 else None


def _run(args: argparse.Namespace) -> None:
    in_path = Path(args.input_file).resolve()
    base_name = in_path.stem
    run_date, exp_title = parse_run_name(base_name)

    md_path = Path(args.md).resolve() if args.md else auto_discover(in_path, ".md")
    xlsx_path = Path(args.xlsx).resolve() if args.xlsx else auto_discover(in_path, ".xlsx")
    pptx_tmpl = Path(args.pptx).resolve() if args.pptx else auto_discover(in_path, ".pptx")

    design_info = parse_md_design(md_path)
    recipe_cols, recipe_rows, total_vol = parse_xlsx_recipe(xlsx_path)

    if in_path.suffix.lower() == ".eds":
        meta, wells_raw = parse_eds(in_path)
    else:
        meta, wells_raw = parse_rdml(in_path, md_temps=design_info.get("temps_mentioned"))

    operator = args.operator or meta.get("experimenter_id", "")
    if not operator or operator.lower() == "admin":
        operator = design_info.get("operator") or "—"
    include_spec = args.specificity or design_info.get("request_specificity", False)

    out_root = in_path.parent / base_name
    dirs = {k: out_root / k for k in ("csv", "markdown", "latex", "pdf", "png", "svg", "pptx")}
    for d in dirs.values():
        d.mkdir(parents=True, exist_ok=True)

    df_wells = pd.DataFrame([{k: v for k, v in w.items() if k not in ("cycs", "fls", "tmps", "dflt")} for w in wells_raw])
    df_wells["Cq_Rounded"] = df_wells["Cq"].round(2)
    summary_df, qc_flags = build_summary_and_qc(df_wells)
    try:
        df_wells.to_csv(dirs["csv"] / f"{base_name}.csv", index=False)
        summary_df.to_csv(dirs["csv"] / f"{base_name}_summary.csv", index=False)
    except PermissionError as exc:
        print(f"Warning: could not overwrite locked CSV ({exc}); continuing with in-memory data.")
    (dirs["csv"] / f"{base_name}_metadata.json").write_text(json.dumps(meta, indent=2), encoding="utf-8")
    (dirs["csv"] / f"{base_name}_qc_flags.json").write_text(json.dumps(qc_flags, indent=2), encoding="utf-8")

    samples = list(dict.fromkeys(df_wells["Template"]))
    color_map = get_sample_color_map(samples)

    if args.stage in ("all", "plots", "reports", "pptx"):
        plot_cq_comparison(summary_df, dirs["png"], dirs["svg"], base_name, color_map)
        for oligo in list(dict.fromkeys(df_wells["Oligo_Combination"])):
            plot_oligo_combined(oligo, wells_raw, dirs["png"], dirs["svg"], base_name, color_map)

    if args.stage in ("all", "pptx", "reports"):
        out_pptx = build_pptx(
            base_name, run_date, exp_title, operator, meta, design_info,
            recipe_cols, recipe_rows, total_vol, summary_df, df_wells, wells_raw,
            qc_flags, include_spec, color_map, dirs["png"], dirs["svg"], dirs["pptx"], pptx_tmpl,
        )
        print("PPTX:", out_pptx)

    if args.stage in ("all", "reports"):
        md_text = build_markdown(
            base_name, run_date, exp_title, operator, meta, design_info,
            recipe_cols, recipe_rows, total_vol, summary_df, df_wells,
            qc_flags, include_spec, dirs["png"],
        )
        md_out = dirs["markdown"] / f"{base_name}.md"
        md_out.write_text(md_text, encoding="utf-8")
        pdf_out = build_latex_and_pdf(
            base_name, run_date, exp_title, operator, meta, design_info,
            recipe_cols, recipe_rows, total_vol, summary_df, df_wells,
            qc_flags, include_spec, dirs["png"], dirs["latex"], dirs["pdf"],
        )
        print("Markdown:", md_out)
        print("PDF:", pdf_out)

    print(f"Done: {len(df_wells)} wells, {len(summary_df)} summary rows, {len(qc_flags)} QC flags.")


def main():
    parser = argparse.ArgumentParser(description="Unified qPCR analysis pipeline (.rdml / .eds)")
    parser.add_argument("input_file", help="Path to .rdml or .eds run file")
    parser.add_argument("--md", help="Optional path to experiment design .md file")
    parser.add_argument("--xlsx", help="Optional path to setup recipe .xlsx file")
    parser.add_argument("--pptx", help="Optional path to template .pptx file")
    parser.add_argument("--operator", help="Operator name override")
    parser.add_argument("--specificity", action="store_true", help="Include Specificity Assessment column in summary tables")
    parser.add_argument("--stage", default="all", choices=["all", "analyze", "plots", "reports", "pptx"], help="Pipeline stage")
    args = parser.parse_args()

    try:
        _run(args)
    except InputError as exc:
        print(f"error: {exc}", file=sys.stderr)
        sys.exit(2)


if __name__ == "__main__":
    main()
