"""End-to-end orchestration for non-qPCR oligo fluorescence .eds acquisitions."""

import json
import logging
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional, Tuple

import pandas as pd

from qpcr_pipeline.io_utils import atomic_write_text, preflight_output_dirs
from qpcr_pipeline.oligo_fluor_metrics import (
    assign_plate_qc,
    build_cross_stage_comparison,
    has_any_quencher,
    select_best_n3,
    summarize_oligo_fluorescence,
    usable_mask,
)
from qpcr_pipeline.oligo_fluor_parser import parse_oligo_fluor_eds
from qpcr_pipeline.oligo_fluor_plotting import (
    plot_grouped_stages,
    plot_plate_qc_heatmap,
    plot_quenching_summary,
    plot_single_stage,
)
from qpcr_pipeline.oligo_fluor_pptx import build_oligo_pptx
from qpcr_pipeline.oligo_fluor_reports import build_oligo_latex_and_pdf, build_oligo_markdown
from qpcr_pipeline.typst_reports import build_oligo_typst_and_pdf

logger = logging.getLogger("qpcr_pipeline")


def run_oligo_fluorescence(
    in_path: Path,
    base_name: str,
    run_date: str,
    exp_title: str,
    operator: Optional[str],
    design_info: Dict[str, Any],
    recipe_cols: List[str],
    recipe_rows: List[List[str]],
    total_vol: str,
    dirs: Dict[str, Path],
    stage: str,
    provenance_footer: str,
    written_files: List[Path],
    resolve_operator_fn: Optional[Callable[[Optional[str], Dict[str, Any], Dict[str, Any], str], Tuple[str, str]]] = None,
    pdf_engine: str = "pdflatex",
    out_root: Optional[Path] = None,
) -> Tuple[Dict[str, Any], pd.DataFrame, pd.DataFrame, int, str, str]:
    """Execute oligo fluorescence extraction, QC, plots, PPTX, and reports."""
    meta, records = parse_oligo_fluor_eds(in_path)
    if resolve_operator_fn is not None:
        resolved_op, operator_source = resolve_operator_fn(operator, meta, design_info, "eds")
    else:
        resolved_op = (operator or "").strip() or str(meta.get("experimenter_id") or "Unknown")
        operator_source = "cli" if (operator or "").strip() else "file"

    preflight_output_dirs(dirs, stage, pdf_engine=pdf_engine)

    wells_csv = dirs["csv"] / f"{base_name}.csv"
    meta_json = dirs["csv"] / f"{base_name}_metadata.json"

    if not records:
        logger.warning("Oligo fluorescence archive %s yielded 0 well records; skipping summary, plots, and reports.", in_path.name)
        df_wells = pd.DataFrame()
        atomic_write_text(wells_csv, df_wells.to_csv(index=False))
        written_files.append(wells_csv)
        atomic_write_text(meta_json, json.dumps(meta, indent=2))
        written_files.append(meta_json)
        meta["_stage_outcome"] = "partial:no_records"
        return meta, df_wells, pd.DataFrame(), 0, resolved_op, operator_source

    plate_samples = design_info.get("plate_samples") or []
    desc_map = {
        str(r.get("Sample") or "").strip(): str(r.get("Description") or "").strip()
        for r in plate_samples
        if str(r.get("Sample") or "").strip() and str(r.get("Description") or "").strip()
    }
    df_wells = assign_plate_qc(pd.DataFrame(records))
    df_wells["Condition"] = [desc_map.get(str(s), str(s)) for s in df_wells["Sample_Name"]]

    has_assigned_signal = bool(usable_mask(df_wells).any())
    if not has_assigned_signal:
        logger.warning("All assigned wells in %s have missing/null fluorescence signals; skipping summary, plots, and reports.", in_path.name)
        atomic_write_text(wells_csv, df_wells.to_csv(index=False))
        written_files.append(wells_csv)
        atomic_write_text(meta_json, json.dumps(meta, indent=2))
        written_files.append(meta_json)
        qc_cnt = int((df_wells["Assigned"] & (df_wells["QC_Flag"] != "OK")).sum())
        meta["_stage_outcome"] = "partial:no_usable_signal"
        return meta, df_wells, pd.DataFrame(), qc_cnt, resolved_op, operator_source

    df_wells, selected_map, has_n3 = select_best_n3(df_wells)
    has_q = has_any_quencher(df_wells, plate_samples)

    summary_primary = summarize_oligo_fluorescence(df_wells, has_quencher=has_q, plate_samples=plate_samples)
    comp_df = build_cross_stage_comparison(
        df_wells, summary_primary, has_quencher=has_q, plate_samples=plate_samples,
        reads_meta=meta.get("reads"),
    )

    sum_csv = dirs["csv"] / f"{base_name}_summary.csv"
    comp_csv = dirs["csv"] / f"{base_name}_comparison.csv"

    atomic_write_text(wells_csv, df_wells.to_csv(index=False))
    written_files.append(wells_csv)
    atomic_write_text(sum_csv, summary_primary.to_csv(index=False))
    written_files.append(sum_csv)
    atomic_write_text(comp_csv, comp_df.to_csv(index=False))
    written_files.append(comp_csv)
    atomic_write_text(meta_json, json.dumps(meta, indent=2))
    written_files.append(meta_json)

    summary_n3 = pd.DataFrame()
    n3_approx = False
    if has_n3:
        summary_n3 = summarize_oligo_fluorescence(df_wells, has_quencher=has_q, plate_samples=plate_samples, only_selected_n3=True)
        summary_n3["Selected_Wells"] = [
            ", ".join(selected_map.get((str(r["Target"]), str(r["Sample_Name"]), str(r["Dye"])), []))
            for _, r in summary_n3.iterrows()
        ]
        trunc_col = df_wells["N3_Search_Truncated"] if "N3_Search_Truncated" in df_wells.columns else pd.Series(False, index=df_wells.index)
        modes = []
        for _, r in summary_n3.iterrows():
            m = (df_wells["Target"] == r["Target"]) & (df_wells["Sample_Name"] == r["Sample_Name"]) & (df_wells["Dye"] == r["Dye"])
            is_trunc = bool(trunc_col[m].any())
            n3_approx = n3_approx or is_trunc
            modes.append("approximate (capped)" if is_trunc else "exact")
        summary_n3["N3_Selection_Mode"] = modes
        n3_csv = dirs["csv"] / f"{base_name}_summary_n3.csv"
        atomic_write_text(n3_csv, summary_n3.to_csv(index=False))
        written_files.append(n3_csv)

    plot_paths: Dict[str, Optional[Path]] = {
        "combined_primary": None,
        "combined_stacked": None,
        "quenching": None,
        "combined_n3": None,
        "heatmap": None,
    }
    stage_plots: List[Dict[str, Any]] = []

    if stage in ("all", "plots", "reports", "pptx"):
        p_comb = plot_grouped_stages(
            summary_primary, dirs["png"], dirs["svg"], base_name,
            "Fluorescence_Primary", "Fluorescence Across Thermal Stages (Primary)",
            written_files=written_files,
        )
        plot_paths["combined_primary"] = p_comb

        if len(meta.get("reads") or []) > 1:
            p_stk = plot_grouped_stages(
                summary_primary, dirs["png"], dirs["svg"], base_name,
                "Fluorescence_Primary_Stacked", "Fluorescence Across Thermal Stages (Primary)",
                vertical_stack=True, written_files=written_files,
            )
            plot_paths["combined_stacked"] = p_stk

        if has_q:
            p_q = plot_quenching_summary(
                summary_primary, dirs["png"], dirs["svg"], base_name,
                written_files=written_files,
            )
            if p_q is not None:
                plot_paths["quenching"] = p_q

        if has_n3 and not summary_n3.empty:
            p_n3 = plot_grouped_stages(
                summary_n3, dirs["png"], dirs["svg"], base_name,
                "Fluorescence_Secondary_n3", "Fluorescence Across Thermal Stages (Secondary, n = 3)",
                written_files=written_files,
            )
            plot_paths["combined_n3"] = p_n3

        p_hm = plot_plate_qc_heatmap(
            df_wells, int(meta["n_rows"]), int(meta["n_cols"]),
            dirs["png"], dirs["svg"], base_name,
            written_files=written_files,
        )
        plot_paths["heatmap"] = p_hm

        for r_info in meta.get("reads") or []:
            ri = int(r_info["read_index"])
            p_s1 = plot_single_stage(
                summary_primary, ri, dirs["png"], dirs["svg"], base_name,
                f"Stage_{ri + 1}_Primary", f"{r_info['label']} — Primary",
                written_files=written_files,
            )
            p_s2: Optional[Path] = None
            if has_n3 and not summary_n3.empty:
                p_s2 = plot_single_stage(
                    summary_n3, ri, dirs["png"], dirs["svg"], base_name,
                    f"Stage_{ri + 1}_Secondary_n3", f"{r_info['label']} — Secondary (n = 3)",
                    written_files=written_files,
                )
            stage_plots.append({"label": r_info["label"], "primary": p_s1, "secondary": p_s2})

    if stage in ("all", "pptx", "reports"):
        out_pptx = build_oligo_pptx(
            base_name, run_date, exp_title, resolved_op, meta, df_wells, comp_df, dirs["pptx"],
            has_quencher=has_q, has_n3=has_n3, n3_approx=n3_approx, plot_paths=plot_paths, stage_plots=stage_plots,
            provenance_footer=provenance_footer,
        )
        written_files.append(out_pptx)
        print("PPTX:", out_pptx)

    if stage in ("all", "reports"):
        md_text = build_oligo_markdown(
            base_name, run_date, exp_title, resolved_op, meta, design_info,
            recipe_cols, recipe_rows, total_vol, df_wells, summary_primary, comp_df,
            has_quencher=has_q, has_n3=has_n3, plot_paths=plot_paths,
            provenance_footer=provenance_footer,
        )
        md_out = dirs["markdown"] / f"{base_name}.md"
        atomic_write_text(md_out, md_text)
        written_files.append(md_out)
        if pdf_engine == "typst":
            pdf_out = build_oligo_typst_and_pdf(
                base_name, run_date, exp_title, resolved_op, meta,
                recipe_cols, recipe_rows, total_vol, df_wells, summary_primary,
                dirs["typst"], dirs["pdf"], out_root or dirs["pdf"].parent,
                has_quencher=has_q, plot_paths=plot_paths,
                provenance_footer=provenance_footer, written_files=written_files,
            )
        else:
            pdf_out = build_oligo_latex_and_pdf(
                base_name, run_date, exp_title, resolved_op, meta,
                recipe_cols, recipe_rows, total_vol, df_wells, summary_primary,
                dirs["latex"], dirs["pdf"],
                has_quencher=has_q, plot_paths=plot_paths,
                provenance_footer=provenance_footer, written_files=written_files,
            )
        print("Markdown:", md_out)
        if pdf_out is not None:
            print("PDF:", pdf_out)

    qc_cnt = int((df_wells["Assigned"] & (df_wells["QC_Flag"] != "OK")).sum())
    meta["_stage_outcome"] = "complete"
    return meta, df_wells, summary_primary, qc_cnt, resolved_op, operator_source
