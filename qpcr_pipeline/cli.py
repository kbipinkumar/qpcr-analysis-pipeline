"""Command-line entry point (`qpcr-analyze`) for unified qPCR analysis."""

import argparse
from datetime import datetime, timezone
from dataclasses import asdict
import importlib.util
import json
import logging
import os
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import pandas as pd

from qpcr_pipeline.classification import ClassificationParams, classify_summary
from qpcr_pipeline.cli_args import _DedupeFilter, _WarningCollector, build_arg_parser, cycle_diagram_enabled
from qpcr_pipeline.control_chart import plot_control_summary
from qpcr_pipeline.control_roles import ROLE_NTC, ROLE_STANDARD, apply_cli_control_overrides
from qpcr_pipeline.crossvalidation import crossvalidate_eds_with_rdml
from qpcr_pipeline.cycle_diagram import plot_cycle_diagram
from qpcr_pipeline.design_parser import parse_md_design, parse_run_name, parse_xlsx_recipe, resolve_target_name
from qpcr_pipeline.eds_params import DEFAULT_EDS_PARAMS
from qpcr_pipeline.eds_parser import parse_eds
from qpcr_pipeline.errors import InputError
from qpcr_pipeline.io_utils import atomic_write_text, preflight_output_dirs
from qpcr_pipeline.layout_params import DEFAULT_LAYOUT_PARAMS
from qpcr_pipeline.lod_loq import compute_lob_lod_loq
from qpcr_pipeline.oligo_fluor_parser import is_oligo_fluorescence_eds
from qpcr_pipeline.oligo_fluor_pipeline import run_oligo_fluorescence
from qpcr_pipeline.protocol_model import extract_protocol_model
from qpcr_pipeline.plotting import get_sample_color_map, plot_cq_comparison, plot_oligo_combined
from qpcr_pipeline.quant_plotting import plot_lod_probit, plot_quant_cq_comparison, plot_standard_curves
from qpcr_pipeline.pptx_builder import build_pptx
from qpcr_pipeline.provenance import (
    build_provenance,
    describe_input,
    format_provenance_footer,
    get_environment_info,
    get_pipeline_info,
    serialize_provenance,
)
from qpcr_pipeline.qc_metrics import build_summary_and_qc
from qpcr_pipeline.rdml_parser import parse_rdml
from qpcr_pipeline.report_writer import build_latex_and_pdf, build_markdown
from qpcr_pipeline.typst_helpers import resolve_pdf_engine
from qpcr_pipeline.typst_reports import build_qpcr_typst_and_pdf
from qpcr_pipeline.standard_curve import fit_standard_curves, has_standard_curve_groups, merge_concentrations
from qpcr_pipeline.target_assignments import (
    build_component_pivot_df,
    enrich_summary_with_assignments,
    resolve_assignment_target,
    sanitize_csv_dataframe,
)
from qpcr_pipeline.telemetry import extract_telemetry
from qpcr_pipeline.thresholds import DEFAULT_THRESHOLDS

logger = logging.getLogger("qpcr_pipeline")


def auto_discover(input_path: Path, ext: str) -> Optional[Path]:
    """Find companion file with matching stem (exact match first, then case-insensitive extension)."""
    candidate = input_path.with_suffix(ext)
    if candidate.exists():
        return candidate
    if input_path.parent.is_dir():
        ext_low = ext.lower()
        for entry in sorted(input_path.parent.iterdir(), key=lambda p: p.name):
            if entry.is_file() and entry.stem == input_path.stem and entry.suffix.lower() == ext_low:
                return entry
    logger.info("No companion %s file (%s); skipping.", ext, candidate.name)
    return None


def _resolve_companion(explicit: Optional[str], input_path: Path, ext: str) -> Tuple[Optional[Path], str]:
    """Resolve an optional companion file and return (path, status)."""
    if explicit:
        path = Path(explicit).resolve()
        if not path.exists():
            raise InputError(f"Requested {ext} file not found: {path}")
        return path, "used"
    discovered = auto_discover(input_path, ext)
    if discovered is not None:
        return discovered, "used"
    return None, "not_found"


def _resolve_operator(cli_op: Optional[str], meta: dict, design_info: dict, source_type: str) -> Tuple[str, str]:
    """Resolve operator name and its source ('cli', 'rdml', 'eds', 'md', or 'default')."""
    if cli_op:
        return cli_op, "cli"
    meta_op = meta.get("experimenter_id") or ""
    if meta_op and meta_op.lower() != "admin":
        return meta_op, (source_type or "rdml")
    md_op = design_info.get("operator", "")
    if md_op:
        return md_op, "md"
    logger.warning("Operator not specified in CLI, run metadata, or .md; falling back to default placeholder '—'.")
    return "—", "default"


def output_dir_for(input_path: Path) -> Path:
    """Return the output root directory for an input .eds or .rdml file."""
    p = Path(input_path)
    ext_suffix = p.suffix.lstrip(".").lower()
    out_dir_name = f"{p.stem}_{ext_suffix}" if ext_suffix else p.stem
    return p.parent / out_dir_name


def _run(args: argparse.Namespace) -> None:
    warnings_collected: List[str] = []
    stream_handler = logging.StreamHandler(sys.stderr)
    stream_handler.setLevel(logging.INFO)
    stream_handler.setFormatter(logging.Formatter("%(levelname)s: %(message)s"))
    stream_handler.addFilter(_DedupeFilter())
    collector_handler = _WarningCollector(warnings_collected)
    collector_handler.setFormatter(logging.Formatter("%(message)s"))

    prev_level = logger.level
    logger.setLevel(logging.INFO)
    logger.addHandler(stream_handler)
    logger.addHandler(collector_handler)

    try:
        in_path = Path(args.input_file).resolve()
        if not in_path.exists():
            raise InputError(f"Input run file not found: {in_path}")

        base_name = in_path.stem
        run_date, exp_title = parse_run_name(base_name)

        md_path, _ = _resolve_companion(args.md, in_path, ".md")
        xlsx_path, _ = _resolve_companion(args.xlsx, in_path, ".xlsx")
        pptx_tmpl, _ = _resolve_companion(args.pptx, in_path, ".pptx")

        pipeline_info = get_pipeline_info()
        if pipeline_info.get("git_dirty"):
            logger.warning("Running from a dirty git working tree; provenance records git_diff_sha256 for reproducibility.")
        inputs_info = {
            "run_file": describe_input(in_path),
            "md": describe_input(md_path),
            "xlsx": describe_input(xlsx_path),
            "pptx_template": describe_input(pptx_tmpl),
        }
        provenance_footer = format_provenance_footer(pipeline_info, inputs_info["run_file"]["sha256"])

        out_root = output_dir_for(in_path)
        out_root_abs = Path(os.path.abspath(out_root))
        pre_existing = (
            {Path(os.path.abspath(p)) for p in out_root_abs.rglob("*") if p.is_file() or p.is_symlink()}
            if out_root_abs.exists()
            else set()
        )
        req_pdf_engine = getattr(args, "pdf_engine", "pdflatex")
        run_reports = args.stage in ("all", "reports")
        effective_pdf_engine: Optional[str] = resolve_pdf_engine(req_pdf_engine) if run_reports else None
        dirs = {k: out_root / k for k in ("csv", "markdown", "latex", "typst", "pdf", "png", "svg", "pptx")}
        try:
            for key, d in dirs.items():
                if key == "typst" and effective_pdf_engine != "typst":
                    continue
                if key == "latex" and effective_pdf_engine == "typst":
                    continue
                d.mkdir(parents=True, exist_ok=True)
        except PermissionError as exc:
            raise InputError(f"Cannot create output directory under '{out_root}': {exc}") from exc
        prov_path = Path(os.path.abspath(out_root / "provenance.json"))
        n_cycles: Optional[int] = None
        operator = args.operator or "—"
        operator_source = "cli" if args.operator else "default"
        include_spec = bool(args.specificity)
        env_info = get_environment_info(
            include_pdflatex=run_reports and effective_pdf_engine == "pdflatex",
            include_typst=run_reports and effective_pdf_engine == "typst",
        )
        start_ts = datetime.now(timezone.utc).isoformat()
        resolved_args = {
            "input_file": str(in_path),
            "md": str(md_path) if md_path else None,
            "xlsx": str(xlsx_path) if xlsx_path else None,
            "pptx": str(pptx_tmpl) if pptx_tmpl else None,
            "operator": args.operator,
            "specificity": include_spec,
            "stage": args.stage,
            "cq_source": args.cq_source,
            "ntc_sample": list(getattr(args, "ntc_sample", None) or []),
            "pc_sample": list(getattr(args, "pc_sample", None) or []),
            "classify": bool(getattr(args, "classify", False)),
            "low_rox_fraction": getattr(args, "low_rox_fraction", None),
            "control_chart": bool(getattr(args, "control_chart", False)),
            "cycle_diagram": cycle_diagram_enabled(args),
            "crossvalidate": getattr(args, "crossvalidate", None),
            "crossval_tol": getattr(args, "crossval_tol", None),
            "telemetry": getattr(args, "telemetry", "off"),
            "mode": getattr(args, "mode", "auto"),
            "effective_mode": None,
            "lod_method": getattr(args, "lod_method", "ep17"),
            "no_standard_curve": bool(getattr(args, "no_standard_curve", False)),
            "pdf_engine": req_pdf_engine,
            "effective_pdf_engine": effective_pdf_engine,
        }

        run_meta: Optional[dict] = None
        cq_source_counts: Optional[Dict[str, int]] = None
        omitted_wells_excluded: Optional[int] = None
        cls_params_out: Optional[Dict[str, Any]] = None
        layout_params_out: Optional[Dict[str, Any]] = None
        crossval_out: Optional[Dict[str, Any]] = None
        telemetry_out: Optional[Dict[str, Any]] = None
        task_values_out: Optional[Dict[str, int]] = None
        sample_type_values_out: Optional[Dict[str, int]] = None
        curve_id_sources_out: Optional[Dict[str, str]] = None

        def _make_prov(status: str, files: List[Path], stale: List[str], err: Optional[dict] = None) -> dict:
            resolved_args["specificity"] = include_spec
            return build_provenance(
                pipeline_info=pipeline_info,
                environment_info=env_info,
                argv=list(sys.argv),
                resolved_args=resolved_args,
                stage=args.stage,
                operator=operator,
                operator_source=operator_source,
                inputs=inputs_info,
                warnings=warnings_collected,
                stale_files=stale,
                out_root=out_root,
                written_files=files,
                thresholds=DEFAULT_THRESHOLDS,
                n_cycles=n_cycles,
                status=status,
                error=err,
                timestamp_utc=start_ts,
                analysis_params=asdict(DEFAULT_EDS_PARAMS) if (in_path.suffix.lower() == ".eds" and resolved_args.get("effective_mode") != "oligo-fluorescence") else None,
                run_file_metadata_sources=run_meta.get("_sources") if run_meta else None,
                cq_source_counts=cq_source_counts,
                omitted_wells_excluded=omitted_wells_excluded,
                classification_params=cls_params_out,
                layout_params=layout_params_out,
                crossvalidation=crossval_out,
                telemetry=telemetry_out,
                task_values=task_values_out,
                sample_type_values=sample_type_values_out,
                curve_id_sources=curve_id_sources_out,
            )

        written_files: List[Path] = []
        atomic_write_text(prov_path, serialize_provenance(_make_prov("incomplete", [], [])))

        current_target: Optional[Path] = None
        try:
            try:
                design_info = parse_md_design(md_path)
                recipe_cols, recipe_rows, total_vol = parse_xlsx_recipe(xlsx_path)
                if not recipe_cols and design_info.get("md_recipe_cols"):
                    recipe_cols = design_info["md_recipe_cols"]
                    recipe_rows = design_info["md_recipe_rows"]
                    total_vol = design_info["md_total_vol"]

                req_mode = getattr(args, "mode", "auto")
                req_cq_source = getattr(args, "cq_source", "auto")
                use_oligo_fluor = (req_mode == "oligo-fluorescence") or (
                    req_mode == "auto" and req_cq_source != "vendor" and is_oligo_fluorescence_eds(in_path)
                )
                resolved_args["effective_mode"] = "oligo-fluorescence" if use_oligo_fluor else "qpcr"
                if use_oligo_fluor:
                    unsupported = []
                    if req_cq_source == "vendor":
                        unsupported.append("--cq-source vendor")
                    if getattr(args, "lod_method", "ep17") != "ep17":
                        unsupported.append("--lod-method")
                    if getattr(args, "no_standard_curve", False):
                        unsupported.append("--no-standard-curve")
                    if getattr(args, "pptx", None):
                        unsupported.append("--pptx")
                    if getattr(args, "crossvalidate", None):
                        unsupported.append("--crossvalidate")
                    if getattr(args, "telemetry", "off") == "on":
                        unsupported.append("--telemetry on")
                    if unsupported:
                        raise InputError(f"Unsupported option(s) in oligo-fluorescence mode: {', '.join(unsupported)}")
                    run_meta, df_wells, summary_df, qc_cnt, operator, operator_source = run_oligo_fluorescence(
                        in_path, base_name, run_date, exp_title, args.operator, design_info,
                        recipe_cols, recipe_rows, total_vol, dirs, args.stage,
                        provenance_footer, written_files,
                        resolve_operator_fn=_resolve_operator,
                        pdf_engine=effective_pdf_engine or "pdflatex",
                        out_root=out_root,
                    )
                    qc_flags = [{}] * qc_cnt
                elif in_path.suffix.lower() == ".eds":
                    temps = design_info.get("temps_mentioned") or []
                    unique_temps = sorted({float(t) for t in temps})
                    eds_temp = unique_temps[0] if len(unique_temps) == 1 else None
                    if len(unique_temps) > 1:
                        logger.warning(
                            "Multiple design temperatures (%s) found for .eds run without row mapping; "
                            "Annealing_Temp_C will remain NaN unless defined in protocol.",
                            unique_temps,
                        )
                    meta, wells_raw = parse_eds(
                        in_path,
                        default_temp=eds_temp,
                        thresholds=DEFAULT_THRESHOLDS,
                        params=DEFAULT_EDS_PARAMS,
                        cq_source=args.cq_source,
                    )
                    if eds_temp is not None and "_sources" in meta:
                        meta["_sources"]["annealing_temp_c"] = "design_doc"
                else:
                    meta, wells_raw = parse_rdml(in_path, md_temps=design_info.get("temps_mentioned"), thresholds=DEFAULT_THRESHOLDS)
                if not use_oligo_fluor:
                    run_meta = meta
                    target_assignments = design_info.get("target_assignments")
                    target_primer_map = design_info.get("target_primer_map") or {}
                    if target_assignments:
                        disp_names = target_assignments["display_names"]
                        matched_keys = set()
                        unmatched_run = set()
                        if target_primer_map:
                            logger.info("Using Target Assignments matrix in preference to Oligos Combinations Tested table.")
                        for msg in target_assignments.get("infos") or []:
                            logger.info(msg)
                        for msg in target_assignments.get("warnings") or []:
                            if isinstance(meta.get("warnings"), list) and msg not in meta["warnings"]:
                                meta["warnings"].append(msg)
                        tentative_map: Dict[str, str] = {}
                        for w in wells_raw:
                            orig_target = w.get("Oligo_Combination")
                            if orig_target:
                                orig_str = str(orig_target)
                                if orig_str not in tentative_map:
                                    key = resolve_assignment_target(orig_str, disp_names)
                                    if key is not None:
                                        matched_keys.add(key)
                                        tentative_map[orig_str] = disp_names[key]
                                    else:
                                        unmatched_run.add(orig_str)
                                        tentative_map[orig_str] = orig_str
                        name_counts: Dict[str, int] = {}
                        for dn in tentative_map.values():
                            name_counts[dn] = name_counts.get(dn, 0) + 1
                        used_names = {dn for dn, cnt in name_counts.items() if cnt == 1}
                        resolved_display: Dict[str, str] = {}
                        for orig_str, dn in tentative_map.items():
                            if name_counts[dn] == 1:
                                resolved_display[orig_str] = dn
                            else:
                                cand = f"{dn} ({orig_str})"
                                suffix_n = 2
                                while cand in used_names:
                                    cand = f"{dn} ({orig_str} #{suffix_n})"
                                    suffix_n += 1
                                used_names.add(cand)
                                resolved_display[orig_str] = cand
                        for w in wells_raw:
                            orig_target = w.get("Oligo_Combination")
                            if orig_target:
                                orig_str = str(orig_target)
                                w["Raw_Target"] = orig_str
                                w["Oligo_Combination"] = resolved_display[orig_str]
                        for ut in sorted(unmatched_run):
                            umsg = f"Target '{ut}' from run file not found in Target Assignments matrix; keeping raw target label."
                            logger.warning(umsg)
                            if isinstance(meta.get("warnings"), list):
                                meta["warnings"].append(umsg)
                        for mk in target_assignments["targets"]:
                            if mk not in matched_keys:
                                mmsg = f"Target Assignments column '{mk}' matched zero wells in the run file."
                                logger.warning(mmsg)
                                if isinstance(meta.get("warnings"), list):
                                    meta["warnings"].append(mmsg)
                        if recipe_cols:
                            new_rcols = []
                            for c in recipe_cols:
                                rk = resolve_assignment_target(c, disp_names)
                                new_rcols.append(disp_names[rk] if rk is not None else c)
                            recipe_cols = new_rcols
                    elif target_primer_map:
                        tentative_pm: Dict[str, str] = {}
                        for w in wells_raw:
                            orig_target = w.get("Oligo_Combination")
                            if orig_target:
                                orig_str = str(orig_target)
                                if orig_str not in tentative_pm:
                                    tentative_pm[orig_str] = resolve_target_name(orig_str, target_primer_map)
                        pm_counts: Dict[str, int] = {}
                        for dn in tentative_pm.values():
                            pm_counts[dn] = pm_counts.get(dn, 0) + 1
                        resolved_pm = {
                            orig_str: (f"{dn} ({orig_str})" if pm_counts[dn] > 1 else dn)
                            for orig_str, dn in tentative_pm.items()
                        }
                        for w in wells_raw:
                            orig_target = w.get("Oligo_Combination")
                            if orig_target:
                                orig_str = str(orig_target)
                                w["Raw_Target"] = orig_str
                                w["Oligo_Combination"] = resolved_pm[orig_str]
                        if recipe_cols:
                            recipe_cols = [resolve_target_name(c, target_primer_map) for c in recipe_cols]
                    apply_cli_control_overrides(
                        wells_raw,
                        ntc_samples=getattr(args, "ntc_sample", None),
                        pc_samples=getattr(args, "pc_sample", None),
                        warnings_out=meta.get("warnings"),
                    )

                    operator, operator_source = _resolve_operator(args.operator, meta, design_info, meta.get("source_type", "rdml"))
                    include_spec = args.specificity or design_info.get("request_specificity", False)
                    n_cycles = meta.get("n_cycles")

                    preflight_output_dirs(dirs, args.stage, pdf_engine=effective_pdf_engine)
                    req_lod_method = getattr(args, "lod_method", "ep17")
                    no_sc = bool(getattr(args, "no_standard_curve", False))
                    if not no_sc and req_lod_method in ("probit", "both") and importlib.util.find_spec("statsmodels") is None:
                        raise InputError("Probit LoD requested (--lod-method probit|both) requires statsmodels; install with: pip install -e \".[probit]\"")

                    wells_raw = merge_concentrations(
                        wells_raw, design_info, warnings_out=meta.get("warnings"),
                        validate_curves=not no_sc, use_reserved_raw=bool(target_assignments),
                    )
                    df_wells = pd.DataFrame([{k: v for k, v in w.items() if k not in ("cycs", "fls", "tmps", "dflt")} for w in wells_raw])
                    if wells_raw:
                        task_values_out = {}
                        sample_type_values_out = {}
                        for w in wells_raw:
                            tv = "<none>" if w.get("Task") is None else str(w["Task"])
                            sv = "<none>" if w.get("Sample_Type") is None else str(w["Sample_Type"])
                            task_values_out[tv] = task_values_out.get(tv, 0) + 1
                            sample_type_values_out[sv] = sample_type_values_out.get(sv, 0) + 1
                        task_values_out = dict(sorted(task_values_out.items()))
                        sample_type_values_out = dict(sorted(sample_type_values_out.items()))
                    if wells_raw and "Cq_Source" in wells_raw[0]:
                        cq_source_counts = {
                            k: sum(1 for w in wells_raw if w.get("Cq_Source") == k)
                            for k in sorted({w.get("Cq_Source") for w in wells_raw if w.get("Cq_Source")})
                        }
                    if "Vendor_Omitted" in df_wells.columns:
                        omitted_wells_excluded = int(df_wells["Vendor_Omitted"].fillna(False).astype(bool).sum())
                    df_wells["Cq_Rounded"] = df_wells["Cq"].round(2)

                    quant_active = (not no_sc) and has_standard_curve_groups(df_wells, DEFAULT_THRESHOLDS)
                    if not quant_active and not no_sc and not df_wells.empty and (df_wells["Control_Role"] == ROLE_STANDARD).any():
                        msg_std = "STANDARD wells present without >= 3 valid concentration levels; staying in qualitative mode."
                        logger.warning(msg_std)
                        if isinstance(meta.get("warnings"), list):
                            meta["warnings"].append(msg_std)

                    curve_df: Optional[pd.DataFrame] = None
                    lod_df: Optional[pd.DataFrame] = None
                    if quant_active:
                        curve_df, df_wells = fit_standard_curves(df_wells, thresholds=DEFAULT_THRESHOLDS, warnings_out=meta.get("warnings"))
                        lod_df = compute_lob_lod_loq(df_wells, curve_df, lod_method=req_lod_method, thresholds=DEFAULT_THRESHOLDS, warnings_out=meta.get("warnings"))
                        curve_id_sources_out = {
                            str(cid): ", ".join(sorted({str(s) for s in sub["Conc_Source"].dropna()}))
                            for cid, sub in df_wells.groupby(df_wells["Curve_ID"].fillna("default"))
                        }

                    summary_df, qc_flags = build_summary_and_qc(
                        df_wells, thresholds=DEFAULT_THRESHOLDS, n_cycles=n_cycles, exclude_standard_roles=not quant_active,
                    )
                    if getattr(args, "classify", False):
                        cls_params = ClassificationParams(low_rox_fraction=getattr(args, "low_rox_fraction", None))
                        cls_params_out = asdict(cls_params)
                        summary_df, _ = classify_summary(summary_df, df_wells, thresholds=DEFAULT_THRESHOLDS, params=cls_params)

                    wells_csv = dirs["csv"] / f"{base_name}.csv"
                    summary_csv = dirs["csv"] / f"{base_name}_summary.csv"
                    meta_json = dirs["csv"] / f"{base_name}_metadata.json"
                    qc_json = dirs["csv"] / f"{base_name}_qc_flags.json"

                    wells_out_df = sanitize_csv_dataframe(df_wells) if target_assignments else df_wells
                    summary_out_df = sanitize_csv_dataframe(summary_df) if target_assignments else summary_df
                    atomic_write_text(wells_csv, wells_out_df.to_csv(index=False))
                    atomic_write_text(summary_csv, summary_out_df.to_csv(index=False))
                    atomic_write_text(meta_json, json.dumps(meta, indent=2))
                    atomic_write_text(qc_json, json.dumps(qc_flags, indent=2))
                    written_files.extend([wells_csv, summary_csv, meta_json, qc_json])
                    enriched_summary_df: Optional[pd.DataFrame] = None
                    if target_assignments:
                        enriched_summary_df = enrich_summary_with_assignments(summary_df, target_assignments, wells_df=df_wells)
                        pivot_df = build_component_pivot_df(enriched_summary_df)
                        enriched_csv = dirs["csv"] / f"{base_name}_summary_enriched.csv"
                        pivot_csv = dirs["csv"] / f"{base_name}_component_pivot.csv"
                        atomic_write_text(enriched_csv, sanitize_csv_dataframe(enriched_summary_df).to_csv(index=False))
                        written_files.append(enriched_csv)
                        atomic_write_text(pivot_csv, sanitize_csv_dataframe(pivot_df).to_csv(index=False))
                        written_files.append(pivot_csv)
                    if quant_active and curve_df is not None:
                        sc_csv = dirs["csv"] / f"{base_name}_standard_curve.csv"
                        atomic_write_text(sc_csv, curve_df.to_csv(index=False))
                        written_files.append(sc_csv)
                        if lod_df is not None and req_lod_method != "none":
                            lod_csv = dirs["csv"] / f"{base_name}_lod_loq.csv"
                            atomic_write_text(lod_csv, lod_df.to_csv(index=False))
                            written_files.append(lod_csv)

                    crossval_rdml_arg = getattr(args, "crossvalidate", None)
                    if crossval_rdml_arg:
                        if in_path.suffix.lower() != ".eds":
                            raise InputError("--crossvalidate requires an .eds main input file.")
                        cv_df, crossval_out = crossvalidate_eds_with_rdml(
                            meta, wells_raw, Path(crossval_rdml_arg).resolve(),
                            tol=getattr(args, "crossval_tol", None),
                        )
                        cv_csv = dirs["csv"] / f"{base_name} - crossvalidation.csv"
                        atomic_write_text(cv_csv, cv_df.to_csv(index=False))
                        written_files.append(cv_csv)

                    if getattr(args, "telemetry", "off") == "on":
                        telemetry_out = extract_telemetry(in_path, meta)
                        tel_json = dirs["csv"] / f"{base_name} - telemetry.json"
                        atomic_write_text(tel_json, json.dumps(telemetry_out, indent=2))
                        written_files.append(tel_json)

                    samples = list(dict.fromkeys(df_wells["Template"]))
                    ntc_sample_names = (
                        list(dict.fromkeys(df_wells.loc[df_wells["Control_Role"] == ROLE_NTC, "Template"]))
                        if "Control_Role" in df_wells.columns
                        else []
                    )
                    color_map = get_sample_color_map(
                        samples,
                        ntc_samples=ntc_sample_names,
                        custom_colors=design_info.get("sample_colors"),
                    )

                    control_chart_pngs: List[Path] = []
                    cycle_diagram_png: Optional[Path] = None
                    quant_pngs: List[Path] = []
                    role_map: Dict[str, str] = {}
                    if "Control_Role" in df_wells.columns:
                        for tmpl_key, grp in df_wells.groupby("Template", sort=False):
                            roles = sorted({str(r).strip().lower() for r in grp["Control_Role"].dropna() if str(r).strip()})
                            if len(roles) == 1:
                                role_map[str(tmpl_key)] = roles[0]
                            elif len(roles) > 1:
                                role_map[str(tmpl_key)] = "mixed"
                    if args.stage in ("all", "plots", "reports", "pptx"):
                        current_target = dirs["png"] / f"{base_name} - Cq_Comparison.png"
                        cq_png = plot_cq_comparison(
                            summary_df, dirs["png"], dirs["svg"], base_name, color_map,
                            thresholds=DEFAULT_THRESHOLDS, role_map=role_map,
                        )
                        written_files.extend([cq_png, dirs["svg"] / f"{cq_png.stem}.svg"])
                        if getattr(args, "control_chart", False):
                            layout_params_out = asdict(DEFAULT_LAYOUT_PARAMS)
                            control_chart_pngs = plot_control_summary(
                                df_wells, dirs["png"], dirs["svg"], base_name,
                                thresholds=DEFAULT_THRESHOLDS, layout=DEFAULT_LAYOUT_PARAMS,
                                warnings_out=warnings_collected,
                            )
                            for cp in control_chart_pngs:
                                written_files.extend([cp, dirs["svg"] / f"{cp.stem}.svg"])
                        if cycle_diagram_enabled(args):
                            layout_params_out = asdict(DEFAULT_LAYOUT_PARAMS)
                            proto_model = extract_protocol_model(in_path)
                            cycle_diagram_png = plot_cycle_diagram(
                                proto_model, dirs["png"], dirs["svg"], base_name,
                                layout=DEFAULT_LAYOUT_PARAMS, warnings_out=warnings_collected,
                            )
                            if cycle_diagram_png is not None:
                                written_files.extend([cycle_diagram_png, dirs["svg"] / f"{cycle_diagram_png.stem}.svg"])
                        reserved_stems = {"Cq_Comparison", "Cq_Comparison_By_Matrix", "PCR_Cycle", "Control_Summary"}
                        for p in [cq_png, *control_chart_pngs] + ([cycle_diagram_png] if cycle_diagram_png else []):
                            prefix_s = f"{base_name} - "
                            if p.stem.startswith(prefix_s):
                                reserved_stems.add(p.stem[len(prefix_s):])
                        for oligo in list(dict.fromkeys(df_wells["Oligo_Combination"])):
                            current_target = dirs["png"] / f"{base_name} - {oligo}.png"
                            ol_png = plot_oligo_combined(
                                oligo, wells_raw, dirs["png"], dirs["svg"], base_name, color_map,
                                reserved_stems=reserved_stems,
                            )
                            written_files.extend([ol_png, dirs["svg"] / f"{ol_png.stem}.svg"])
                        if quant_active and curve_df is not None:
                            qcq_png = plot_quant_cq_comparison(df_wells, dirs["png"], dirs["svg"], base_name, thresholds=DEFAULT_THRESHOLDS, written_files=written_files)
                            if qcq_png is not None:
                                quant_pngs.append(qcq_png)
                            quant_pngs.extend(plot_standard_curves(df_wells, curve_df, dirs["png"], dirs["svg"], base_name, thresholds=DEFAULT_THRESHOLDS, written_files=written_files, color_map=color_map))
                            if lod_df is not None and not lod_df.empty:
                                quant_pngs.extend(plot_lod_probit(df_wells, lod_df, dirs["png"], dirs["svg"], base_name, written_files=written_files))

                    if args.stage in ("all", "pptx", "reports"):
                        current_target = dirs["pptx"] / f"{base_name}.pptx"
                        out_pptx = build_pptx(
                            base_name, run_date, exp_title, operator, meta, design_info,
                            recipe_cols, recipe_rows, total_vol, summary_df, df_wells, wells_raw,
                            qc_flags, include_spec, color_map, dirs["png"], dirs["svg"], dirs["pptx"],
                            pptx_tmpl, thresholds=DEFAULT_THRESHOLDS, written_files=written_files,
                            provenance_footer=provenance_footer,
                            control_chart_pngs=control_chart_pngs,
                            cycle_diagram_png=cycle_diagram_png,
                            crossval_summary=crossval_out,
                            curve_df=curve_df,
                            lod_df=lod_df,
                            quant_pngs=quant_pngs,
                            quant_active=quant_active,
                            target_assignments=target_assignments,
                            enriched_summary_df=enriched_summary_df,
                        )
                        written_files.append(out_pptx)
                        print("PPTX:", out_pptx)

                    if args.stage in ("all", "reports"):
                        md_text = build_markdown(
                            base_name, run_date, exp_title, operator, meta, design_info,
                            recipe_cols, recipe_rows, total_vol, summary_df, df_wells,
                            qc_flags, include_spec, dirs["png"], thresholds=DEFAULT_THRESHOLDS,
                            provenance_footer=provenance_footer,
                            control_chart_pngs=control_chart_pngs,
                            cycle_diagram_png=cycle_diagram_png,
                            crossval_summary=crossval_out,
                            telemetry_summary=telemetry_out,
                            curve_df=curve_df,
                            lod_df=lod_df,
                            quant_pngs=quant_pngs,
                            target_assignments=target_assignments,
                            enriched_summary_df=enriched_summary_df,
                        )
                        md_out = dirs["markdown"] / f"{base_name}.md"
                        current_target = md_out
                        atomic_write_text(md_out, md_text)
                        written_files.append(md_out)
                        if effective_pdf_engine == "typst":
                            current_target = dirs["typst"] / f"{base_name}.typ"
                            pdf_out = build_qpcr_typst_and_pdf(
                                base_name, run_date, exp_title, operator, meta, design_info,
                                recipe_cols, recipe_rows, total_vol, summary_df, df_wells,
                                qc_flags, include_spec, dirs["png"], dirs["typst"], dirs["pdf"], out_root,
                                thresholds=DEFAULT_THRESHOLDS, provenance_footer=provenance_footer,
                                written_files=written_files,
                                control_chart_pngs=control_chart_pngs,
                                cycle_diagram_png=cycle_diagram_png,
                                crossval_summary=crossval_out,
                                telemetry_summary=telemetry_out,
                                curve_df=curve_df,
                                lod_df=lod_df,
                                quant_pngs=quant_pngs,
                                target_assignments=target_assignments,
                                enriched_summary_df=enriched_summary_df,
                            )
                        else:
                            current_target = dirs["latex"] / f"{base_name}.tex"
                            pdf_out = build_latex_and_pdf(
                                base_name, run_date, exp_title, operator, meta, design_info,
                                recipe_cols, recipe_rows, total_vol, summary_df, df_wells,
                                qc_flags, include_spec, dirs["png"], dirs["latex"], dirs["pdf"],
                                thresholds=DEFAULT_THRESHOLDS, provenance_footer=provenance_footer,
                                written_files=written_files,
                                control_chart_pngs=control_chart_pngs,
                                cycle_diagram_png=cycle_diagram_png,
                                crossval_summary=crossval_out,
                                telemetry_summary=telemetry_out,
                                curve_df=curve_df,
                                lod_df=lod_df,
                                quant_pngs=quant_pngs,
                                target_assignments=target_assignments,
                                enriched_summary_df=enriched_summary_df,
                            )
                        print("Markdown:", md_out)
                        if pdf_out is not None:
                            print("PDF:", pdf_out)
            except PermissionError as exc:
                offending = exc.filename or (str(current_target) if current_target else str(out_root))
                raise InputError(
                    f"Cannot write locked file '{offending}': {exc}; close the program holding it and rerun."
                ) from exc
        except BaseException as exc:
            existing_written = [p for p in written_files if p.exists()]
            err_info = {"type": type(exc).__name__, "message": str(exc)}
            try:
                atomic_write_text(prov_path, serialize_provenance(_make_prov("failed", existing_written, [], err_info)))
            except Exception as prov_exc:
                print(f"note: could not write failed provenance.json: {prov_exc}", file=sys.stderr)
            raise

        written_abs = {Path(os.path.abspath(p)) for p in written_files}
        stale_paths = sorted(p for p in pre_existing if p not in written_abs and p != prov_path)
        stale_files = [p.relative_to(out_root_abs).as_posix() for p in stale_paths]
        if stale_files:
            logger.warning("Stale file(s) from earlier run in %s: %s", out_root, ", ".join(stale_files))

        well_count = df_wells["Well"].nunique() if not df_wells.empty else 0
        stage_outcome = run_meta.get("_stage_outcome", "complete") if use_oligo_fluor else "complete"
        if stage_outcome != "complete":
            err_info = {
                "type": "PartialOutput",
                "message": (
                    f"Oligo fluorescence run completed partially ({stage_outcome}); "
                    "requested summary/report outputs were skipped."
                ),
            }
            atomic_write_text(prov_path, serialize_provenance(_make_prov("incomplete", written_files, stale_files, err_info)))
            print(f"Done (partial: {stage_outcome}): {well_count} wells, {len(summary_df)} summary rows, {len(qc_flags)} QC flags.")
        else:
            atomic_write_text(prov_path, serialize_provenance(_make_prov("complete", written_files, stale_files)))
            print(f"Done: {well_count} wells, {len(summary_df)} summary rows, {len(qc_flags)} QC flags.")
    finally:
        logger.removeHandler(stream_handler)
        logger.removeHandler(collector_handler)
        logger.setLevel(prev_level)


def main():
    parser = build_arg_parser()
    args = parser.parse_args()

    try:
        _run(args)
    except InputError as exc:
        print(f"error: {exc}", file=sys.stderr)
        sys.exit(2)


if __name__ == "__main__":
    main()
