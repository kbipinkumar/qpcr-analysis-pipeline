"""Command-line entry point (`qpcr-analyze`) for unified qPCR analysis."""

import argparse
import json
import logging
import os
import stat
import sys
import tempfile
from pathlib import Path
from typing import List, Optional, Tuple

import pandas as pd

from qpcr_pipeline.design_parser import parse_md_design, parse_run_name, parse_xlsx_recipe
from qpcr_pipeline.eds_parser import parse_eds
from qpcr_pipeline.errors import InputError
from qpcr_pipeline.plotting import get_sample_color_map, plot_cq_comparison, plot_oligo_combined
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
from qpcr_pipeline.thresholds import DEFAULT_THRESHOLDS

logger = logging.getLogger("qpcr_pipeline")


class _WarningCollector(logging.Handler):
    """Collect formatted WARNING+ messages into a list."""

    def __init__(self, target: List[str]) -> None:
        super().__init__(level=logging.WARNING)
        self.target = target

    def emit(self, record: logging.LogRecord) -> None:
        self.target.append(self.format(record))


def _default_file_mode() -> int:
    """Return standard 0o666 file mode masked by the process umask."""
    umask = os.umask(0o022)
    os.umask(umask)
    return 0o666 & ~umask


def atomic_write_text(target: Path, content: str) -> None:
    """Write UTF-8 text atomically via a temporary file in the same directory."""
    tmp_path: Optional[Path] = None
    try:
        target.parent.mkdir(parents=True, exist_ok=True)
        target_mode = stat.S_IMODE(target.stat().st_mode) if target.exists() else _default_file_mode()
        tmp_fd, tmp_name = tempfile.mkstemp(prefix=f".{target.name}.", suffix=".tmp", dir=target.parent)
        tmp_path = Path(tmp_name)
    except PermissionError as exc:
        if tmp_path is not None:
            tmp_path.unlink(missing_ok=True)
        raise InputError(f"Cannot write to output directory '{target.parent}': {exc}") from exc

    try:
        with os.fdopen(tmp_fd, "w", encoding="utf-8", newline="") as fh:
            fh.write(content)
        os.chmod(tmp_path, target_mode)
        os.replace(tmp_path, target)
    except PermissionError as exc:
        tmp_path.unlink(missing_ok=True)
        raise InputError(f"Cannot overwrite locked file '{target}': {exc}; close it in Excel and rerun.") from exc
    except OSError:
        tmp_path.unlink(missing_ok=True)
        raise


def auto_discover(input_path: Path, ext: str) -> Optional[Path]:
    """Find companion file with exact matching stem (`input_path.with_suffix(ext)`)."""
    candidate = input_path.with_suffix(ext)
    if candidate.exists():
        return candidate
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
    meta_op = meta.get("experimenter_id", "")
    if meta_op and meta_op.lower() != "admin":
        return meta_op, (source_type or "rdml")
    md_op = design_info.get("operator", "")
    if md_op:
        return md_op, "md"
    logger.warning("Operator not specified in CLI, run metadata, or .md; falling back to default placeholder '—'.")
    return "—", "default"


def _run(args: argparse.Namespace) -> None:
    warnings_collected: List[str] = []
    stream_handler = logging.StreamHandler(sys.stderr)
    stream_handler.setLevel(logging.INFO)
    stream_handler.setFormatter(logging.Formatter("%(levelname)s: %(message)s"))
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
        inputs_info = {
            "run_file": describe_input(in_path),
            "md": describe_input(md_path),
            "xlsx": describe_input(xlsx_path),
            "pptx_template": describe_input(pptx_tmpl),
        }
        provenance_footer = format_provenance_footer(pipeline_info, inputs_info["run_file"]["sha256"])

        design_info = parse_md_design(md_path)
        recipe_cols, recipe_rows, total_vol = parse_xlsx_recipe(xlsx_path)

        if in_path.suffix.lower() == ".eds":
            meta, wells_raw = parse_eds(in_path, thresholds=DEFAULT_THRESHOLDS)
        else:
            meta, wells_raw = parse_rdml(in_path, md_temps=design_info.get("temps_mentioned"), thresholds=DEFAULT_THRESHOLDS)

        operator, operator_source = _resolve_operator(args.operator, meta, design_info, meta.get("source_type", "rdml"))
        include_spec = args.specificity or design_info.get("request_specificity", False)

        out_root = in_path.parent / base_name
        out_root_abs = Path(os.path.abspath(out_root))
        pre_existing = (
            {Path(os.path.abspath(p)) for p in out_root_abs.rglob("*") if p.is_file() or p.is_symlink()}
            if out_root_abs.exists()
            else set()
        )
        dirs = {k: out_root / k for k in ("csv", "markdown", "latex", "pdf", "png", "svg", "pptx")}
        try:
            for d in dirs.values():
                d.mkdir(parents=True, exist_ok=True)
        except PermissionError as exc:
            raise InputError(f"Cannot create output directory under '{out_root}': {exc}") from exc
        prov_path = Path(os.path.abspath(out_root / "provenance.json"))
        prov_path.unlink(missing_ok=True)

        df_wells = pd.DataFrame([{k: v for k, v in w.items() if k not in ("cycs", "fls", "tmps", "dflt")} for w in wells_raw])
        df_wells["Cq_Rounded"] = df_wells["Cq"].round(2)
        n_cycles = meta.get("n_cycles")
        summary_df, qc_flags = build_summary_and_qc(df_wells, thresholds=DEFAULT_THRESHOLDS, n_cycles=n_cycles)

        written_files: List[Path] = []
        wells_csv = dirs["csv"] / f"{base_name}.csv"
        summary_csv = dirs["csv"] / f"{base_name}_summary.csv"
        meta_json = dirs["csv"] / f"{base_name}_metadata.json"
        qc_json = dirs["csv"] / f"{base_name}_qc_flags.json"

        atomic_write_text(wells_csv, df_wells.to_csv(index=False))
        atomic_write_text(summary_csv, summary_df.to_csv(index=False))
        atomic_write_text(meta_json, json.dumps(meta, indent=2))
        atomic_write_text(qc_json, json.dumps(qc_flags, indent=2))
        written_files.extend([wells_csv, summary_csv, meta_json, qc_json])

        samples = list(dict.fromkeys(df_wells["Template"]))
        color_map = get_sample_color_map(samples)

        if args.stage in ("all", "plots", "reports", "pptx"):
            cq_png = plot_cq_comparison(summary_df, dirs["png"], dirs["svg"], base_name, color_map, thresholds=DEFAULT_THRESHOLDS)
            written_files.extend([cq_png, dirs["svg"] / f"{cq_png.stem}.svg"])
            for oligo in list(dict.fromkeys(df_wells["Oligo_Combination"])):
                ol_png = plot_oligo_combined(oligo, wells_raw, dirs["png"], dirs["svg"], base_name, color_map)
                written_files.extend([ol_png, dirs["svg"] / f"{ol_png.stem}.svg"])

        if args.stage in ("all", "pptx", "reports"):
            out_pptx = build_pptx(
                base_name, run_date, exp_title, operator, meta, design_info,
                recipe_cols, recipe_rows, total_vol, summary_df, df_wells, wells_raw,
                qc_flags, include_spec, color_map, dirs["png"], dirs["svg"], dirs["pptx"],
                pptx_tmpl, thresholds=DEFAULT_THRESHOLDS, written_files=written_files,
                provenance_footer=provenance_footer,
            )
            written_files.append(out_pptx)
            print("PPTX:", out_pptx)

        if args.stage in ("all", "reports"):
            md_text = build_markdown(
                base_name, run_date, exp_title, operator, meta, design_info,
                recipe_cols, recipe_rows, total_vol, summary_df, df_wells,
                qc_flags, include_spec, dirs["png"], thresholds=DEFAULT_THRESHOLDS,
                provenance_footer=provenance_footer,
            )
            md_out = dirs["markdown"] / f"{base_name}.md"
            atomic_write_text(md_out, md_text)
            written_files.append(md_out)
            pdf_out = build_latex_and_pdf(
                base_name, run_date, exp_title, operator, meta, design_info,
                recipe_cols, recipe_rows, total_vol, summary_df, df_wells,
                qc_flags, include_spec, dirs["png"], dirs["latex"], dirs["pdf"],
                thresholds=DEFAULT_THRESHOLDS, provenance_footer=provenance_footer,
                written_files=written_files,
            )
            print("Markdown:", md_out)
            if pdf_out is not None:
                print("PDF:", pdf_out)

        written_abs = {Path(os.path.abspath(p)) for p in written_files}
        stale_paths = sorted(p for p in pre_existing if p not in written_abs and p != prov_path)
        stale_files = [p.relative_to(out_root_abs).as_posix() for p in stale_paths]
        if stale_files:
            logger.warning("Stale file(s) from earlier run in %s: %s", out_root, ", ".join(stale_files))

        env_info = get_environment_info(include_pdflatex=args.stage in ("all", "reports"))
        resolved_args = {
            "input_file": str(in_path),
            "md": str(md_path) if md_path else None,
            "xlsx": str(xlsx_path) if xlsx_path else None,
            "pptx": str(pptx_tmpl) if pptx_tmpl else None,
            "operator": args.operator,
            "specificity": include_spec,
            "stage": args.stage,
        }
        prov_data = build_provenance(
            pipeline_info=pipeline_info,
            environment_info=env_info,
            argv=list(sys.argv),
            resolved_args=resolved_args,
            stage=args.stage,
            operator=operator,
            operator_source=operator_source,
            inputs=inputs_info,
            warnings=warnings_collected,
            stale_files=stale_files,
            out_root=out_root,
            written_files=written_files,
            thresholds=DEFAULT_THRESHOLDS,
            n_cycles=n_cycles,
        )
        atomic_write_text(prov_path, serialize_provenance(prov_data))

        print(f"Done: {len(df_wells)} wells, {len(summary_df)} summary rows, {len(qc_flags)} QC flags.")
    finally:
        logger.removeHandler(stream_handler)
        logger.removeHandler(collector_handler)
        logger.setLevel(prev_level)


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
