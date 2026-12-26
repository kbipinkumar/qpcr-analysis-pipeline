"""CLI argument parser and logging helpers for qpcr-analyze."""

import argparse
import logging
from typing import Dict, List, Tuple

from qpcr_pipeline.provenance import get_pipeline_info


class _DedupeFilter(logging.Filter):
    """Suppress exact duplicate log messages after the first occurrence."""

    def __init__(self) -> None:
        super().__init__()
        self._seen: set[Tuple[int, str]] = set()

    def filter(self, record: logging.LogRecord) -> bool:
        key = (record.levelno, record.getMessage())
        if key in self._seen:
            return False
        self._seen.add(key)
        return True


class _WarningCollector(logging.Handler):
    """Collect distinct WARNING+ messages into a list, annotating repeats with (×N)."""

    def __init__(self, target: List[str]) -> None:
        super().__init__(level=logging.WARNING)
        self.target = target
        self._counts: Dict[str, int] = {}
        self._index: Dict[str, int] = {}

    def emit(self, record: logging.LogRecord) -> None:
        msg = self.format(record)
        if msg not in self._counts:
            self._counts[msg] = 1
            self._index[msg] = len(self.target)
            self.target.append(msg)
        else:
            self._counts[msg] += 1
            self.target[self._index[msg]] = f"{msg} (×{self._counts[msg]})"


class _VersionAction(argparse.Action):
    """Print resolved version and git describe tag, then exit."""

    def __call__(self, parser, namespace, values, option_string=None):
        info = get_pipeline_info()
        desc = info.get("git_describe") or "no-git"
        print(f"{parser.prog} {info['version']} ({desc})")
        parser.exit()


def build_arg_parser() -> argparse.ArgumentParser:
    """Construct the CLI argument parser for qpcr-analyze."""
    parser = argparse.ArgumentParser(description="Unified qPCR analysis pipeline (.rdml / .eds)")
    parser.add_argument("--version", action=_VersionAction, nargs=0, help="Show pipeline version and git tag, then exit")
    parser.add_argument("input_file", help="Path to .rdml or .eds run file")
    parser.add_argument("--md", help="Optional path to experiment design .md file")
    parser.add_argument("--xlsx", help="Optional path to setup recipe .xlsx file")
    parser.add_argument("--pptx", help="Optional path to template .pptx file")
    parser.add_argument("--operator", help="Operator name override")
    parser.add_argument("--specificity", action="store_true", help="Include Specificity Assessment column in summary tables")
    parser.add_argument("--stage", default="all", choices=["all", "analyze", "plots", "reports", "pptx"], help="Pipeline stage")
    parser.add_argument("--cq-source", default="auto", choices=["auto", "vendor", "heuristic"], help="EDS v1 Cq source selection")
    parser.add_argument("--ntc-sample", action="append", default=[], help="Sample name to treat as NTC (repeatable)")
    parser.add_argument("--pc-sample", action="append", default=[], help="Sample name to treat as positive control (repeatable)")
    parser.add_argument("--classify", action="store_true", help="Add operational target classification labels to summary outputs")
    parser.add_argument("--low-rox-fraction", type=float, default=None, help="Flag Low ROX when passive reference median < fraction * plate median")
    parser.add_argument("--control-chart", action="store_true", help="Generate positive-vs-negative-control summary chart and slide")
    parser.add_argument("--cycle-diagram", action="store_true", default=True, help="Generate schematic PCR thermal protocol diagram and slide (default: enabled)")
    parser.add_argument("--no-cycle-diagram", action="store_true", help="Disable schematic PCR thermal protocol diagram generation")
    parser.add_argument("--crossvalidate", default=None, help="Explicit path to RDML export for cross-validation against .eds")
    parser.add_argument("--crossval-tol", type=float, default=None, help="Max |ΔCq| tolerance for PASS/FAIL cross-validation verdict")
    parser.add_argument("--telemetry", default="off", choices=["off", "on"], help="Extract optional qslib instrument telemetry from .eds")
    parser.add_argument("--mode", default="auto", choices=["auto", "qpcr", "oligo-fluorescence"], help="Analysis mode (auto-detects non-qPCR oligo fluorescence .eds runs)")
    parser.add_argument("--lod-method", default="ep17", choices=["ep17", "probit", "both", "none"], help="LoB/LoD/LoQ method when standard curve is active (default: ep17)")
    parser.add_argument("--no-standard-curve", action="store_true", help="Disable automatic standard-curve and LoB/LoD/LoQ analysis")
    parser.add_argument("--pdf-engine", default="pdflatex", choices=["pdflatex", "typst", "auto"], help="PDF report engine (default: pdflatex; use typst or auto for Typst CLI)")
    return parser


def cycle_diagram_enabled(args: argparse.Namespace) -> bool:
    """Return effective cycle-diagram toggle, honoring --no-cycle-diagram over the enabled default."""
    return bool(getattr(args, "cycle_diagram", True)) and not bool(getattr(args, "no_cycle_diagram", False))
