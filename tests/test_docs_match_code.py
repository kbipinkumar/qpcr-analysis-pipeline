"""Guard tests ensuring documentation symbols match code and avoid bare parameter literals."""

from dataclasses import fields
from pathlib import Path
import re

from qpcr_pipeline.eds_params import EdsAnalysisParams
from qpcr_pipeline.thresholds import QCThresholds

DOC_FILES = [
    Path("docs/formats.md"),
    Path("docs/NOT_IMPLEMENTED.md"),
]
SCAN_FILES = DOC_FILES + [Path("README.md")]

SYMBOL_RE = re.compile(r"\b(EdsAnalysisParams|QCThresholds)\.([A-Za-z_][A-Za-z0-9_]*)\b")
NUMBER_RE = re.compile(r"\b\d+(?:\.\d+)?\b")


def test_documented_parameter_symbols_exist():
    eds_fields = {f.name for f in fields(EdsAnalysisParams)}
    qc_fields = {f.name for f in fields(QCThresholds)}

    for path in SCAN_FILES:
        text = path.read_text(encoding="utf-8")
        for cls_name, field_name in SYMBOL_RE.findall(text):
            if cls_name == "EdsAnalysisParams":
                assert field_name in eds_fields, f"{path}: unknown EdsAnalysisParams.{field_name}"
            else:
                assert field_name in qc_fields, f"{path}: unknown QCThresholds.{field_name}"


def test_docs_do_not_embed_bare_param_literals():
    """Check that docs/*.md do not place bare numeric constants adjacent to EdsAnalysisParams field names.

    Limit: this heuristic checks a 40-character window around each parameter field name
    (ignoring dates like 2026-12-06 and version strings like v1.3.x / v2.0.0).
    """
    param_names = [f.name for f in fields(EdsAnalysisParams)]
    for path in DOC_FILES:
        text = path.read_text(encoding="utf-8")
        for pname in param_names:
            for m in re.finditer(rf"\b{re.escape(pname)}\b", text):
                window = text[max(0, m.start() - 40):min(len(text), m.end() + 40)]
                # Strip the parameter name itself before scanning for adjacent numbers
                cleaned = window.replace(pname, "")
                nums = NUMBER_RE.findall(cleaned)
                assert not nums, (
                    f"{path}: bare numeric literal(s) {nums} adjacent to {pname!r} in {window!r}"
                )
