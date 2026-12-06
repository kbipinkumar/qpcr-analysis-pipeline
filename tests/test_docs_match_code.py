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


LEGACY_BANNER = (
    "> LEGACY, NOT AUTHORITATIVE. Describes an older, different workflow. "
    "Do not follow or implement anything here. See docs/formats.md."
)


def test_legacy_docs_have_banner():
    legacy_dir = Path("docs/legacy")
    files = sorted(p for p in legacy_dir.rglob("*") if p.is_file())
    assert files, "Expected legacy docs under docs/legacy/"
    for path in files:
        text = path.read_text(encoding="utf-8")
        assert text.startswith(LEGACY_BANNER), f"{path}: missing legacy banner at top"


def test_no_run_pipeline_py_outside_legacy_and_not_implemented():
    needle = "run_pipeline" + ".py"
    allowed = {
        Path("docs/NOT_IMPLEMENTED.md"),
    }
    roots = [
        Path("README.md"),
        Path("AGENTS.md"),
        Path("docs"),
        Path("qpcr_pipeline"),
        Path("scripts"),
        Path("tests"),
    ]
    for root in roots:
        candidates = [root] if root.is_file() else sorted(p for p in root.rglob("*") if p.is_file())
        for path in candidates:
            if path.suffix == ".pyc" or "__pycache__" in path.parts:
                continue
            if path.is_relative_to(Path("docs/legacy")) or path in allowed:
                continue
            text = path.read_text(encoding="utf-8", errors="ignore")
            assert needle not in text, f"{path}: unexpected reference to {needle}"


LEGACY_BANNER = (
    "> LEGACY, NOT AUTHORITATIVE. Describes an older, different workflow. "
    "Do not follow or implement anything here. See docs/formats.md."
)


def test_legacy_docs_have_banner():
    legacy_dir = Path("docs/legacy")
    files = sorted(p for p in legacy_dir.rglob("*") if p.is_file())
    assert files, "Expected legacy docs under docs/legacy/"
    for path in files:
        text = path.read_text(encoding="utf-8")
        assert text.startswith(LEGACY_BANNER), f"{path}: missing legacy banner at top"


def test_no_run_pipeline_py_outside_legacy_and_not_implemented():
    needle = "run_pipeline" + ".py"
    allowed = {
        Path("docs/NOT_IMPLEMENTED.md"),
    }
    roots = [
        Path("README.md"),
        Path("AGENTS.md"),
        Path("docs"),
        Path("qpcr_pipeline"),
        Path("scripts"),
        Path("tests"),
    ]
    for root in roots:
        candidates = [root] if root.is_file() else sorted(p for p in root.rglob("*") if p.is_file())
        for path in candidates:
            if path.suffix == ".pyc" or "__pycache__" in path.parts:
                continue
            if path.is_relative_to(Path("docs/legacy")) or path in allowed:
                continue
            text = path.read_text(encoding="utf-8", errors="ignore")
            assert needle not in text, f"{path}: unexpected reference to {needle}"
