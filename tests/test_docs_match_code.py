"""Guard tests ensuring documentation symbols match code and avoid bare parameter literals."""

from dataclasses import fields
from pathlib import Path
import re

from qpcr_pipeline.eds_params import EdsAnalysisParams
from qpcr_pipeline.thresholds import QCThresholds

DOC_FILES = [
    Path("docs/formats.md"),
    Path("docs/NOT_IMPLEMENTED.md"),
    Path("docs/usage.md"),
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


def test_readme_cli_flags_exist_in_argparse():
    from qpcr_pipeline.cli_args import build_arg_parser

    parser = build_arg_parser()
    known_flags = set(parser._option_string_actions.keys())
    pip_flags = {"--no-build-isolation", "--no-deps"}
    readme_text = Path("README.md").read_text(encoding="utf-8")
    flags_in_readme = {
        flag
        for flag in re.findall(r"`(--[a-z][a-z0-9-]*)", readme_text)
        if flag not in pip_flags
    }
    assert flags_in_readme, "Expected CLI flags in README.md"
    missing = sorted(flags_in_readme - known_flags)
    assert not missing, f"README.md documents unknown CLI flag(s): {missing}"


def test_example_companion_markdown_files_parse_cleanly():
    from qpcr_pipeline.design_parser import parse_md_design

    qpcr_md = Path("docs/examples/qpcr_design_notes.example.md")
    oligo_md = Path("docs/examples/oligo_fluorescence_notes.example.md")
    assert qpcr_md.is_file()
    assert oligo_md.is_file()

    q_info = parse_md_design(qpcr_md)
    assert q_info["operator"] == "Jane Doe"
    assert q_info["objective"]
    assert q_info["temps_mentioned"] == [55, 58, 60]
    assert q_info["target_primer_map"] == {
        "Target 1": "Primer_F1-Primer_R1",
        "Target 2": "Primer_F2-Primer_R2",
    }
    assert q_info["md_total_vol"] == "10.0 µL"
    assert q_info["request_specificity"] is True

    o_info = parse_md_design(oligo_md)
    assert o_info["operator"] == "Jane Doe"
    assert o_info["objective"]
    assert o_info["fluorescent_oligos"] == ["Probe_A", "Probe_B"]
    assert len(o_info["complement_oligos"]) == 2
    assert len(o_info["plate_samples"]) == 3
    assert o_info["read_temperatures"] == [25, 50, 25]

    sc_md = Path("docs/examples/qpcr_standard_curve_notes.example.md")
    assert sc_md.is_file()
    sc_info = parse_md_design(sc_md)
    assert len(sc_info["sample_concentrations"]) == 11
