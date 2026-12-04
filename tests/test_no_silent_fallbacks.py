"""Tests for removing silent fallbacks (Change 3)."""

import logging
import os

import openpyxl
import pytest

from qpcr_pipeline import cli
from qpcr_pipeline.design_parser import parse_xlsx_recipe
from qpcr_pipeline.errors import InputError
from qpcr_pipeline.plotting import get_sample_color_map
from qpcr_pipeline.pptx_builder import build_pptx
from qpcr_pipeline.qc_metrics import build_summary_and_qc
from qpcr_pipeline.rdml_parser import map_rows_to_temps, parse_rdml
from tests.conftest import make_wells_df, write_minimal_rdml


def test_auto_discover_ignores_unrelated_siblings(tmp_path, caplog):
    run_file = tmp_path / "15-01-2026 - My Run.rdml"
    run_file.write_bytes(b"")
    # Unrelated single matching files in same directory must be ignored
    (tmp_path / "Other Experiment.md").write_text("# Objective\nTest", encoding="utf-8")
    (tmp_path / "Other Setup.xlsx").write_bytes(b"")
    (tmp_path / "Other Deck.pptx").write_bytes(b"")

    with caplog.at_level(logging.INFO, logger="qpcr_pipeline"):
        assert cli.auto_discover(run_file, ".md") is None
        assert cli.auto_discover(run_file, ".xlsx") is None
        assert cli.auto_discover(run_file, ".pptx") is None

    assert any("skipping" in r.message.lower() for r in caplog.records)

    # Exact same-stem companion IS discovered
    exact_md = tmp_path / "15-01-2026 - My Run.md"
    exact_md.write_text("# Objective\nTest", encoding="utf-8")
    assert cli.auto_discover(run_file, ".md") == exact_md


@pytest.mark.parametrize("flag", ["--md", "--xlsx", "--pptx"])
def test_explicit_missing_companion_raises_input_error(tmp_path, monkeypatch, capsys, flag):
    rdml = write_minimal_rdml(tmp_path / "15-01-2026 - Run.rdml")
    missing = tmp_path / "does_not_exist.txt"
    monkeypatch.setattr("sys.argv", ["qpcr-analyze", str(rdml), flag, str(missing), "--stage", "analyze"])

    with pytest.raises(SystemExit) as excinfo:
        cli.main()
    assert excinfo.value.code == 2
    assert "error:" in capsys.readouterr().err


def test_corrupt_xlsx_raises_input_error(tmp_path):
    bad_xlsx = tmp_path / "corrupt.xlsx"
    bad_xlsx.write_bytes(b"not a valid zip or xlsx")
    with pytest.raises(InputError, match="corrupt.xlsx"):
        parse_xlsx_recipe(bad_xlsx)


def test_unlocatable_xlsx_table_logs_warning(tmp_path, caplog):
    wb = openpyxl.Workbook()
    ws = wb.active
    ws["A1"] = "Just one cell"
    xlsx_path = tmp_path / "empty_recipe.xlsx"
    wb.save(xlsx_path)

    with caplog.at_level(logging.WARNING, logger="qpcr_pipeline"):
        cols, rows, vol = parse_xlsx_recipe(xlsx_path)
    assert (cols, rows, vol) == ([], [], "")
    assert any("setup recipe omitted" in r.message and "empty_recipe.xlsx" in r.message for r in caplog.records)


def test_corrupt_pptx_template_logs_warning(tmp_path, caplog):
    bad_pptx = tmp_path / "bad_template.pptx"
    bad_pptx.write_bytes(b"not a pptx")
    wells_df = make_wells_df([{"Well": "A1", "Column": 1, "Template": "SampleA", "Cq": 20.0, "Amplified": True}])
    summary_df, qc_flags = build_summary_and_qc(wells_df)
    png_dir, svg_dir, pptx_dir = tmp_path / "png", tmp_path / "svg", tmp_path / "pptx"
    for d in (png_dir, svg_dir, pptx_dir):
        d.mkdir()
    from PIL import Image
    import numpy as np
    Image.new("RGB", (100, 50), "white").save(png_dir / "run - Cq_Comparison.png")
    wells_raw = [dict(r, cycs=np.array([1.0]), fls=np.array([1.0]), tmps=np.array([80.0]), dflt=np.array([1.0])) for r in wells_df.to_dict("records")]

    with caplog.at_level(logging.WARNING, logger="qpcr_pipeline"):
        out = build_pptx(
            "run", "15-01-2026", "Title", "Op", {}, {}, [], [], "",
            summary_df, wells_df, wells_raw, qc_flags, False, get_sample_color_map(["SampleA"]),
            png_dir, svg_dir, pptx_dir, template_pptx=bad_pptx,
        )
    assert out.exists()
    assert any("bad_template.pptx" in r.message for r in caplog.records)


def test_rdml_temp_fallback_logs_warning_and_records_meta(tmp_path, caplog):
    rdml = write_minimal_rdml(tmp_path / "15-01-2026 - Run.rdml")
    with caplog.at_level(logging.WARNING, logger="qpcr_pipeline"):
        meta, _ = parse_rdml(rdml, md_temps=[55, 60])  # mismatch: 1 row vs 2 md_temps
    assert len(meta["warnings"]) == 1
    assert "gradient interpolation" in meta["warnings"][0]
    assert any("gradient interpolation" in r.message for r in caplog.records)

    w_default = []
    res = map_rows_to_temps(["A"], [], grad_high=None, grad_low=None, warnings_out=w_default)
    assert res == {"A": 60.0}
    assert len(w_default) == 1
    assert "60.0" in w_default[0]


def test_locked_csv_permission_error_aborts_before_downstream(tmp_path, monkeypatch, capsys):
    rdml = write_minimal_rdml(tmp_path / "15-01-2026 - Locked Run.rdml")

    def fail_replace(src, dst):
        raise PermissionError("locked by Excel")

    monkeypatch.setattr(os, "replace", fail_replace)
    monkeypatch.setattr("sys.argv", ["qpcr-analyze", str(rdml), "--stage", "pptx"])

    with pytest.raises(SystemExit) as excinfo:
        cli.main()
    assert excinfo.value.code == 2
    err = capsys.readouterr().err
    assert "error:" in err
    assert "close it in excel" in err.lower()

    out_root = tmp_path / "15-01-2026 - Locked Run"
    assert not list((out_root / "png").glob("*"))
    assert not list((out_root / "svg").glob("*"))
    assert not list((out_root / "pptx").glob("*"))
