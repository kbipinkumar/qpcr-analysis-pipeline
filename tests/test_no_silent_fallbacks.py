"""Tests for removing silent fallbacks (Change 3)."""

import logging
import os

import numpy as np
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

    import inspect
    assert "warnings_out" not in inspect.signature(build_pptx).parameters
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
    assert np.isnan(res["A"])
    assert len(w_default) == 1
    assert "NaN" in w_default[0]


def test_rdml_melt_window_and_xml_defaults_log_warnings(tmp_path, caplog):
    import zipfile
    from qpcr_pipeline.errors import InputError
    rdml_path = tmp_path / "15-01-2026 - Missing Defaults.rdml"
    # RDML without gradient high/low temps, with pcrFormat, and with melt temps outside (70, 92)
    xml_str = (
        '<?xml version="1.0" encoding="UTF-8"?>'
        '<rdml xmlns="http://www.rdml.org" version="1.1">'
        '<thermalCyclingConditions id="P1"><step><gradient><duration>30</duration></gradient></step></thermalCyclingConditions>'
        '<experiment id="E1"><run id="R1">'
        '<pcrFormat><rows>8</rows><columns>12</columns></pcrFormat>'
        '<react id="1"><sample id="S1"/><data><tar id="T1"/><cq>20.0</cq>'
        '<adp><cyc>1</cyc><fluor>100</fluor></adp>'
        '<mdp><tmp>55.0</tmp><fluor>500</fluor></mdp>'
        '<mdp><tmp>60.0</tmp><fluor>400</fluor></mdp>'
        '</data></react></run></experiment></rdml>'
    )
    with zipfile.ZipFile(rdml_path, "w") as zf:
        zf.writestr("rdml_data.xml", xml_str.encode("utf-8"))

    with caplog.at_level(logging.WARNING, logger="qpcr_pipeline"):
        meta, wells = parse_rdml(rdml_path)

    joined = "\n".join(meta["warnings"])
    assert "gradient bounds incomplete" in joined
    assert "Annealing_Temp_C set to NaN" in joined
    assert "1 well(s) had no melt points in 70–92 °C; used the global melt peak: A1." in joined
    assert np.isnan(wells[0]["Annealing_Temp_C"])

    # Missing pcrFormat must raise InputError (no 16x24 fallback)
    bad_rdml = tmp_path / "15-01-2026 - NoFormat.rdml"
    with zipfile.ZipFile(bad_rdml, "w") as zf:
        zf.writestr("rdml_data.xml", xml_str.replace("<pcrFormat><rows>8</rows><columns>12</columns></pcrFormat>", ""))
    with pytest.raises(InputError, match="pcrFormat"):
        parse_rdml(bad_rdml)


def test_rdml_melt_window_aggregates_many_wells(tmp_path, monkeypatch):
    import json
    wells = [(i, "SampleA", "Oligo1", 22.0) for i in range(1, 13)]
    rdml = write_minimal_rdml(
        tmp_path / "15-01-2026 - Melt Fallback.rdml",
        wells=wells,
        melt_temps=(55.0, 60.0),
    )
    monkeypatch.setattr("sys.argv", ["qpcr-analyze", str(rdml), "--stage", "analyze"])
    cli.main()
    prov = json.loads((tmp_path / "15-01-2026 - Melt Fallback_rdml" / "provenance.json").read_text(encoding="utf-8"))
    melt_msgs = [w for w in prov["warnings"] if "no melt points" in w]
    assert len(melt_msgs) == 1
    assert "12 well(s)" in melt_msgs[0]
    assert "+2 more" in melt_msgs[0]
    assert "A1" in melt_msgs[0] and "A10" in melt_msgs[0]


def test_cli_logging_deduplicates_stderr_and_counts_provenance_warnings(tmp_path, monkeypatch, capsys):
    import json
    rdml = write_minimal_rdml(tmp_path / "15-01-2026 - Dedupe.rdml")
    orig_parse = cli.parse_rdml

    def noisy_parse(*args, **kwargs):
        res = orig_parse(*args, **kwargs)
        for _ in range(3):
            cli.logger.warning("repeated synthetic warning")
        return res

    monkeypatch.setattr(cli, "parse_rdml", noisy_parse)
    monkeypatch.setattr("sys.argv", ["qpcr-analyze", str(rdml), "--stage", "analyze"])
    cli.main()

    err = capsys.readouterr().err
    assert err.count("repeated synthetic warning") == 1
    prov = json.loads((tmp_path / "15-01-2026 - Dedupe_rdml" / "provenance.json").read_text(encoding="utf-8"))
    assert "repeated synthetic warning (×3)" in prov["warnings"]


def test_default_operator_fallback_logs_warning(tmp_path, monkeypatch):
    import json
    import zipfile
    rdml_path = tmp_path / "15-01-2026 - No Operator.rdml"
    xml_str = (
        '<?xml version="1.0" encoding="UTF-8"?>'
        '<rdml xmlns="http://www.rdml.org" version="1.1">'
        '<experimenter id="admin"/>'
        '<experiment id="E1"><run id="R1">'
        '<pcrFormat><rows>16</rows><columns>24</columns></pcrFormat>'
        '<react id="1"><sample id="S1"/><data><tar id="T1"/><cq>20.0</cq>'
        '<adp><cyc>1</cyc><fluor>100</fluor></adp>'
        '<mdp><tmp>75.0</tmp><fluor>500</fluor></mdp>'
        '<mdp><tmp>80.0</tmp><fluor>400</fluor></mdp>'
        '</data></react></run></experiment></rdml>'
    )
    with zipfile.ZipFile(rdml_path, "w") as zf:
        zf.writestr("rdml_data.xml", xml_str.encode("utf-8"))

    monkeypatch.setattr("sys.argv", ["qpcr-analyze", str(rdml_path), "--stage", "analyze"])
    cli.main()
    prov = json.loads((tmp_path / "15-01-2026 - No Operator_rdml" / "provenance.json").read_text(encoding="utf-8"))
    assert prov["run"]["operator"] == {"value": "—", "source": "default"}
    assert any("default placeholder" in w for w in prov["warnings"])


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

    out_root = tmp_path / "15-01-2026 - Locked Run_rdml"
    assert not list((out_root / "png").glob("*"))
    assert not list((out_root / "svg").glob("*"))
    assert not list((out_root / "pptx").glob("*"))


def test_mkstemp_permission_error_aborts_cleanly(tmp_path, monkeypatch, capsys):
    import tempfile
    rdml = write_minimal_rdml(tmp_path / "15-01-2026 - Unwritable.rdml")

    def fail_mkstemp(*args, **kwargs):
        raise PermissionError("directory not writable")

    monkeypatch.setattr(tempfile, "mkstemp", fail_mkstemp)
    monkeypatch.setattr("sys.argv", ["qpcr-analyze", str(rdml), "--stage", "analyze"])

    with pytest.raises(SystemExit) as excinfo:
        cli.main()
    assert excinfo.value.code == 2
    err = capsys.readouterr().err.lower()
    assert "error:" in err
    assert "cannot write to output directory" in err
    assert "excel" not in err


def test_resolve_operator_preserves_eds_source():
    op, src = cli._resolve_operator(None, {"experimenter_id": "Alice"}, {}, "eds")
    assert (op, src) == ("Alice", "eds")


def test_dedupe_filter_distinguishes_log_levels():
    import logging
    flt = cli._DedupeFilter()
    r_info = logging.LogRecord("qpcr_pipeline", logging.INFO, "x.py", 1, "same msg", (), None)
    r_warn1 = logging.LogRecord("qpcr_pipeline", logging.WARNING, "x.py", 1, "same msg", (), None)
    r_warn2 = logging.LogRecord("qpcr_pipeline", logging.WARNING, "x.py", 1, "same msg", (), None)
    assert flt.filter(r_info) is True
    assert flt.filter(r_warn1) is True
    assert flt.filter(r_warn2) is False
