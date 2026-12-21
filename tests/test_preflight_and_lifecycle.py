"""Tests for preflight output lock checks and provenance status lifecycle."""

import builtins
import json
from pathlib import Path

from pptx.presentation import Presentation
import pytest

from qpcr_pipeline import cli
from qpcr_pipeline.errors import InputError
from qpcr_pipeline.io_utils import preflight_output_dirs
from tests.conftest import write_minimal_rdml


def test_preflight_locked_pptx_aborts_before_generation(tmp_path, monkeypatch, capsys):
    rdml = write_minimal_rdml(tmp_path / "15-01-2026 - Locked Pptx.rdml")
    out_root = tmp_path / "15-01-2026 - Locked Pptx_rdml"
    pptx_dir = out_root / "pptx"
    pptx_dir.mkdir(parents=True)
    locked_pptx = pptx_dir / "15-01-2026 - Locked Pptx.pptx"
    locked_pptx.write_bytes(b"existing")

    real_open = builtins.open

    def fake_open(file, mode="r", *args, **kwargs):
        if "ab" in str(mode) and str(file).endswith(".pptx"):
            raise PermissionError("held by PowerPoint")
        return real_open(file, mode, *args, **kwargs)

    monkeypatch.setattr(builtins, "open", fake_open)
    monkeypatch.setattr("sys.argv", ["qpcr-analyze", str(rdml), "--stage", "pptx"])

    with pytest.raises(SystemExit) as excinfo:
        cli.main()
    assert excinfo.value.code == 2
    err = capsys.readouterr().err
    assert "error:" in err
    assert str(locked_pptx) in err

    # Nothing new written besides directories and failed provenance.json
    assert not list((out_root / "csv").glob("*"))
    assert not list((out_root / "png").glob("*"))
    assert not list((out_root / "svg").glob("*"))
    prov = json.loads((out_root / "provenance.json").read_text(encoding="utf-8"))
    assert prov["status"] == "failed"
    assert prov["error"]["type"] == "InputError"
    assert prov["outputs"] == []


def test_midrun_pptx_save_permission_error_produces_input_error_and_failed_provenance(tmp_path, monkeypatch, capsys):
    rdml = write_minimal_rdml(tmp_path / "15-01-2026 - Midrun Lock.rdml")
    out_root = tmp_path / "15-01-2026 - Midrun Lock_rdml"

    def fail_save(self, *args, **kwargs):
        raise PermissionError("locked mid-run")

    monkeypatch.setattr(Presentation, "save", fail_save)
    monkeypatch.setattr("sys.argv", ["qpcr-analyze", str(rdml), "--stage", "pptx"])

    with pytest.raises(SystemExit) as excinfo:
        cli.main()
    assert excinfo.value.code == 2
    err = capsys.readouterr().err
    assert "error:" in err
    assert "15-01-2026 - Midrun Lock.pptx" in err

    prov = json.loads((out_root / "provenance.json").read_text(encoding="utf-8"))
    assert prov["status"] == "failed"
    assert prov["error"]["type"] == "InputError"
    out_paths = [e["path"] for e in prov["outputs"]]
    assert "csv/15-01-2026 - Midrun Lock.csv" in out_paths
    assert "png/15-01-2026 - Midrun Lock - Cq_Comparison.png" in out_paths


def test_provisional_incomplete_provenance_written_before_preflight(tmp_path, monkeypatch):
    rdml = write_minimal_rdml(tmp_path / "15-01-2026 - Provisional.rdml")
    out_root = tmp_path / "15-01-2026 - Provisional_rdml"
    observed = {}

    def spy_preflight(dirs, stage, pdf_engine=None):
        prov = json.loads((out_root / "provenance.json").read_text(encoding="utf-8"))
        observed["status"] = prov["status"]
        observed["outputs"] = prov["outputs"]

    monkeypatch.setattr(cli, "preflight_output_dirs", spy_preflight)
    monkeypatch.setattr("sys.argv", ["qpcr-analyze", str(rdml), "--stage", "analyze"])
    cli.main()

    assert observed == {"status": "incomplete", "outputs": []}
    final_prov = json.loads((out_root / "provenance.json").read_text(encoding="utf-8"))
    assert final_prov["status"] == "complete"


def test_preflight_reports_multiple_locked_files(tmp_path, monkeypatch):
    csv_dir = tmp_path / "csv"
    pptx_dir = tmp_path / "pptx"
    csv_dir.mkdir()
    pptx_dir.mkdir()
    f1 = csv_dir / "a.csv"
    f2 = pptx_dir / "b.pptx"
    f1.write_text("x", encoding="utf-8")
    f2.write_bytes(b"y")

    real_open = builtins.open

    def fail_both(file, mode="r", *args, **kwargs):
        if "ab" in str(mode) and Path(file) in (f1, f2):
            raise PermissionError("locked")
        return real_open(file, mode, *args, **kwargs)

    monkeypatch.setattr(builtins, "open", fail_both)
    with pytest.raises(InputError) as excinfo:
        preflight_output_dirs({"csv": csv_dir, "pptx": pptx_dir}, "pptx")
    msg = str(excinfo.value)
    assert str(f1) in msg
    assert str(f2) in msg


def test_early_parse_failure_replaces_old_provenance_with_failed(tmp_path, monkeypatch):
    rdml = write_minimal_rdml(tmp_path / "15-01-2026 - Early Fail.rdml")
    bad_xlsx = tmp_path / "15-01-2026 - Early Fail.xlsx"
    bad_xlsx.write_bytes(b"corrupt xlsx bytes")
    out_root = tmp_path / "15-01-2026 - Early Fail_rdml"
    out_root.mkdir()
    (out_root / "provenance.json").write_text('{"status": "complete", "stale": true}', encoding="utf-8")

    monkeypatch.setattr("sys.argv", ["qpcr-analyze", str(rdml), "--stage", "analyze"])
    with pytest.raises(SystemExit) as excinfo:
        cli.main()
    assert excinfo.value.code == 2

    prov = json.loads((out_root / "provenance.json").read_text(encoding="utf-8"))
    assert "stale" not in prov
    assert prov["status"] == "failed"
    assert prov["error"]["type"] == "InputError"
