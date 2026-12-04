"""Tests for centralized QCThresholds and InputError CLI handling."""

from dataclasses import FrozenInstanceError
import pytest

from qpcr_pipeline import cli
from qpcr_pipeline.errors import InputError
from qpcr_pipeline.rdml_parser import parse_rdml
from qpcr_pipeline.thresholds import DEFAULT_THRESHOLDS, QCThresholds
from tests.conftest import write_minimal_rdml


def test_thresholds_defaults_and_frozen():
    assert DEFAULT_THRESHOLDS == QCThresholds()
    assert DEFAULT_THRESHOLDS.undetermined_cq == 45.0
    assert DEFAULT_THRESHOLDS.cq_sd_flag == 1.0
    assert DEFAULT_THRESHOLDS.cq_cv_flag_pct == 5.0
    assert DEFAULT_THRESHOLDS.tm_sd_flag_c == 1.5
    assert DEFAULT_THRESHOLDS.dcq_differential == 10.0
    assert DEFAULT_THRESHOLDS.melt_window_c == (70.0, 92.0)

    with pytest.raises(FrozenInstanceError):
        DEFAULT_THRESHOLDS.undetermined_cq = 40.0


def test_rdml_uses_custom_undetermined_threshold(tmp_path):
    rdml_path = write_minimal_rdml(tmp_path / "15-01-2026 - Test Run.rdml")
    custom = QCThresholds(undetermined_cq=40.0)
    _, wells = parse_rdml(rdml_path, thresholds=custom)
    undetermined = [w for w in wells if not w["Amplified"]]
    assert len(undetermined) == 1
    assert undetermined[0]["Cq_Adj"] == 40.0


def test_cli_main_catches_input_error(monkeypatch, capsys):
    def fake_run(_args):
        raise InputError("bad input file")

    monkeypatch.setattr(cli, "_run", fake_run)
    monkeypatch.setattr("sys.argv", ["qpcr-analyze", "dummy.rdml"])
    with pytest.raises(SystemExit) as excinfo:
        cli.main()
    assert excinfo.value.code == 2
    captured = capsys.readouterr()
    assert captured.err.strip() == "error: bad input file"
