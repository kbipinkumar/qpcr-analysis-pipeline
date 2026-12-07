"""Tests for optional qslib telemetry extraction (--telemetry on)."""

import builtins
import json
import sys
import types
from pathlib import Path
from unittest.mock import patch

import pandas as pd
import pytest

from qpcr_pipeline.cli import main as cli_main
from qpcr_pipeline.errors import InputError
from qpcr_pipeline.telemetry import extract_telemetry


class _FakePolarsDF:
    """Minimal polars-like DataFrame stub for tests."""

    def __init__(self, rows, columns):
        self._rows = list(rows)
        self.columns = list(columns)

    def to_dicts(self):
        return list(self._rows)

    def __len__(self):
        return len(self._rows)


def _make_fake_qslib(missing_cols=False):
    mod = types.ModuleType("qslib")
    mod.__version__ = "0.15.3"

    class _FakeExp:
        activestarttime = "2026-01-01T10:00:00Z"
        activeendtime = "2026-01-01T10:45:00Z"
        events = _FakePolarsDF([{"event": "start"}], ["event"])

        if missing_cols:
            temperatures = pd.DataFrame({("other", "heatsink"): [40.0, 41.0]})
            stages = _FakePolarsDF([], ["stage_index"])
            filter_data = None
        else:
            temperatures = pd.DataFrame({
                ("time", "seconds"): [0.0, 100.0, 200.0],
                ("other", "cover"): [104.8, 105.0, 105.2],
                ("sample", "avg"): [50.0, 95.0, 60.0],
                ("block", "avg"): [50.1, 94.5, 60.0],
            })
            stages = _FakePolarsDF(
                [{"stage_index": 1, "stage_name": "Hold", "start_seconds": 0.0, "end_seconds": 120.0}],
                ["stage_index", "stage", "stage_name", "start_time", "end_time", "start_seconds", "end_seconds"],
            )
            idx = pd.MultiIndex.from_tuples(
                [("SYBR", 1, 1, 1, 1), ("ROX", 1, 1, 1, 1)],
                names=["filter_set", "stage", "cycle", "step", "point"],
            )
            filter_data = pd.DataFrame({"val": [1.0, 2.0]}, index=idx)

    class _Experiment:
        @staticmethod
        def from_file(_path):
            return _FakeExp()

    mod.Experiment = _Experiment
    return mod


def test_extract_telemetry_happy_path(tmp_path):
    eds = tmp_path / "run.eds"
    eds.write_bytes(b"")
    fake = _make_fake_qslib(missing_cols=False)
    with patch.dict(sys.modules, {"qslib": fake}):
        tel = extract_telemetry(eds, {"lid_temp_c": 105.0})

    assert tel["qslib_version"] == "0.15.3"
    assert tel["duration_seconds"] == 200.0
    assert tel["cover_temp_c"]["median"] == 105.0
    assert tel["cover_vs_meta_lid_delta_c"] == 0.0
    assert tel["max_abs_sample_block_diff_c"] == 0.5
    assert len(tel["stages"]) == 1
    assert tel["stages"][0]["duration_seconds"] == 120.0
    assert tel["event_count"] == 1
    assert tel["filter_data_rows"] == 2
    assert tel["filter_sets"] == ["ROX", "SYBR"]
    assert tel["warnings"] == []


def test_extract_telemetry_missing_qslib_raises(tmp_path):
    eds = tmp_path / "run.eds"
    eds.write_bytes(b"")
    real_import = builtins.__import__

    def _blocking_import(name, *args, **kwargs):
        if name == "qslib":
            raise ImportError("No module named 'qslib'")
        return real_import(name, *args, **kwargs)

    with patch.dict(sys.modules, {"qslib": None}):
        with patch("builtins.__import__", side_effect=_blocking_import):
            with pytest.raises(InputError, match="qslib"):
                extract_telemetry(eds, {})


def test_extract_telemetry_non_eds_raises(tmp_path):
    rdml = tmp_path / "run.rdml"
    rdml.write_text("", encoding="utf-8")
    with pytest.raises(InputError, match="\\.eds"):
        extract_telemetry(rdml, {})


def test_extract_telemetry_schema_mismatch_warns_and_skips(tmp_path):
    eds = tmp_path / "run.eds"
    eds.write_bytes(b"")
    fake = _make_fake_qslib(missing_cols=True)
    with patch.dict(sys.modules, {"qslib": fake}):
        tel = extract_telemetry(eds, {})

    assert tel["duration_seconds"] is None
    assert tel["cover_temp_c"] is None
    assert tel["stages"] == []
    assert tel["filter_data_rows"] is None
    assert len(tel["warnings"]) >= 4


def test_cli_telemetry_on_writes_json_and_provenance(tmp_path, monkeypatch):
    from tests.conftest import write_synthetic_eds_v2

    eds = write_synthetic_eds_v2(tmp_path / "2026-01-01 - TelTest.eds")
    fake = _make_fake_qslib(missing_cols=False)
    monkeypatch.setattr(sys, "argv", ["qpcr-analyze", str(eds), "--stage", "reports", "--telemetry", "on"])
    with patch.dict(sys.modules, {"qslib": fake}):
        cli_main()

    out_dir = tmp_path / "2026-01-01 - TelTest_eds"
    tel_json = out_dir / "csv" / "2026-01-01 - TelTest - telemetry.json"
    assert tel_json.exists()
    prov = json.loads((out_dir / "provenance.json").read_text(encoding="utf-8"))
    assert prov["schema_version"] == 8
    assert prov["run"]["args"]["telemetry"] == "on"
    assert prov["telemetry"]["qslib_version"] == "0.15.3"
    md_text = (out_dir / "markdown" / "2026-01-01 - TelTest.md").read_text(encoding="utf-8")
    assert "Instrument Telemetry" in md_text
