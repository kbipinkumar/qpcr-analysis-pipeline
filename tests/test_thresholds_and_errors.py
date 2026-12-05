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


def test_plot_cq_comparison_scales_ylim_with_threshold(tmp_path, monkeypatch):
    import matplotlib.pyplot as plt
    from matplotlib.figure import Figure
    from qpcr_pipeline.plotting import get_sample_color_map, plot_cq_comparison
    from qpcr_pipeline.qc_metrics import build_summary_and_qc
    from tests.conftest import make_wells_df

    wells_df = make_wells_df([{"Well": "A1", "Column": 1, "Template": "SampleA", "Cq": float("nan"), "Cq_Adj": 60.0, "Amplified": False}])
    summary_df, _ = build_summary_and_qc(wells_df)
    captured_ylims = []
    orig_close = plt.close

    def capture_close(fig=None):
        if isinstance(fig, Figure) and fig.axes:
            captured_ylims.append(fig.axes[0].get_ylim())
        orig_close(fig)

    monkeypatch.setattr(plt, "close", capture_close)
    plt.close("all")
    png_dir, svg_dir = tmp_path / "png", tmp_path / "svg"
    png_dir.mkdir()
    svg_dir.mkdir()
    plot_cq_comparison(
        summary_df, png_dir, svg_dir, "run", get_sample_color_map(["SampleA"]),
        thresholds=QCThresholds(undetermined_cq=60.0),
    )
    assert captured_ylims and captured_ylims[0][1] == pytest.approx(67.0)


def test_cli_version_flag(monkeypatch, capsys):
    monkeypatch.setattr("sys.argv", ["qpcr-analyze", "--version"])
    with pytest.raises(SystemExit) as excinfo:
        cli.main()
    assert excinfo.value.code == 0
    out = capsys.readouterr().out.strip()
    assert out.startswith("qpcr-analyze ")
