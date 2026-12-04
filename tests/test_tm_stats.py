"""Tests for amplified-only Tm statistics and NaN SD formatting."""

import math
import numpy as np
import pytest
from pptx import Presentation

from qpcr_pipeline.plotting import get_sample_color_map
from qpcr_pipeline.pptx_builder import build_pptx
from qpcr_pipeline.qc_metrics import build_summary_and_qc
from qpcr_pipeline.report_writer import build_markdown
from tests.conftest import make_wells_df


def test_tm_stats_exclude_non_amplified_wells():
    # Two amplified wells at Tm 82.0, 82.2 and one non-amplified well with wild noise Tm 70.0.
    rows = [
        {"Well": "A1", "Column": 1, "Template": "SampleA", "Cq": 20.0, "Amplified": True, "Tm_C": 82.0, "Melt_Peak_dFdT": 300.0},
        {"Well": "A2", "Column": 2, "Template": "SampleA", "Cq": 20.2, "Amplified": True, "Tm_C": 82.2, "Melt_Peak_dFdT": 320.0},
        {"Well": "A3", "Column": 3, "Template": "SampleA", "Cq": np.nan, "Amplified": False, "Tm_C": 70.0, "Melt_Peak_dFdT": 5.0},
    ]
    summary, qc_flags = build_summary_and_qc(make_wells_df(rows))
    row = summary.iloc[0]

    assert row["Mean_Tm_C"] == pytest.approx(82.1)
    assert row["SD_Tm_C"] == pytest.approx(0.14, abs=0.01)
    assert row["Mean_Melt_dFdT"] == pytest.approx(310.0)
    # Must NOT trigger Tm shift due to the non-amplified well at 70.0
    assert not any("Tm shift" in f["Flag"] for f in qc_flags)


def test_single_amplified_well_gives_nan_sd_and_no_nan_text(tmp_path):
    rows = [
        {"Well": "A1", "Column": 1, "Template": "SampleA", "Cq": 25.0, "Amplified": True, "Tm_C": 83.5, "Melt_Peak_dFdT": 200.0},
        {"Well": "A2", "Column": 2, "Template": "SampleA", "Cq": np.nan, "Amplified": False, "Tm_C": 71.0, "Melt_Peak_dFdT": 3.0},
    ]
    wells_df = make_wells_df(rows)
    summary, qc_flags = build_summary_and_qc(wells_df)
    row = summary.iloc[0]

    assert row["Mean_Tm_C"] == pytest.approx(83.5)
    assert math.isnan(row["SD_Tm_C"])
    assert math.isnan(row["SD_Cq"])
    assert "n/a" in row["Melt_Curve_Analysis"]
    assert "nan" not in row["Melt_Curve_Analysis"].lower()
    assert not any("Tm shift" in f["Flag"] for f in qc_flags)

    md = build_markdown(
        "test", "15-01-2026", "Title", "Op", {}, {}, [], [], "",
        summary, wells_df, qc_flags, include_specificity=False, png_dir=tmp_path,
    )
    assert "± n/a" in md
    assert "± nan" not in md.lower()

    # Check PPTX summary table formatting renders "n/a" instead of "nan"
    png_dir = tmp_path / "png"
    svg_dir = tmp_path / "svg"
    pptx_dir = tmp_path / "pptx"
    for d in (png_dir, svg_dir, pptx_dir):
        d.mkdir()
    # Create dummy Cq_Comparison.png so build_pptx can embed it
    from PIL import Image
    Image.new("RGB", (100, 50), color="white").save(png_dir / "test - Cq_Comparison.png")
    wells_raw = [dict(r, cycs=np.array([1.0, 2.0]), fls=np.array([10.0, 20.0]), tmps=np.array([75.0, 85.0]), dflt=np.array([5.0, 10.0])) for r in wells_df.to_dict("records")]
    out_pptx = build_pptx(
        "test", "15-01-2026", "Title", "Op", {}, {}, [], [], "",
        summary, wells_df, wells_raw, qc_flags, False, get_sample_color_map(["SampleA"]),
        png_dir, svg_dir, pptx_dir,
    )
    prs = Presentation(str(out_pptx))
    all_text = "\n".join(
        sh.text_frame.text if sh.has_text_frame else "\n".join(c.text for r in sh.table.rows for c in r.cells)
        for sl in prs.slides for sh in sl.shapes if sh.has_text_frame or sh.has_table
    )
    assert "± n/a" in all_text
    assert "± nan" not in all_text.lower()


def test_zero_amplified_wells_gives_nan_mean_and_noise_message():
    rows = [
        {"Well": "A1", "Column": 1, "Template": "SampleA", "Cq": np.nan, "Amplified": False, "Tm_C": 72.0, "Melt_Peak_dFdT": 4.0},
        {"Well": "A2", "Column": 2, "Template": "SampleA", "Cq": np.nan, "Amplified": False, "Tm_C": 74.0, "Melt_Peak_dFdT": 6.0},
    ]
    summary, _ = build_summary_and_qc(make_wells_df(rows))
    row = summary.iloc[0]

    assert math.isnan(row["Mean_Tm_C"])
    assert math.isnan(row["SD_Tm_C"])
    assert math.isnan(row["Mean_Melt_dFdT"])
    assert "No amplicon peak (flat baseline; noise max slope at 73.0 °C, -dF/dT=5.0)" == row["Melt_Curve_Analysis"]


def test_tm_shift_flag_lists_only_amplified_wells():
    rows = [
        {"Well": "A1", "Column": 1, "Template": "SampleA", "Cq": 20.0, "Amplified": True, "Tm_C": 80.0},
        {"Well": "A2", "Column": 2, "Template": "SampleA", "Cq": 20.1, "Amplified": True, "Tm_C": 84.0},
        {"Well": "A3", "Column": 3, "Template": "SampleA", "Cq": np.nan, "Amplified": False, "Tm_C": 71.0},
    ]
    _, qc_flags = build_summary_and_qc(make_wells_df(rows))
    tm_flags = [f["Flag"] for f in qc_flags if "Tm shift" in f["Flag"]]
    assert len(tm_flags) == 1
    assert "A1=80.0°C" in tm_flags[0]
    assert "A2=84.0°C" in tm_flags[0]
    assert "A3=" not in tm_flags[0]


def test_amplified_well_without_melt_data_reports_unavailable():
    rows = [
        {"Well": "A1", "Column": 1, "Template": "SampleA", "Cq": 22.0, "Amplified": True, "Tm_C": np.nan, "Melt_Peak_dFdT": np.nan},
    ]
    summary, _ = build_summary_and_qc(make_wells_df(rows))
    assert summary.iloc[0]["Melt_Curve_Analysis"] == "Melt curve data unavailable"
