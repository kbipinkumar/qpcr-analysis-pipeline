"""Guard tests: QCThresholds and EdsAnalysisParams are wired and active."""

import ast
from dataclasses import fields
from pathlib import Path

import numpy as np
import pytest

from qpcr_pipeline.eds_params import DEFAULT_EDS_PARAMS, EdsAnalysisParams
from qpcr_pipeline.eds_parser import parse_eds
from qpcr_pipeline.thresholds import QCThresholds
from tests.conftest import write_synthetic_eds_v1_mc, write_synthetic_eds_v2


def test_undetermined_cq_wired_v1_and_v2(tmp_path):
    custom_thr = QCThresholds(undetermined_cq=99.0)

    v1 = write_synthetic_eds_v1_mc(tmp_path / "10-01-2026 - Thr V1.eds")
    _, w1 = parse_eds(v1, thresholds=custom_thr)
    undet_v1 = [w for w in w1 if not w["Amplified"]]
    assert undet_v1 and all(w["Cq_Adj"] == pytest.approx(99.0) for w in undet_v1)

    v2 = write_synthetic_eds_v2(tmp_path / "10-01-2026 - Thr V2.eds")
    _, w2 = parse_eds(v2, thresholds=custom_thr)
    undet_v2 = [w for w in w2 if not w["Amplified"]]
    assert undet_v2 and all(w["Cq_Adj"] == pytest.approx(99.0) for w in undet_v2)


def test_v1_melt_window_wired(tmp_path):
    # Peak at 82.0 C: inside (75, 90) vs outside (70, 78)
    v1 = write_synthetic_eds_v1_mc(tmp_path / "10-01-2026 - MeltWin.eds")
    _, w_in = parse_eds(v1, thresholds=QCThresholds(melt_window_c=(75.0, 90.0)))
    _, w_out = parse_eds(v1, thresholds=QCThresholds(melt_window_c=(70.0, 78.0)))
    assert w_in[0]["Tm_C"] == pytest.approx(82.0, abs=0.5)
    assert w_out[0]["Tm_C"] <= 78.0


def test_all_eds_analysis_params_referenced_in_v1_parser():
    attr_refs = set()
    for p in (
        Path("qpcr_pipeline/eds_v1_parser.py"),
        Path("qpcr_pipeline/eds_v1_vendor.py"),
        Path("qpcr_pipeline/eds_v1_heuristic.py"),
    ):
        tree = ast.parse(p.read_text(encoding="utf-8"))
        attr_refs.update(
            node.attr
            for node in ast.walk(tree)
            if isinstance(node, ast.Attribute) and isinstance(node.value, ast.Name) and node.value.id == "params"
        )
    expected = {f.name for f in fields(EdsAnalysisParams)}
    missing = expected - attr_refs
    assert not missing, f"Dead EdsAnalysisParams fields not read in v1 parser modules: {missing}"


def test_eds_analysis_params_affect_outputs(tmp_path):
    """Exercised fields change outputs when perturbed; non-exercised edge fields are documented."""
    eds = write_synthetic_eds_v1_mc(
        tmp_path / "10-01-2026 - Params.eds",
        melt_temps=list(np.linspace(60.0, 95.0, 120)),
    )
    _, base_wells = parse_eds(eds, params=DEFAULT_EDS_PARAMS)
    base_cq = base_wells[0]["Cq"]
    base_tm_h = base_wells[0]["Melt_Peak_dFdT"]
    base_rox = base_wells[0]["ROX_Median"]

    # Exercised fields:
    # - rox_floor: raising above ROX=1000 changes Rn and Cq
    _, w = parse_eds(eds, params=EdsAnalysisParams(rox_floor=2000.0))
    assert w[0]["Cq"] != pytest.approx(base_cq)

    # - baseline_start_idx: changing start cycle changes baseline fit and Cq
    _, w = parse_eds(eds, params=EdsAnalysisParams(baseline_start_idx=5))
    assert w[0]["Cq"] != pytest.approx(base_cq)

    # - baseline_scan_start_cycle: pushing scan start into the sigmoid rise shifts b_end and Cq
    _, w = parse_eds(eds, params=EdsAnalysisParams(baseline_scan_start_cycle=25))
    assert w[0]["Cq"] != pytest.approx(base_cq)

    # - threshold_floor: raising floor raises threshold and shifts Cq
    _, w = parse_eds(eds, params=EdsAnalysisParams(threshold_floor=0.5))
    assert w[0]["Cq"] != pytest.approx(base_cq)

    # - threshold_sd_mult: raising multiplier shifts threshold and Cq
    _, w = parse_eds(eds, params=EdsAnalysisParams(threshold_sd_mult=50.0))
    assert w[0]["Cq"] != pytest.approx(base_cq)

    # - min_peak_drn: setting above max(dRn) suppresses amplification call
    _, w = parse_eds(eds, params=EdsAnalysisParams(min_peak_drn=10.0))
    assert np.isnan(w[0]["Cq"])

    # - rox_dye_name: using absent dye name disables ROX normalisation
    _, w = parse_eds(eds, params=EdsAnalysisParams(rox_dye_name="NO_SUCH_DYE"))
    assert w[0]["ROX_Normalised"] is False
    assert np.isnan(w[0]["ROX_Median"]) and not np.isnan(base_rox)

    # - melt_smooth_min_points / melt_smooth_window: smoothing changes peak height
    _, w = parse_eds(eds, params=EdsAnalysisParams(melt_smooth_min_points=500))
    assert w[0]["Melt_Peak_dFdT"] != pytest.approx(base_tm_h)
    _, w = parse_eds(eds, params=EdsAnalysisParams(melt_smooth_window=21))
    assert w[0]["Melt_Peak_dFdT"] != pytest.approx(base_tm_h)

    # Non-exercised edge-case fields in this curve:
    # - baseline_min_end_cycle: only applies when no rise is detected before len(rn_amp) - 1 on short runs (<13 cycles)
    # - baseline_consec_points, baseline_min_res_sd, baseline_step_min_delta, baseline_step_sd_mult,
    #   baseline_end_rise_min: control adaptive b_end trigger; our steep sigmoid triggers at scan_start=15 regardless
    # - baseline_fallback_res_sd: only used when b_end <= b_start + 1
    # - cq_search_back_cycles: only shifts crossing if threshold was crossed >3 cycles before b_end


def test_method_descriptions_reflect_params(tmp_path):
    eds = write_synthetic_eds_v1_mc(tmp_path / "10-01-2026 - Desc.eds")
    custom = EdsAnalysisParams(threshold_floor=0.075, threshold_sd_mult=12.5, rox_floor=2.5)
    meta, _ = parse_eds(eds, params=custom)
    assert "0.075" in meta["cq_method"]
    assert "12.5" in meta["cq_method"]
    assert "2.5" in meta["bg_method"]
