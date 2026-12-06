"""Tests for partial-dropout handling, Delta Cq computation, and specificity logic."""

from itertools import product
import math

import numpy as np
import pytest

from qpcr_pipeline.qc_metrics import build_summary_and_qc
from qpcr_pipeline.report_writer import build_markdown
from tests.conftest import make_wells_df


def _build_sweep_cases():
    cases = []
    for n_templates in (1, 2, 3):
        for n_rep in (1, 2, 3):
            for amp_counts in product(range(n_rep + 1), repeat=n_templates):
                cases.append((n_templates, n_rep, amp_counts))
    return cases


@pytest.mark.parametrize("n_templates,n_rep,amp_counts", _build_sweep_cases())
def test_specificity_sweep_exhaustive(n_templates, n_rep, amp_counts):
    rows = []
    base_cqs = [16.5, 22.0, 31.0]
    col = 1
    for t_idx, n_amp in enumerate(amp_counts):
        tmpl = f"Sample{t_idx + 1}"
        for rep_idx in range(n_rep):
            cq = base_cqs[t_idx] + rep_idx * 0.1 if rep_idx < n_amp else np.nan
            rows.append({
                "Well": f"A{col}",
                "Column": col,
                "Template": tmpl,
                "Cq": cq,
                "Amplified": rep_idx < n_amp,
            })
            col += 1

    df = make_wells_df(rows)
    summary, _ = build_summary_and_qc(df)
    assert len(summary) == n_templates

    for t_idx, n_amp in enumerate(amp_counts):
        row = summary.iloc[t_idx]
        spec = row["Specificity_Assessment"]
        assert isinstance(spec, str) and len(spec.strip()) > 0
        assert row["Delta_Cq_Bound"] in {"exact", "lower_bound", "none"}
        if n_amp > 0:
            assert "No amplification" not in spec


def test_partial_dropout_single_amplifying_template():
    rows = [
        {"Well": "A1", "Column": 1, "Template": "Mutant", "Cq": 24.0, "Amplified": True},
        {"Well": "A2", "Column": 2, "Template": "Mutant", "Cq": 24.4, "Amplified": True},
        {"Well": "A3", "Column": 3, "Template": "Mutant", "Cq": np.nan, "Amplified": False},
        {"Well": "A4", "Column": 4, "Template": "Wildtype", "Cq": np.nan, "Amplified": False},
        {"Well": "A5", "Column": 5, "Template": "Wildtype", "Cq": np.nan, "Amplified": False},
        {"Well": "A6", "Column": 6, "Template": "Wildtype", "Cq": np.nan, "Amplified": False},
    ]
    summary, qc_flags = build_summary_and_qc(make_wells_df(rows))
    mut = summary[summary["Template"] == "Mutant"].iloc[0]
    wt = summary[summary["Template"] == "Wildtype"].iloc[0]

    assert "Partial amplification (2/3; Mutant)" == mut["Specificity_Assessment"]
    assert mut["Delta_Cq_Bound"] == "none"
    assert math.isnan(mut["Delta_Cq"])
    assert mut["Delta_Cq_Reference"] == ""

    assert wt["Delta_Cq_Bound"] == "lower_bound"
    assert wt["Delta_Cq"] == pytest.approx(20.8)
    assert wt["Delta_Cq_Reference"] == "Mutant"
    assert "ΔCq ≥ 20.8 vs Mutant" in wt["Specificity_Assessment"]
    assert "Differential" in wt["Specificity_Assessment"]
    assert any("Partial replicate dropout (2/3 amplified)" in f["Flag"] for f in qc_flags)


def test_lower_bound_respects_differential_threshold():
    # Reference at 38.0 -> lower bound = 45.0 - 38.0 = 7.0 < 10.0 (not differential)
    rows = [
        {"Well": "A1", "Column": 1, "Template": "SampleA", "Cq": 38.0, "Amplified": True},
        {"Well": "A2", "Column": 2, "Template": "SampleB", "Cq": np.nan, "Amplified": False},
    ]
    summary, _ = build_summary_and_qc(make_wells_df(rows))
    b = summary[summary["Template"] == "SampleB"].iloc[0]
    assert b["Delta_Cq_Bound"] == "lower_bound"
    assert b["Delta_Cq"] == pytest.approx(7.0)
    assert "ΔCq ≥ 7.0 vs SampleA" in b["Specificity_Assessment"]
    assert "Differential" not in b["Specificity_Assessment"]


def test_two_amplifying_templates_exact_dcq():
    rows = [
        {"Well": "A1", "Column": 1, "Template": "Target", "Cq": 18.0, "Amplified": True},
        {"Well": "A2", "Column": 2, "Template": "Target", "Cq": 18.0, "Amplified": True},
        {"Well": "A3", "Column": 3, "Template": "OffTarget", "Cq": 30.5, "Amplified": True},
        {"Well": "A4", "Column": 4, "Template": "OffTarget", "Cq": 30.5, "Amplified": True},
    ]
    summary, _ = build_summary_and_qc(make_wells_df(rows))
    t_row = summary[summary["Template"] == "Target"].iloc[0]
    o_row = summary[summary["Template"] == "OffTarget"].iloc[0]

    assert t_row["Delta_Cq_Bound"] == "exact"
    assert t_row["Delta_Cq"] == pytest.approx(-12.5)
    assert t_row["Delta_Cq_Reference"] == "OffTarget"
    assert "Differential amplification (ΔCq=-12.50 vs OffTarget)" == t_row["Specificity_Assessment"]

    assert o_row["Delta_Cq_Bound"] == "exact"
    assert o_row["Delta_Cq"] == pytest.approx(12.5)
    assert o_row["Delta_Cq_Reference"] == "Target"
    assert "Differential amplification (ΔCq=+12.50 vs Target)" == o_row["Specificity_Assessment"]


def test_three_templates_lowest_mean_cq_is_reference():
    # Sample order: High (28), Low (16), Mid (21). Reference must be Low (16).
    rows = [
        {"Well": "A1", "Column": 1, "Template": "High", "Cq": 28.0, "Amplified": True},
        {"Well": "A2", "Column": 2, "Template": "Low", "Cq": 16.0, "Amplified": True},
        {"Well": "A3", "Column": 3, "Template": "Mid", "Cq": 21.0, "Amplified": True},
    ]
    summary, _ = build_summary_and_qc(make_wells_df(rows))
    by_tmpl = summary.set_index("Template")

    # Non-reference templates compare against Low
    assert by_tmpl.loc["High", "Delta_Cq_Reference"] == "Low"
    assert by_tmpl.loc["High", "Delta_Cq"] == pytest.approx(12.0)
    assert by_tmpl.loc["Mid", "Delta_Cq_Reference"] == "Low"
    assert by_tmpl.loc["Mid", "Delta_Cq"] == pytest.approx(5.0)
    # Reference template compares against lowest other amplified template (Mid = 21.0)
    assert by_tmpl.loc["Low", "Delta_Cq_Reference"] == "Mid"
    assert by_tmpl.loc["Low", "Delta_Cq"] == pytest.approx(-5.0)


def test_no_amplified_templates_gives_none_bound():
    rows = [
        {"Well": "A1", "Column": 1, "Template": "SampleA", "Cq": np.nan, "Amplified": False},
        {"Well": "A2", "Column": 2, "Template": "SampleB", "Cq": np.nan, "Amplified": False},
    ]
    summary, _ = build_summary_and_qc(make_wells_df(rows))
    for _, row in summary.iterrows():
        assert math.isnan(row["Delta_Cq"])
        assert row["Delta_Cq_Bound"] == "none"
        assert row["Delta_Cq_Reference"] == ""
        assert row["Specificity_Assessment"] == "No amplification (0/1)"


def test_markdown_keeps_six_default_columns(tmp_path):
    rows = [
        {"Well": "A1", "Column": 1, "Template": "SampleA", "Cq": 18.0, "Amplified": True},
        {"Well": "A2", "Column": 2, "Template": "SampleB", "Cq": 29.0, "Amplified": True},
    ]
    wells_df = make_wells_df(rows)
    summary_df, qc_flags = build_summary_and_qc(wells_df)
    assert {"Delta_Cq", "Delta_Cq_Bound", "Delta_Cq_Reference"}.issubset(summary_df.columns)

    md = build_markdown(
        "test", "15-01-2026", "Title", "Op", {}, {}, [], [], "",
        summary_df, wells_df, qc_flags, include_specificity=False, png_dir=tmp_path,
    )
    assert "| Oligo Combination | Annealing Temp (°C) | Template Type | Amp % | Cq Value (Mean ± SD) | Melt Curve Analysis |" in md
    assert "Delta_Cq" not in md


def test_markdown_uses_actual_replicate_count_for_undetermined(tmp_path):
    rows = [
        {"Well": "A1", "Column": 1, "Template": "SampleA", "Cq": np.nan, "Amplified": False},
        {"Well": "A2", "Column": 2, "Template": "SampleA", "Cq": np.nan, "Amplified": False},
    ]
    wells_df = make_wells_df(rows)
    summary_df, qc_flags = build_summary_and_qc(wells_df)
    md = build_markdown(
        "test", "15-01-2026", "Title", "Op", {}, {}, [], [], "",
        summary_df, wells_df, qc_flags, include_specificity=False, png_dir=tmp_path,
    )
    assert "Undetermined (0/2)" in md
    assert "Undetermined (0/3)" not in md


def test_delta_cq_lower_bound_uses_n_cycles(caplog):
    import logging
    from qpcr_pipeline.eds_parser import derive_eds_n_cycles

    rows = [
        {"Well": "A1", "Column": 1, "Template": "Match", "Cq": 32.0, "Amplified": True},
        {"Well": "A2", "Column": 2, "Template": "Mismatch", "Cq": np.nan, "Amplified": False},
    ]
    df = make_wells_df(rows)

    # (a) 40-cycle run -> lower bound = 40 - 32 = 8.0 (< 10.0, not Differential)
    s40, _ = build_summary_and_qc(df, n_cycles=40)
    m40 = s40[s40["Template"] == "Mismatch"].iloc[0]
    assert m40["Delta_Cq"] == pytest.approx(8.0)
    assert m40["Delta_Cq_Bound"] == "lower_bound"
    assert "Differential" not in m40["Specificity_Assessment"]

    # (b) 45-cycle run -> lower bound = 45 - 32 = 13.0 (>= 10.0, Differential)
    s45, _ = build_summary_and_qc(df, n_cycles=45)
    m45 = s45[s45["Template"] == "Mismatch"].iloc[0]
    assert m45["Delta_Cq"] == pytest.approx(13.0)
    assert "Differential" in m45["Specificity_Assessment"]

    # (c) n_cycles=None falls back to thresholds.undetermined_cq (45.0) and logs a WARNING
    with caplog.at_level(logging.WARNING, logger="qpcr_pipeline"):
        s_none, _ = build_summary_and_qc(df, n_cycles=None)
    m_none = s_none[s_none["Template"] == "Mismatch"].iloc[0]
    assert m_none["Delta_Cq"] == pytest.approx(13.0)
    assert any("undetermined_cq" in r.message for r in caplog.records)

    # (e) EDS cycle-count helper on synthetic in-memory analysis structures
    assert derive_eds_n_cycles({"wellResults": [{"reactionResults": [{"amplificationResult": {"deltaRn": [0.1] * 40}}]}]}) == 40
    assert derive_eds_n_cycles({"wellResults": [{"reactionResults": [{"amplificationResult": {"rn": [0.2] * 35}}]}]}) == 35
    assert derive_eds_n_cycles({"wellResults": []}) is None


def test_rdml_derives_n_cycles_from_fixture(tmp_path):
    from qpcr_pipeline.rdml_parser import parse_rdml
    from tests.conftest import write_minimal_rdml

    rdml = write_minimal_rdml(tmp_path / "15-01-2026 - Cycles.rdml")
    meta, _ = parse_rdml(rdml)
    assert meta["n_cycles"] == 5


def test_v2_vendor_qc_flags_and_omitted_exclusion(tmp_path, monkeypatch):
    import json
    import zipfile
    import pandas as pd
    from qpcr_pipeline import cli
    from qpcr_pipeline.eds_parser import parse_eds

    eds = tmp_path / "10-01-2026 - VendorQC.eds"
    with zipfile.ZipFile(eds, "w") as zf:
        zf.writestr("summary.json", json.dumps({"name": "VQC", "blockType": "BLOCK_96W"}))
        zf.writestr("setup/plate_setup.json", json.dumps({
            "blockType": "BLOCK_96W",
            "wells": [
                {"index": 0, "sampleName": "SampleA"},
                {"index": 1, "sampleName": "SampleA"},
                {"index": 2, "sampleName": "SampleB"},
                {"index": 3, "sampleName": "SampleC"},
                {"index": 4, "sampleName": "NTC_Sample"},
            ],
        }))
        zf.writestr("primary/multicomponent_data.json", json.dumps({
            "wellData": [
                {"wellIndex": 0, "bubbleFound": False},
                {"wellIndex": 1, "bubbleFound": True},
            ]
        }))
        zf.writestr("primary/analysis_result.json", json.dumps({
            "wellResults": [
                # Well 0 (A1): normal amplified SampleA, Cq=20.0
                {"wellIndex": 0, "reactionResults": [{
                    "targetName": "T1", "task": "UNKNOWN", "omitted": False,
                    "amplificationResult": {"cq": 20.0, "ampStatus": "AMP", "flags": [], "deltaRn": [0.1] * 40},
                    "meltResult": {"derivativeRnTemperatures": [80.0], "derivativeRn": [10.0], "peaks": [{"temperature": 80.0, "percentage": 100.0}]},
                }]},
                # Well 1 (A2): omitted=true SampleA, Cq=30.0 (must stay in CSV, excluded from summary stats) + bubbleFound=true
                {"wellIndex": 1, "reactionResults": [{
                    "targetName": "T1", "task": "UNKNOWN", "omitted": True,
                    "amplificationResult": {"cq": 30.0, "ampStatus": "AMP", "flags": ["EXP_FLAG"], "deltaRn": [0.1] * 40},
                    "meltResult": {"derivativeRnTemperatures": [85.0], "derivativeRn": [10.0], "peaks": [{"temperature": 85.0, "percentage": 100.0}]},
                }]},
                # Well 2 (A3): AMP with no Cq (cq=-1.0)
                {"wellIndex": 2, "reactionResults": [{
                    "targetName": "T1", "task": "UNKNOWN", "omitted": False,
                    "amplificationResult": {"cq": -1.0, "ampStatus": "AMP", "flags": [], "deltaRn": [0.01] * 40},
                    "meltResult": {},
                }]},
                # Well 3 (A4): INCONCLUSIVE with Cq (cq=33.0)
                {"wellIndex": 3, "reactionResults": [{
                    "targetName": "T1", "task": "UNKNOWN", "omitted": False,
                    "amplificationResult": {"cq": 33.0, "ampStatus": "INCONCLUSIVE", "flags": [], "deltaRn": [0.1] * 40},
                    "meltResult": {"derivativeRnTemperatures": [81.0], "derivativeRn": [10.0], "peaks": [{"temperature": 81.0, "percentage": 100.0}]},
                }]},
                # Well 4 (A5): NTC with Cq (cq=34.0)
                {"wellIndex": 4, "reactionResults": [{
                    "targetName": "T1", "task": "NTC", "omitted": False,
                    "amplificationResult": {"cq": 34.0, "ampStatus": "AMP", "flags": [], "deltaRn": [0.1] * 40},
                    "meltResult": {"derivativeRnTemperatures": [81.0], "derivativeRn": [10.0], "peaks": [{"temperature": 81.0, "percentage": 100.0}]},
                }]},
            ]
        }))

    _, wells = parse_eds(eds)
    # Amplified values are unchanged by vendor QC flags
    assert [w["Amplified"] for w in wells] == [True, True, False, True, True]
    assert wells[1]["Vendor_Omitted"] is True
    assert wells[1]["Vendor_Flags"] == "EXP_FLAG"

    monkeypatch.setattr("sys.argv", ["qpcr-analyze", str(eds), "--stage", "reports"])
    cli.main()
    out_dir = tmp_path / "10-01-2026 - VendorQC_eds"
    wells_csv = pd.read_csv(out_dir / "csv" / "10-01-2026 - VendorQC.csv")
    assert {"Vendor_Amp_Status", "Vendor_Omitted", "Vendor_Flags", "Vendor_Task"}.issubset(wells_csv.columns)
    assert len(wells_csv) == 5  # omitted well A2 remains in CSV

    summary_csv = pd.read_csv(out_dir / "csv" / "10-01-2026 - VendorQC_summary.csv")
    row_a = summary_csv[summary_csv["Template"] == "SampleA"].iloc[0]
    assert row_a["Replicates_Amplified"] == "1/1"  # A2 omitted -> only A1 counted
    assert row_a["Mean_Cq"] == pytest.approx(20.0)
    assert row_a["Mean_Tm_C"] == pytest.approx(80.0)

    flags_json = json.loads((out_dir / "csv" / "10-01-2026 - VendorQC_qc_flags.json").read_text(encoding="utf-8"))
    flag_texts = "\n".join(f["Flag"] for f in flags_json)
    assert "Omitted in instrument software" in flag_texts and "A2" in flag_texts
    assert "ampStatus=AMP with no Cq" in flag_texts and "A3" in flag_texts
    assert "ampStatus=INCONCLUSIVE with Cq" in flag_texts and "A4" in flag_texts
    assert "bubbleFound=true" in flag_texts and "A2" in flag_texts
    assert "NTC well with Cq" in flag_texts and "A5" in flag_texts

    prov = json.loads((out_dir / "provenance.json").read_text(encoding="utf-8"))
    assert prov["derived"]["omitted_wells_excluded"] == 1
