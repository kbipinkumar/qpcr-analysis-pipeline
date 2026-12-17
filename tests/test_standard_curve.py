"""Unit tests for standard-curve concentration merging, Curve_ID resolution, and OLS fitting."""

import numpy as np
import pandas as pd
import pytest

from qpcr_pipeline.control_roles import ROLE_NTC, ROLE_STANDARD
from qpcr_pipeline.errors import InputError
from qpcr_pipeline.standard_curve import fit_standard_curves, has_standard_curve_groups, merge_concentrations


def _std_well(well, sample, conc=np.nan, unit=None, cq=20.0, amp=True, role=ROLE_STANDARD, omitted=False, oligo="T1"):
    return {
        "Well": well,
        "Oligo_Combination": oligo,
        "Annealing_Temp_C": 60.0,
        "Template": sample,
        "Control_Role": role,
        "Concentration": conc,
        "Conc_Unit": unit,
        "Conc_Source": "file:test" if not np.isnan(conc) else "not_recorded",
        "Curve_ID": None,
        "Cq": cq,
        "Cq_Adj": 45.0 if np.isnan(cq) else cq,
        "Amplified": amp,
        "Vendor_Omitted": omitted,
    }


def test_merge_concentrations_precedence_conflicts_and_curve_id():
    warnings = []
    wells = [
        _std_well("A1", "STD-W-1", conc=1e5, unit="copies/µL"),
        _std_well("A2", "STD-W-2", conc=np.nan),
        _std_well("B1", "STD-B-1", conc=np.nan),
        _std_well("C1", "UNK-1", conc=np.nan, role="sample"),
    ]
    design = {
        "sample_concentrations": [
            {"sample": "STD-W-1", "target": None, "concentration": 1e5, "unit": "copies/uL", "curve_id": "Water"},
            {"sample": "STD-W-2", "target": None, "concentration": 1e4, "unit": "copies/uL", "curve_id": "Water"},
            {"sample": "STD-B-1", "target": None, "concentration": 1e5, "unit": "copies/uL", "curve_id": "Buffer_X"},
            {"sample": "UNK-1", "target": None, "concentration": None, "unit": None, "curve_id": "Buffer_X"},
        ]
    }
    merged = merge_concentrations(wells, design, warnings)
    assert merged[0]["Conc_Source"] == "file:test"  # run file authoritative on match
    assert merged[1]["Conc_Source"] == "md_table"
    assert merged[1]["Control_Role"] == ROLE_STANDARD
    assert [w["Curve_ID"] for w in merged] == ["Water", "Water", "Buffer_X", "Buffer_X"]

    # Conflict raises InputError with context
    bad_wells = [_std_well("A1", "STD-W-1", conc=1e5, unit="copies/uL")]
    bad_design = {"sample_concentrations": [{"sample": "STD-W-1", "target": None, "concentration": 2e5, "unit": "copies/uL", "curve_id": "Water"}]}
    with pytest.raises(InputError, match="Concentration conflict"):
        merge_concentrations(bad_wells, bad_design, [])

    # Unknown sample missing Curve_ID when multiple curves exist raises InputError
    missing_unk = [
        _std_well("A1", "STD-W-1", conc=1e5, unit="copies/uL"),
        _std_well("B1", "STD-B-1", conc=1e5, unit="copies/uL"),
        _std_well("C1", "UNK-1", conc=np.nan, role="sample"),
    ]
    d2 = {"sample_concentrations": [
        {"sample": "STD-W-1", "target": None, "concentration": None, "unit": None, "curve_id": "Water"},
        {"sample": "STD-B-1", "target": None, "concentration": None, "unit": None, "curve_id": "Buffer_X"},
    ]}
    with pytest.raises(InputError, match="Missing Curve_ID"):
        merge_concentrations(missing_unk, d2, [])


def test_fit_standard_curves_excludes_omitted_and_partial_detection_levels():
    # Perfect slope = -3.321928 (100% eff), intercept = 36.60964 for 10^4, 10^3, 10^2
    # Plus omitted outlier at 10^4, plus 1/2 partial-detection level at 10^1, plus unknown
    slope_true = -1.0 / np.log10(2.0)
    intercept_true = 40.0
    rows = []
    for i, conc in enumerate([1e4, 1e3, 1e2]):
        cq = intercept_true + slope_true * np.log10(conc)
        rows.append(_std_well(f"A{i+1}", f"S{i}", conc=conc, unit="copies/uL", cq=cq))
    rows.append(_std_well("A4", "S0_omit", conc=1e4, unit="copies/uL", cq=5.0, omitted=True))
    rows.append(_std_well("A5", "S_part", conc=1e1, unit="copies/uL", cq=37.0, amp=True))
    rows.append(_std_well("A6", "S_part", conc=1e1, unit="copies/uL", cq=np.nan, amp=False))
    cq_unk = intercept_true + slope_true * np.log10(500.0)
    rows.append(_std_well("B1", "UNK1", conc=np.nan, unit=None, cq=cq_unk, role="sample"))

    df = pd.DataFrame(merge_concentrations(rows, None, []))
    assert has_standard_curve_groups(df) is True
    curve_df, ann_df = fit_standard_curves(df)
    assert len(curve_df) == 1
    r = curve_df.iloc[0]
    assert r["Status"] == "OK"
    assert r["Slope"] == pytest.approx(slope_true, rel=1e-5)
    assert r["Efficiency_Pct"] == pytest.approx(100.0, rel=1e-3)
    assert r["Partial_Detection_Levels"] == 1
    assert r["N_Wells_Fit"] == 3
    unk_row = ann_df[ann_df["Template"] == "UNK1"].iloc[0]
    assert unk_row["Back_Calc_Conc"] == pytest.approx(500.0, rel=1e-4)
    assert unk_row["Back_Calc_Unit"] == "copies/uL"
