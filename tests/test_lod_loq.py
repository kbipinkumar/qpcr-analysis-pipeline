"""Unit tests for CLSI EP17-A2 LoB/LoD/LoQ and Probit LoD calculations."""

import builtins
import sys
import types

import numpy as np
import pandas as pd
import pytest

from qpcr_pipeline.control_roles import ROLE_NTC, ROLE_STANDARD
from qpcr_pipeline.errors import InputError
from qpcr_pipeline.lod_loq import compute_lob_lod_loq
from qpcr_pipeline.standard_curve import fit_standard_curves


def _make_plate_df(blank_concs, std_levels):
    slope = -3.321928094887362
    intercept = 40.0
    rows = []
    idx = 0
    for b_val in blank_concs:
        idx += 1
        amp = b_val is not None
        cq = (intercept + slope * np.log10(b_val)) if amp else np.nan
        rows.append({
            "Well": f"B{idx}", "Oligo_Combination": "T1", "Annealing_Temp_C": 60.0,
            "Template": f"NTC_{idx}", "Control_Role": ROLE_NTC, "Concentration": np.nan,
            "Conc_Unit": "copies/uL", "Curve_ID": "default",
            "Cq": cq, "Amplified": amp, "Vendor_Omitted": False,
        })
    for conc, det_list in std_levels:
        for j, amp in enumerate(det_list):
            idx += 1
            cq = (intercept + slope * np.log10(conc)) if amp else np.nan
            rows.append({
                "Well": f"S{idx}", "Oligo_Combination": "T1", "Annealing_Temp_C": 60.0,
                "Template": f"STD_{conc}", "Control_Role": ROLE_STANDARD, "Concentration": conc,
                "Conc_Unit": "copies/uL", "Curve_ID": "default",
                "Cq": cq, "Amplified": amp, "Vendor_Omitted": False,
            })
    return pd.DataFrame(rows)


def test_ep17_clean_blanks_small_nb_guard_and_loq_partial_rejection():
    # N_B = 2 amplified blanks must NOT crash shapiro; LoB computed cleanly
    df_nb2 = _make_plate_df(
        blank_concs=[1.0, 2.0],
        std_levels=[(1e4, [True, True, True]), (1e3, [True, True, True]), (1e2, [True, True, True]), (10.0, [True, False, False])],
    )
    curve_df, ann_df = fit_standard_curves(df_nb2)
    warnings = []
    res = compute_lob_lod_loq(ann_df, curve_df, lod_method="ep17", warnings_out=warnings)
    assert len(res) == 1
    row = res.iloc[0]
    assert row["Blank_Amp_Count"] == 2
    assert row["LoB"] > 0
    assert row["LoD_EP17"] == pytest.approx(100.0)
    # 10.0 has 1/3 detection -> MUST NOT pass LoQ even though SD of 1 replicate would be 0
    assert row["LoQ"] == pytest.approx(100.0)
    assert row["EP17_Sample_Size_Flag"] == "EXPLORATORY_SMALL_N"

    # All-NaN blanks -> LoB = 0.0
    df_zero = _make_plate_df(
        blank_concs=[None, None, None, None],
        std_levels=[(1e4, [True, True, True]), (1e3, [True, True, True]), (1e2, [True, True, True])],
    )
    c2, a2 = fit_standard_curves(df_zero)
    r2 = compute_lob_lod_loq(a2, c2, lod_method="ep17").iloc[0]
    assert r2["LoB"] == 0.0
    assert r2["Blank_Amp_Count"] == 0


def test_probit_missing_statsmodels_raises_input_error(monkeypatch):
    df = _make_plate_df(
        blank_concs=[None, None],
        std_levels=[(1e4, [True, True, True]), (1e3, [True, True, True]), (1e2, [True, True, True])],
    )
    c_df, a_df = fit_standard_curves(df)
    orig_import = builtins.__import__

    def fake_import(name, *args, **kwargs):
        if name.startswith("statsmodels"):
            raise ImportError("No module named 'statsmodels'")
        return orig_import(name, *args, **kwargs)

    monkeypatch.setattr(builtins, "__import__", fake_import)
    with pytest.raises(InputError, match="\\[probit\\]"):
        compute_lob_lod_loq(a_df, c_df, lod_method="probit")


def test_probit_separation_and_non_positive_slope_guards(monkeypatch):
    class FakeSepErr(Exception):
        pass

    class FakeResult:
        def __init__(self, params, converged=True):
            self.params = params
            self.mle_retvals = {"converged": converged}

    def _install_fake_sm(fit_fn):
        sm_mod = types.ModuleType("statsmodels")
        api_mod = types.ModuleType("statsmodels.api")
        tools_mod = types.ModuleType("statsmodels.tools")
        exc_mod = types.ModuleType("statsmodels.tools.sm_exceptions")
        exc_mod.PerfectSeparationError = FakeSepErr
        api_mod.add_constant = lambda x, has_constant="add": np.column_stack([np.ones(len(x)), x])

        class FakeProbit:
            def __init__(self, y, exog):
                pass
            def fit(self, disp=False, maxiter=200):
                return fit_fn()

        api_mod.Probit = FakeProbit
        sm_mod.api = api_mod
        monkeypatch.setitem(sys.modules, "statsmodels", sm_mod)
        monkeypatch.setitem(sys.modules, "statsmodels.api", api_mod)
        monkeypatch.setitem(sys.modules, "statsmodels.tools", tools_mod)
        monkeypatch.setitem(sys.modules, "statsmodels.tools.sm_exceptions", exc_mod)

    df = _make_plate_df(
        blank_concs=[None, None],
        std_levels=[(1e4, [True, True, True]), (1e3, [True, True, True]), (1e2, [True, True, True]), (10.0, [True, False, False])],
    )
    c_df, a_df = fit_standard_curves(df)

    # Normal probit fit
    _install_fake_sm(lambda: FakeResult([-2.0, 2.0], converged=True))
    res_ok = compute_lob_lod_loq(a_df, c_df, lod_method="probit").iloc[0]
    assert res_ok["Probit_Status"] == "OK"
    assert res_ok["LoD_Probit"] > 0

    # Non-positive slope -> NOT_CONVERGED + NaN
    _install_fake_sm(lambda: FakeResult([1.0, -0.5], converged=True))
    res_neg = compute_lob_lod_loq(a_df, c_df, lod_method="probit").iloc[0]
    assert res_neg["Probit_Status"] == "NOT_CONVERGED"
    assert np.isnan(res_neg["LoD_Probit"])

    # Separation error -> SEPARATION_DETECTED + NaN
    def _raise_sep():
        raise FakeSepErr("separated")
    _install_fake_sm(_raise_sep)
    res_sep = compute_lob_lod_loq(a_df, c_df, lod_method="probit").iloc[0]
    assert res_sep["Probit_Status"] == "SEPARATION_DETECTED"
    assert np.isnan(res_sep["LoD_Probit"])


def test_probit_returns_separation_detected_for_empty_class_and_complete_sep(monkeypatch):
    import sys
    import types

    def _fail_if_called(*_a, **_kw):
        raise AssertionError("sm.Probit should not be called on separated/single-class inputs")

    root_mod = types.ModuleType("statsmodels")
    sm_mod = types.ModuleType("statsmodels.api")
    tools_mod = types.ModuleType("statsmodels.tools")
    sm_mod.add_constant = lambda x, has_constant="add": x
    sm_mod.Probit = _fail_if_called
    root_mod.api = sm_mod
    exc_mod = types.ModuleType("statsmodels.tools.sm_exceptions")
    exc_mod.PerfectSeparationError = type("PerfectSeparationError", (Exception,), {})
    monkeypatch.setitem(sys.modules, "statsmodels", root_mod)
    monkeypatch.setitem(sys.modules, "statsmodels.api", sm_mod)
    monkeypatch.setitem(sys.modules, "statsmodels.tools", tools_mod)
    monkeypatch.setitem(sys.modules, "statsmodels.tools.sm_exceptions", exc_mod)

    from qpcr_pipeline.lod_loq import _compute_probit_lod
    from qpcr_pipeline.thresholds import DEFAULT_THRESHOLDS

    for levels in (
        [(1e4, [True, True]), (1e3, [True, True]), (1e2, [True, True])],  # all detected
        [(1e4, [False, False]), (1e3, [False, False]), (1e2, [False, False])],  # all non-detected
        [(1e4, [True, True]), (1e3, [True, True]), (1e2, [False, False])],  # complete sep: max(nondet) < min(det)
    ):
        df = _make_plate_df(blank_concs=[None, None], std_levels=levels)
        warns = []
        val, status = _compute_probit_lod(df[df["Control_Role"] == "standard"], DEFAULT_THRESHOLDS, "g", warns)
        assert status == "SEPARATION_DETECTED"
        assert np.isnan(val)
        assert any("separation" in w.lower() for w in warns)


def test_lob_warns_whenever_amplified_blanks_replaced_with_zero():
    from qpcr_pipeline.lod_loq import _compute_lob
    from qpcr_pipeline.thresholds import DEFAULT_THRESHOLDS

    vals = np.array([1.0, 2.0] + [0.0] * 58, dtype=float)  # n_b=60, k_amp=2 < 5% (3)
    warns = []
    lob = _compute_lob(vals, 2, DEFAULT_THRESHOLDS, "(T1, 60.0, default)", warns)
    assert lob == 0.0
    assert any("LoB=0.0" in w for w in warns)
    assert not any("Small blank sample size" in w for w in warns)


def test_shared_amplified_ntc_back_calculated_per_curve():
    slope = -1.0 / np.log10(2.0)
    intercept = 40.0
    df = _make_plate_df(
        blank_concs=[None, None],
        std_levels=[(1e4, [True, True]), (1e3, [True, True]), (1e2, [True, True])],
    )
    df["Curve_ID"] = "Water"
    df.loc[df["Control_Role"] == "ntc", "Curve_ID"] = "default"
    df.loc[df["Control_Role"] == "ntc", "Amplified"] = True
    df.loc[df["Control_Role"] == "ntc", "Cq"] = [intercept + slope * np.log10(5.0), intercept + slope * np.log10(8.0)]
    c_df, a_df = fit_standard_curves(df)
    # Confirm shared NTC wells have NaN Back_Calc_Conc after fit_standard_curves
    assert a_df.loc[a_df["Control_Role"] == "ntc", "Back_Calc_Conc"].isna().all()
    res = compute_lob_lod_loq(a_df, c_df, lod_method="ep17").iloc[0]
    assert res["Blank_Amp_Count"] == 2
    assert res["LoB"] > 0.0


def test_failed_blank_conversion_reports_nan_lob_and_keeps_amp_count():
    df = _make_plate_df(
        blank_concs=[None, None],
        std_levels=[(1e4, [True, True]), (1e3, [True, True]), (1e2, [True, True])],
    )
    c_df, a_df = fit_standard_curves(df)
    a_df.loc[a_df["Control_Role"] == "ntc", "Amplified"] = True
    a_df.loc[a_df["Control_Role"] == "ntc", "Cq"] = [30.0, np.nan]  # one convertible, one missing Cq
    a_df.loc[a_df["Control_Role"] == "ntc", "Back_Calc_Conc"] = np.nan
    warns = []
    res = compute_lob_lod_loq(a_df, c_df, lod_method="ep17", warnings_out=warns).iloc[0]
    assert res["Blank_Amp_Count"] == 2
    assert np.isnan(res["LoB"])
    assert any("LoB unavailable" in w for w in warns)


def test_shared_blank_does_not_reuse_other_curve_back_calc_conc():
    slope = -1.0 / np.log10(2.0)
    # Two curves: 'default' (intercept 40) and 'Water' (intercept 43.3219 -> 10x higher conc at same Cq)
    df_def = _make_plate_df(
        blank_concs=[None, None],
        std_levels=[(1e4, [True, True]), (1e3, [True, True]), (1e2, [True, True])],
    )
    df_def["Curve_ID"] = "default"
    df_def.loc[df_def["Control_Role"] == "ntc", "Amplified"] = True
    df_def.loc[df_def["Control_Role"] == "ntc", "Cq"] = [40.0 + slope * np.log10(5.0), 40.0 + slope * np.log10(8.0)]

    df_wat = _make_plate_df(
        blank_concs=[],
        std_levels=[(1e4, [True, True]), (1e3, [True, True]), (1e2, [True, True])],
    )
    df_wat["Curve_ID"] = "Water"
    df_wat["Cq"] = df_wat["Cq"] + (1.0 / np.log10(2.0))  # shifted +1 log10 decade -> 10x conc at same Cq
    df_wat["Well"] = ["W" + w for w in df_wat["Well"]]

    df = pd.concat([df_def, df_wat], ignore_index=True)
    c_df, a_df = fit_standard_curves(df)
    assert (a_df.loc[a_df["Control_Role"] == "ntc", "Back_Calc_Curve_ID"] == "default").all()

    res = compute_lob_lod_loq(a_df, c_df, lod_method="ep17")
    lob_def = float(res.loc[res["Curve_ID"] == "default", "LoB"].iloc[0])
    lob_wat = float(res.loc[res["Curve_ID"] == "Water", "LoB"].iloc[0])
    # Water curve must recalculate shared NTCs rather than reusing 'default' Back_Calc_Conc
    assert lob_wat == pytest.approx(lob_def * 10.0, rel=1e-2)
