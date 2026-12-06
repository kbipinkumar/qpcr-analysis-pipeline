"""Tests for operational target classification (--classify, --low-rox-fraction)."""

import json
import logging
import zipfile

import numpy as np
import pandas as pd
import pytest

from qpcr_pipeline import cli
from qpcr_pipeline.classification import ClassificationParams, classify_summary
from qpcr_pipeline.qc_metrics import build_summary_and_qc
from tests.conftest import make_wells_df, write_minimal_rdml


def _make_classified(wells_list, *, low_rox_fraction=None):
    df = make_wells_df(wells_list)
    for col in ("Control_Role", "ROX_Median", "Vendor_Amp_Status", "Vendor_Omitted"):
        if any(col in w for w in wells_list):
            df[col] = [w.get(col) for w in wells_list]
    summary, _ = build_summary_and_qc(df, n_cycles=40)
    return classify_summary(summary, df, params=ClassificationParams(low_rox_fraction=low_rox_fraction))


def test_classification_truth_table_and_precedence():
    wells = [
        # Oligo1 @ 60 C: NTC clean, Pass with clean NTC -> Specific pass, Weak (partial), Failed PC, Low ROX
        {"Well": "A1", "Column": 1, "Oligo_Combination": "O1", "Annealing_Temp_C": 60.0, "Template": "NTC_Clean", "Control_Role": "ntc", "Cq": np.nan, "Amplified": False, "ROX_Median": 1000.0},
        {"Well": "A2", "Column": 2, "Oligo_Combination": "O1", "Annealing_Temp_C": 60.0, "Template": "S_Pass", "Control_Role": "sample", "Cq": 20.0, "Amplified": True, "Tm_C": 82.0, "ROX_Median": 1000.0},
        {"Well": "A3", "Column": 3, "Oligo_Combination": "O1", "Annealing_Temp_C": 60.0, "Template": "S_Pass", "Control_Role": "sample", "Cq": 20.2, "Amplified": True, "Tm_C": 82.1, "ROX_Median": 1000.0},
        {"Well": "A4", "Column": 4, "Oligo_Combination": "O1", "Annealing_Temp_C": 60.0, "Template": "S_WeakDrop", "Control_Role": "sample", "Cq": 25.0, "Amplified": True, "Tm_C": 82.0, "ROX_Median": 1000.0},
        {"Well": "A5", "Column": 5, "Oligo_Combination": "O1", "Annealing_Temp_C": 60.0, "Template": "S_WeakDrop", "Control_Role": "sample", "Cq": np.nan, "Amplified": False, "ROX_Median": 1000.0},
        {"Well": "A6", "Column": 6, "Oligo_Combination": "O1", "Annealing_Temp_C": 60.0, "Template": "PC_Fail", "Control_Role": "positive", "Cq": np.nan, "Amplified": False, "ROX_Median": 1000.0},
        {"Well": "A7", "Column": 7, "Oligo_Combination": "O1", "Annealing_Temp_C": 60.0, "Template": "S_LowRox", "Control_Role": "sample", "Cq": np.nan, "Amplified": False, "ROX_Median": 100.0},

        # Oligo2 @ 60 C: NTC amplified (Cq=35), S_BgPass (Cq=20 -> Delta_Cq_vs_NTC = 15.0), S_WeakInconc (INCONCLUSIVE)
        {"Well": "B1", "Column": 1, "Oligo_Combination": "O2", "Annealing_Temp_C": 60.0, "Template": "NTC_Dirty", "Control_Role": "ntc", "Cq": 35.0, "Amplified": True, "Tm_C": 80.0, "ROX_Median": 1000.0},
        {"Well": "B2", "Column": 2, "Oligo_Combination": "O2", "Annealing_Temp_C": 60.0, "Template": "S_BgPass", "Control_Role": "sample", "Cq": 20.0, "Amplified": True, "Tm_C": 82.0, "ROX_Median": 1000.0},
        {"Well": "B3", "Column": 3, "Oligo_Combination": "O2", "Annealing_Temp_C": 60.0, "Template": "S_WeakInc", "Control_Role": "sample", "Cq": 22.0, "Amplified": True, "Tm_C": 82.0, "Vendor_Amp_Status": "INCONCLUSIVE", "ROX_Median": 1000.0},
    ]
    res, counts = _make_classified(wells, low_rox_fraction=0.5)
    by_tmpl = {r["Template"]: r for _, r in res.iterrows()}

    assert by_tmpl["NTC_Clean"]["Target_Classification"] == "NTC clean"
    assert by_tmpl["S_Pass"]["Target_Classification"] == "Specific pass"
    assert by_tmpl["S_Pass"]["NTC_Wells_Amplified"] == "0/1"
    assert by_tmpl["S_WeakDrop"]["Target_Classification"] == "Weak / inconclusive"
    assert by_tmpl["PC_Fail"]["Target_Classification"] == "Failed"
    assert "positive control" in by_tmpl["PC_Fail"]["Classification_Reasons"]
    # Low ROX beats Failed in precedence
    assert by_tmpl["S_LowRox"]["Target_Classification"] == "Low ROX"

    assert by_tmpl["NTC_Dirty"]["Target_Classification"] == "NTC amplified"
    assert by_tmpl["S_BgPass"]["Target_Classification"] == "Pass with NTC background"
    assert by_tmpl["S_BgPass"]["NTC_Wells_Amplified"] == "1/1"
    assert by_tmpl["S_BgPass"]["Delta_Cq_vs_NTC"] == pytest.approx(15.0)
    # Weak / inconclusive beats Pass with NTC background
    assert by_tmpl["S_WeakInc"]["Target_Classification"] == "Weak / inconclusive"
    assert counts["Weak / inconclusive"] == 2


def test_classification_nan_temp_absent_roles_low_rox_disabled_and_omitted(caplog):
    wells = [
        {"Well": "A1", "Column": 1, "Oligo_Combination": "O1", "Annealing_Temp_C": np.nan, "Template": "S1", "Control_Role": "unknown", "Cq": 20.0, "Amplified": True, "ROX_Median": 10.0, "Vendor_Omitted": False},
        {"Well": "A2", "Column": 2, "Oligo_Combination": "O1", "Annealing_Temp_C": np.nan, "Template": "S1", "Control_Role": "unknown", "Cq": np.nan, "Amplified": False, "ROX_Median": 10.0, "Vendor_Omitted": True},
    ]
    with caplog.at_level(logging.INFO, logger="qpcr_pipeline"):
        res, _ = _make_classified(wells, low_rox_fraction=None)

    assert any("Low ROX check disabled" in m for m in caplog.messages)
    # Omitted well A2 excluded -> A1 is 1/1 amplified, no NTC -> Pass (NTC not assessed)
    assert res.iloc[0]["Target_Classification"] == "Pass (NTC not assessed)"
    assert res.iloc[0]["NTC_Wells_Amplified"] == ""


def test_cli_classify_opt_in_and_default_unchanged(tmp_path, monkeypatch):
    rdml = write_minimal_rdml(tmp_path / "15-01-2026 - Cls.rdml")

    monkeypatch.setattr("sys.argv", ["qpcr-analyze", str(rdml), "--stage", "reports", "--classify"])
    cli.main()
    out_dir = cli.output_dir_for(rdml)
    sum_csv = pd.read_csv(out_dir / "csv" / "15-01-2026 - Cls_summary.csv", keep_default_na=False)
    assert {"Target_Classification", "Classification_Reasons", "NTC_Wells_Amplified", "Delta_Cq_vs_NTC"}.issubset(sum_csv.columns)
    md_text = (out_dir / "markdown" / "15-01-2026 - Cls.md").read_text(encoding="utf-8")
    assert "| Classification |" in md_text
    assert "Target Classification Counts" in md_text
    prov = json.loads((out_dir / "provenance.json").read_text(encoding="utf-8"))
    assert prov["classification_params"] == {"low_rox_fraction": None}
    assert prov["run"]["args"]["classify"] is True
