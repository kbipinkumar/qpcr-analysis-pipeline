"""Tests for EDS-vs-RDML cross-validation (--crossvalidate, --crossval-tol)."""

import json
import zipfile

import numpy as np
import pandas as pd
import pytest

from qpcr_pipeline import cli
from qpcr_pipeline.crossvalidation import crossvalidate_eds_with_rdml
from qpcr_pipeline.eds_parser import parse_eds
from tests.conftest import write_minimal_rdml, write_synthetic_eds_v2


def _make_matching_v2_and_rdml(tmp_path, *, rdml_wells=None):
    eds = write_synthetic_eds_v2(tmp_path / "10-01-2026 - Pair.eds")
    if rdml_wells is None:
        rdml_wells = [
            (1, "Sample0", "TargetA", 22.0),
            (2, "Sample1", "TargetA", None),
        ]
    rdml = write_minimal_rdml(tmp_path / "10-01-2026 - Pair.rdml", wells=rdml_wells, n_rows=8, n_cols=12)
    return eds, rdml


def test_crossvalidate_identical_changed_cq_extra_mismatch_discordant(tmp_path):
    # 1) Identical pair: 0 diff, PASS with tol, report only without tol
    eds, rdml_ok = _make_matching_v2_and_rdml(tmp_path)
    meta, wells = parse_eds(eds)

    _, s_rep = crossvalidate_eds_with_rdml(meta, wells, rdml_ok, tol=None)
    assert s_rep["verdict"] == "report only"
    assert s_rep["max_abs_dcq"] == pytest.approx(0.0)
    assert s_rep["eds_only_wells"] == [] and s_rep["rdml_only_wells"] == []
    assert s_rep["label_mismatch_wells"] == [] and s_rep["discordant_wells"] == []

    _, s_pass = crossvalidate_eds_with_rdml(meta, wells, rdml_ok, tol=0.01)
    assert s_pass["verdict"] == "PASS"
    _, s_exact = crossvalidate_eds_with_rdml(meta, wells, rdml_ok, tol=0.0)
    assert s_exact["verdict"] == "PASS"

    # 2) Changed Cq by 0.05 -> PASS at tol=0.1, FAIL at tol=0.01
    rdml_dcq = write_minimal_rdml(
        tmp_path / "dcq.rdml",
        wells=[(1, "Sample0", "TargetA", 22.05), (2, "Sample1", "TargetA", None)],
        n_rows=8, n_cols=12,
    )
    _, s_dcq_ok = crossvalidate_eds_with_rdml(meta, wells, rdml_dcq, tol=0.1)
    assert s_dcq_ok["verdict"] == "PASS"
    assert s_dcq_ok["max_abs_dcq"] == pytest.approx(0.05)
    _, s_dcq_fail = crossvalidate_eds_with_rdml(meta, wells, rdml_dcq, tol=0.01)
    assert s_dcq_fail["verdict"] == "FAIL"

    # 3) Extra well in RDML -> FAIL
    rdml_extra = write_minimal_rdml(
        tmp_path / "extra.rdml",
        wells=[(1, "Sample0", "TargetA", 22.0), (2, "Sample1", "TargetA", None), (3, "Sample2", "TargetA", 25.0)],
        n_rows=8, n_cols=12,
    )
    _, s_extra = crossvalidate_eds_with_rdml(meta, wells, rdml_extra, tol=1.0)
    assert s_extra["verdict"] == "FAIL"
    assert s_extra["rdml_only_wells"] == ["A3"]

    # 4) Label mismatch -> FAIL
    rdml_lbl = write_minimal_rdml(
        tmp_path / "lbl.rdml",
        wells=[(1, "WrongSample", "TargetA", 22.0), (2, "Sample1", "TargetA", None)],
        n_rows=8, n_cols=12,
    )
    _, s_lbl = crossvalidate_eds_with_rdml(meta, wells, rdml_lbl, tol=1.0)
    assert s_lbl["verdict"] == "FAIL"
    assert s_lbl["label_mismatch_wells"] == ["A1"]

    # 5) Discordant Cq call (A2 has Cq in RDML, NaN in EDS) -> FAIL
    rdml_disc = write_minimal_rdml(
        tmp_path / "disc.rdml",
        wells=[(1, "Sample0", "TargetA", 22.0), (2, "Sample1", "TargetA", 30.0)],
        n_rows=8, n_cols=12,
    )
    _, s_disc = crossvalidate_eds_with_rdml(meta, wells, rdml_disc, tol=1.0)
    assert s_disc["verdict"] == "FAIL"
    assert s_disc["discordant_wells"] == ["A2"]


def test_cli_crossvalidate_outputs_csv_provenance_and_report(tmp_path, monkeypatch):
    eds, rdml = _make_matching_v2_and_rdml(tmp_path)
    monkeypatch.setattr("sys.argv", [
        "qpcr-analyze", str(eds), "--stage", "reports",
        "--crossvalidate", str(rdml), "--crossval-tol", "0.01",
    ])
    cli.main()
    out_dir = cli.output_dir_for(eds)
    cv_csv = out_dir / "csv" / "10-01-2026 - Pair - crossvalidation.csv"
    assert cv_csv.is_file()
    df_cv = pd.read_csv(cv_csv, keep_default_na=False)
    assert list(df_cv["Well"]) == ["A1", "A2"]
    prov = json.loads((out_dir / "provenance.json").read_text(encoding="utf-8"))
    assert prov["crossvalidation"]["verdict"] == "PASS"
    assert prov["crossvalidation"]["rdml_sha256"]
    md_text = (out_dir / "markdown" / "10-01-2026 - Pair.md").read_text(encoding="utf-8")
    assert "### RDML Cross-Validation" in md_text
    assert "**Verdict**: PASS" in md_text
