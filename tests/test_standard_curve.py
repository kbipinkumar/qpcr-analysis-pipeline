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


def test_rdml_target_scoped_quantities_and_dil_reciprocal(tmp_path):
    import zipfile
    from qpcr_pipeline.rdml_parser import parse_rdml

    rdml_xml = """<?xml version="1.0" encoding="UTF-8"?>
<rdml xmlns="http://www.rdml.org" version="1.3">
  <dateMade>2026-12-18T00:00:00Z</dateMade>
  <sample id="S_MULTI">
    <type>std</type>
    <quantity><targetId id="T_A"/><value>100</value><unit>cop</unit></quantity>
    <quantity><targetId id="T_B"/><value>10</value><unit>dil</unit></quantity>
  </sample>
  <target id="T_A"><dyeId id="SYBR"/></target>
  <target id="T_B"><dyeId id="SYBR"/></target>
  <thermalCyclingConditions id="TC1">
    <lidTemperature>105</lidTemperature>
    <step><nr>1</nr><temperature><temperature>60</temperature><duration>30</duration></temperature></step>
  </thermalCyclingConditions>
  <experiment id="E1">
    <run id="R1">
      <pcrFormat><rows>8</rows><columns>12</columns><rowLabel>ABC</rowLabel><columnLabel>123</columnLabel></pcrFormat>
      <thermalCyclingConditionsId id="TC1"/>
      <react id="1">
        <sample id="S_MULTI"/>
        <data><tar id="T_A"/><cq>20.0</cq><adp><cyc>1</cyc><fluor>100</fluor></adp><adp><cyc>2</cyc><fluor>500</fluor></adp></data>
        <data><tar id="T_B"/><cq>23.32</cq><adp><cyc>1</cyc><fluor>100</fluor></adp><adp><cyc>2</cyc><fluor>500</fluor></adp></data>
      </react>
    </run>
  </experiment>
</rdml>"""
    rdml_path = tmp_path / "18-12-2026 - RdmlQuant.rdml"
    with zipfile.ZipFile(rdml_path, "w") as zf:
        zf.writestr("rdml_data.xml", rdml_xml)

    _meta, wells = parse_rdml(rdml_path)
    by_t = {w["Oligo_Combination"]: w for w in wells}
    assert by_t["T_A"]["Concentration"] == pytest.approx(100.0)
    assert by_t["T_A"]["Conc_Unit"] == "cop"
    assert by_t["T_A"]["Conc_Source"] == "file:rdml_sample_quantity"
    assert by_t["T_B"]["Raw_Quantity"] == pytest.approx(10.0)
    assert by_t["T_B"]["Concentration"] == pytest.approx(0.1)
    assert by_t["T_B"]["Conc_Unit"] == "dil"
    assert by_t["T_B"]["Conc_Source"] == "derived:rdml_dil_reciprocal"


def test_cop_unit_equivalence_unknown_promotion_and_overflow_guards():
    wells = [
        _std_well("A1", "S1", conc=100.0, unit="cop", cq=20.0, role="unknown"),
        _std_well("A2", "S2", conc=10.0, unit="cop", cq=20.001, role="unknown"),
        _std_well("A3", "S3", conc=1.0, unit="cop", cq=20.002, role="unknown"),
        _std_well("A4", "UNK_EXTREME", conc=np.nan, unit=None, cq=5.0, role="sample"),
    ]
    design_info = {
        "sample_concentrations": [
            {"sample": "S1", "target": None, "concentration": 100.0, "unit": "copies/µL", "curve_id": "C1"},
            {"sample": "S2", "target": None, "concentration": 10.0, "unit": "copies/µL", "curve_id": "C1"},
            {"sample": "S3", "target": None, "concentration": 1.0, "unit": "copies/µL", "curve_id": "C1"},
        ]
    }
    merged = merge_concentrations(wells, design_info, [])
    assert all(w["Control_Role"] == "standard" for w in merged[:3])

    warns = []
    curve_df, ann_df = fit_standard_curves(pd.DataFrame(merged), warnings_out=warns)
    assert len(curve_df) == 1
    assert np.isnan(curve_df.iloc[0]["Efficiency_Pct"])
    assert np.isnan(ann_df.loc[ann_df["Template"] == "UNK_EXTREME", "Back_Calc_Conc"].iloc[0])
    assert any("overflow" in w.lower() for w in warns)


def test_merge_concentrations_skips_curve_validation_when_disabled():
    wells = [
        _std_well("A1", "SW1", conc=100.0, unit="copies", cq=20.0),
        _std_well("A2", "SB1", conc=100.0, unit="copies", cq=21.0),
        _std_well("A3", "UNK", conc=np.nan, unit=None, cq=22.0, role="sample"),
    ]
    design_info = {
        "sample_concentrations": [
            {"sample": "SW1", "target": None, "concentration": 100.0, "unit": "copies", "curve_id": "Water"},
            {"sample": "SB1", "target": None, "concentration": 100.0, "unit": "copies", "curve_id": "Buffer"},
        ]
    }
    with pytest.raises(InputError, match="Missing Curve_ID"):
        merge_concentrations([dict(w) for w in wells], design_info, [], validate_curves=True)

    merged = merge_concentrations([dict(w) for w in wells], design_info, [], validate_curves=False)
    assert merged[0]["Curve_ID"] == "Water"
    assert merged[1]["Curve_ID"] == "Buffer"
    assert merged[2]["Curve_ID"] is None


def test_malformed_quantities_warn_across_parsers(tmp_path):
    import json
    import zipfile
    from qpcr_pipeline.eds_parser import parse_eds
    from qpcr_pipeline.rdml_parser import parse_rdml

    # RDML malformed & non-positive quantity warnings
    rdml_xml = """<?xml version="1.0" encoding="UTF-8"?>
<rdml xmlns="http://www.rdml.org" version="1.3">
  <dateMade>2026-12-18T00:00:00Z</dateMade>
  <sample id="S_BAD">
    <type>std</type>
    <quantity targetId="T_A"><value>not_a_num</value><unit>cop</unit></quantity>
    <quantity targetId="T_B"><value>-5</value><unit>cop</unit></quantity>
  </sample>
  <target id="T_A"><dyeId id="SYBR"/></target>
  <target id="T_B"><dyeId id="SYBR"/></target>
  <thermalCyclingConditions id="TC1">
    <lidTemperature>105</lidTemperature>
    <step><nr>1</nr><temperature><temperature>60</temperature><duration>30</duration></temperature></step>
  </thermalCyclingConditions>
  <experiment id="E1"><run id="R1">
    <pcrFormat><rows>8</rows><columns>12</columns><rowLabel>ABC</rowLabel><columnLabel>123</columnLabel></pcrFormat>
    <thermalCyclingConditionsId id="TC1"/>
    <react id="1"><sample id="S_BAD"/>
      <data><tar id="T_A"/><cq>20.0</cq><adp><cyc>1</cyc><fluor>100</fluor></adp></data>
      <data><tar id="T_B"/><cq>21.0</cq><adp><cyc>1</cyc><fluor>100</fluor></adp></data>
    </react>
  </run></experiment>
</rdml>"""
    rdml_path = tmp_path / "18-12-2026 - BadQty.rdml"
    with zipfile.ZipFile(rdml_path, "w") as zf:
        zf.writestr("rdml_data.xml", rdml_xml)
    rmeta, rwells = parse_rdml(rdml_path)
    assert all(np.isnan(w["Concentration"]) for w in rwells)
    assert any("S_BAD" in w and "T_A" in w for w in rmeta["warnings"])
    assert any("S_BAD" in w and "T_B" in w for w in rmeta["warnings"])

    # EDS v2 malformed quantity warning
    eds_v2 = tmp_path / "18-12-2026 - BadV2Qty.eds"
    with zipfile.ZipFile(eds_v2, "w") as zf:
        zf.writestr("summary.json", json.dumps({"name": "BadV2", "blockType": "BLOCK_96W"}))
        zf.writestr("setup/plate_setup.json", json.dumps({
            "blockType": "BLOCK_96W",
            "wells": [{"index": 0, "sampleName": "S_V2", "targetAssignments": [{"targetName": "T1", "task": "STANDARD", "quantity": "bad"}]}],
        }))
        zf.writestr("primary/analysis_result.json", json.dumps({
            "wellResults": [{"wellIndex": 0, "reactionResults": [{"targetName": "T1", "task": "STANDARD", "amplificationResult": {"cq": 20.0, "deltaRn": [0.1] * 10}, "meltResult": {}}]}],
        }))
    v2meta, v2wells = parse_eds(eds_v2)
    assert np.isnan(v2wells[0]["Concentration"])
    assert any("S_V2" in w and "T1" in w for w in v2meta["warnings"])

    # EDS v1 malformed Qty warning
    eds_v1 = tmp_path / "18-12-2026 - BadV1Qty.eds"
    exp_xml = '<?xml version="1.0" encoding="UTF-8"?><Experiment><Name>BadV1</Name></Experiment>'
    plate_xml = '<?xml version="1.0" encoding="UTF-8"?><Plate><Rows>8</Rows><Columns>12</Columns></Plate>'
    ana_txt = "Well\tSample Name\tDetector Name\tTask\tCt\tQty\n0\tS_V1\tT1\tSTANDARD\t20.0\tabc\n"
    with zipfile.ZipFile(eds_v1, "w") as zf:
        zf.writestr("apldbio/sds/experiment.xml", exp_xml)
        zf.writestr("apldbio/sds/plate_setup.xml", plate_xml)
        zf.writestr("apldbio/sds/analysis_result.txt", ana_txt)
    v1meta, v1wells = parse_eds(eds_v1)
    assert np.isnan(v1wells[0]["Concentration"])
    assert any("S_V1" in w and "T1" in w for w in v1meta["warnings"])
