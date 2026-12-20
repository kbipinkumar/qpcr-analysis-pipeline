"""Tests for EDS v1 vendor-Cq precedence (--cq-source auto|vendor|heuristic) and cross-checking."""

import json
import logging
import zipfile

import numpy as np
import pandas as pd
import pytest

from qpcr_pipeline import cli
from qpcr_pipeline.eds_params import EdsAnalysisParams
from qpcr_pipeline.eds_parser import parse_eds
from qpcr_pipeline.errors import InputError
from tests.conftest import write_synthetic_eds_v1_mc, write_synthetic_eds_v2


def _add_v1_vendor_analysis(eds_path, final_flag: str = "true", vendor_cqs=(21.11, None, None)):
    """Add analysis_result.txt and optional FinalAnalysisCompleted to a synthetic v1_mc .eds."""
    with zipfile.ZipFile(eds_path, "r") as zin:
        items = {n: zin.read(n) for n in zin.namelist()}

    exp_txt = items["apldbio/sds/experiment.xml"].decode("utf-8")
    if final_flag is not None:
        exp_txt = exp_txt.replace("</Experiment>", f"<FinalAnalysisCompleted>{final_flag}</FinalAnalysisCompleted></Experiment>")
        items["apldbio/sds/experiment.xml"] = exp_txt.encode("utf-8")

    lines = ["Session Name\t", "Well\tSample Name\tDetector\tTask\tCt\tAvg Ct"]
    for idx, cq_val in enumerate(vendor_cqs):
        ct_str = f"{cq_val}" if cq_val is not None else "Undetermined"
        lines.append(f"{idx}\tSample{idx}\tTargetA\tTarget\t{ct_str}\t{ct_str}")
        lines.append("Rn values\t1.0\t2.0")
        lines.append("Delta Rn values\t0.1\t0.2")
    items["apldbio/sds/analysis_result.txt"] = ("\n".join(lines) + "\n").encode("utf-8")

    with zipfile.ZipFile(eds_path, "w") as zout:
        for k, v in items.items():
            zout.writestr(k, v)


def test_v1_auto_picks_vendor_when_final_and_heuristic_otherwise(tmp_path):
    eds_final = write_synthetic_eds_v1_mc(tmp_path / "10-01-2026 - Final.eds")
    _add_v1_vendor_analysis(eds_final, final_flag="true", vendor_cqs=(21.11, None, None))
    meta_f, wells_f = parse_eds(eds_final, cq_source="auto")
    assert wells_f[0]["Cq_Source"] == "vendor"
    assert wells_f[0]["Cq"] == pytest.approx(21.11)
    assert wells_f[0]["Cq_Vendor"] == pytest.approx(21.11)
    assert wells_f[0]["Cq_Heuristic"] == pytest.approx(17.206252, abs=1e-6)
    assert "analysis_result.txt" in meta_f["cq_method"]

    eds_not_final = write_synthetic_eds_v1_mc(tmp_path / "10-01-2026 - NotFinal.eds")
    _add_v1_vendor_analysis(eds_not_final, final_flag="false", vendor_cqs=(21.11, None, None))
    _, wells_nf = parse_eds(eds_not_final, cq_source="auto")
    assert wells_nf[0]["Cq_Source"] == "heuristic"
    assert wells_nf[0]["Cq"] == pytest.approx(17.206252, abs=1e-6)

    eds_unknown = write_synthetic_eds_v1_mc(tmp_path / "10-01-2026 - UnknownFinal.eds")
    _add_v1_vendor_analysis(eds_unknown, final_flag=None, vendor_cqs=(21.11, None, None))
    _, wells_u = parse_eds(eds_unknown, cq_source="auto")
    assert wells_u[0]["Cq_Source"] == "heuristic"


def test_v1_vendor_raises_when_missing_and_heuristic_matches_characterisation(tmp_path):
    eds = write_synthetic_eds_v1_mc(tmp_path / "10-01-2026 - NoVendor.eds")
    with pytest.raises(InputError, match="analysis_result.txt"):
        parse_eds(eds, cq_source="vendor")

    _, wells_h = parse_eds(eds, cq_source="heuristic")
    assert wells_h[0]["Cq_Source"] == "heuristic"
    assert wells_h[0]["Cq"] == pytest.approx(17.206252, abs=1e-6)


def test_v1_crosscheck_tolerance_and_cli_provenance(tmp_path, monkeypatch, caplog):
    eds = write_synthetic_eds_v1_mc(tmp_path / "10-01-2026 - CrossCheck.eds")
    _add_v1_vendor_analysis(eds, final_flag="true", vendor_cqs=(21.11, None, None))

    with caplog.at_level(logging.WARNING, logger="qpcr_pipeline"):
        parse_eds(eds, cq_source="auto", params=EdsAnalysisParams(cq_crosscheck_tolerance=1.0))
    assert any("discrepancy" in m for m in caplog.messages)

    monkeypatch.setattr("sys.argv", ["qpcr-analyze", str(eds), "--stage", "analyze", "--cq-source", "vendor"])
    cli.main()
    out_dir = tmp_path / "10-01-2026 - CrossCheck_eds"
    prov = json.loads((out_dir / "provenance.json").read_text(encoding="utf-8"))
    assert prov["run"]["args"]["cq_source"] == "vendor"

    df = pd.read_csv(out_dir / "csv" / "10-01-2026 - CrossCheck.csv")
    assert {"Cq_Source", "Cq_Vendor", "Cq_Heuristic"}.issubset(df.columns)
    assert (df["Cq_Source"] == "vendor").all()


def test_v2_populates_cq_source(tmp_path):
    eds = write_synthetic_eds_v2(tmp_path / "10-01-2026 - V2 Src.eds")
    meta, wells = parse_eds(eds)
    assert meta["cq_source"] == "vendor"
    assert all(w["Cq_Source"] == "vendor" for w in wells)


def test_v1_vendor_exact_match_only_and_mismatch_handling(tmp_path, caplog):
    eds = write_synthetic_eds_v1_mc(tmp_path / "10-01-2026 - TargetMismatch.eds")
    _add_v1_vendor_analysis(eds, final_flag="true", vendor_cqs=(21.11, 22.22, 23.33))

    # Change target name in analysis_result.txt for well 0 (TargetA -> DifferentTarget)
    # and add whitespace around target name for well 1 ("  TargetA  ") to test stripping
    with zipfile.ZipFile(eds, "r") as zin:
        items = {n: zin.read(n) for n in zin.namelist()}
    txt = items["apldbio/sds/analysis_result.txt"].decode("utf-8")
    txt = txt.replace("0\tSample0\tTargetA\t", "0\tSample0\tDifferentTarget\t", 1)
    txt = txt.replace("1\tSample1\tTargetA\t", "1\tSample1\t  TargetA  \t", 1)
    items["apldbio/sds/analysis_result.txt"] = txt.encode("utf-8")
    with zipfile.ZipFile(eds, "w") as zout:
        for k, v in items.items():
            zout.writestr(k, v)

    with caplog.at_level(logging.WARNING, logger="qpcr_pipeline"):
        meta, wells = parse_eds(eds, cq_source="auto")

    # Well 0 (A1) has no exact (idx, target) match -> falls back to heuristic + aggregated warning
    assert wells[0]["Well"] == "A1"
    assert wells[0]["Cq_Source"] == "heuristic"
    assert "Cq_Vendor" not in wells[0]
    assert any("A1" in m and "exact vendor" in m for m in caplog.messages)
    assert any("A1" in w and "exact vendor" in w for w in meta["warnings"])
    # Well 1 (A2) matched after whitespace stripping -> vendor
    assert wells[1]["Well"] == "A2"
    assert wells[1]["Cq_Source"] == "vendor"
    assert wells[1]["Cq"] == pytest.approx(22.22)

    # In vendor mode, missing exact match must raise InputError
    with pytest.raises(InputError, match="A1"):
        parse_eds(eds, cq_source="vendor")

    # Effective cq_source is "mixed" when some wells use vendor and some use heuristic
    assert meta["cq_source"] == "mixed"
    assert meta["cq_source_requested"] == "auto"


def test_v1_vendor_ct_located_by_header_and_missing_header_handled(tmp_path, caplog, monkeypatch):
    eds = write_synthetic_eds_v1_mc(tmp_path / "10-01-2026 - HeaderCt.eds")
    _add_v1_vendor_analysis(eds, final_flag="true", vendor_cqs=(21.11, 22.22, 23.33))

    # Move Ct column from position 4 to position 5 by inserting an extra column before Ct
    with zipfile.ZipFile(eds, "r") as zin:
        items = {n: zin.read(n) for n in zin.namelist()}
    lines = items["apldbio/sds/analysis_result.txt"].decode("utf-8").splitlines()
    shifted = []
    for ln in lines:
        parts = ln.split("\t")
        if parts[0].strip() == "Well":
            parts.insert(4, "ExtraCol")
        elif parts[0].strip().isdigit():
            parts.insert(4, "ignored")
        shifted.append("\t".join(parts))
    items["apldbio/sds/analysis_result.txt"] = ("\n".join(shifted) + "\n").encode("utf-8")
    with zipfile.ZipFile(eds, "w") as zout:
        for k, v in items.items():
            zout.writestr(k, v)

    meta_ok, wells_ok = parse_eds(eds, cq_source="vendor")
    assert meta_ok["cq_source"] == "vendor"
    assert meta_ok["cq_source_requested"] == "vendor"
    assert wells_ok[0]["Cq"] == pytest.approx(21.11)

    # Now remove the header row completely -> warning + heuristic in auto, InputError in vendor
    no_hdr_lines = [ln for ln in shifted if not ln.startswith("Well\t")]
    items["apldbio/sds/analysis_result.txt"] = ("\n".join(no_hdr_lines) + "\n").encode("utf-8")
    with zipfile.ZipFile(eds, "w") as zout:
        for k, v in items.items():
            zout.writestr(k, v)

    with caplog.at_level(logging.WARNING, logger="qpcr_pipeline"):
        meta_nh, wells_nh = parse_eds(eds, cq_source="auto")
    assert meta_nh["cq_source"] == "heuristic"
    assert meta_nh["cq_source_requested"] == "auto"
    assert all(w["Cq_Source"] == "heuristic" for w in wells_nh)
    assert any("Header row with 'Ct' column missing" in m for m in caplog.messages)

    with pytest.raises(InputError):
        parse_eds(eds, cq_source="vendor")

    # End-to-end CLI provenance records derived.cq_source_counts
    monkeypatch.setattr("sys.argv", ["qpcr-analyze", str(eds), "--stage", "analyze"])
    cli.main()
    prov = json.loads((tmp_path / "10-01-2026 - HeaderCt_eds" / "provenance.json").read_text(encoding="utf-8"))
    assert prov["derived"]["cq_source_counts"] == {"heuristic": 3}


def test_eds_v2_and_v1_extract_standard_concentrations(tmp_path):
    from qpcr_pipeline.eds_parser import parse_eds

    # EDS v2 quantity
    eds_v2 = tmp_path / "14-12-2026 - V2Qty.eds"
    with zipfile.ZipFile(eds_v2, "w") as zf:
        zf.writestr("summary.json", json.dumps({"name": "V2Qty", "blockType": "BLOCK_96W"}))
        zf.writestr("setup/plate_setup.json", json.dumps({
            "blockType": "BLOCK_96W",
            "wells": [{"index": 0, "sampleName": "STD1", "targetAssignments": [{"targetName": "T1", "task": "STANDARD", "quantity": 1e5}]}],
        }))
        zf.writestr("primary/analysis_result.json", json.dumps({
            "wellResults": [{"wellIndex": 0, "reactionResults": [{"targetName": "T1", "task": "STANDARD", "amplificationResult": {"cq": 20.0, "deltaRn": [0.1] * 10}, "meltResult": {}}]}],
        }))
    _, w2 = parse_eds(eds_v2)
    assert w2[0]["Concentration"] == pytest.approx(1e5)
    assert w2[0]["Conc_Unit"] is None
    assert w2[0]["Conc_Source"] == "file:eds_v2_plate_setup"
    assert w2[0]["Control_Role"] == "standard"

    # EDS v1 Qty from analysis_result.txt (even when Ct absent)
    eds_v1 = tmp_path / "14-12-2026 - V1Qty.eds"
    exp_xml = '<?xml version="1.0" encoding="UTF-8"?><Experiment><Name>V1Qty</Name></Experiment>'
    plate_xml = '<?xml version="1.0" encoding="UTF-8"?><Plate><Rows>8</Rows><Columns>12</Columns></Plate>'
    ana_txt = "Well\tSample Name\tDetector Name\tTask\tQty\n0\tSTD1\tT1\tSTANDARD\t1000.0\nRn values\t1.0\t2.0\nDelta Rn values\t0.1\t0.2\n"
    with zipfile.ZipFile(eds_v1, "w") as zf:
        zf.writestr("apldbio/sds/experiment.xml", exp_xml)
        zf.writestr("apldbio/sds/plate_setup.xml", plate_xml)
        zf.writestr("apldbio/sds/analysis_result.txt", ana_txt)
    _, w1 = parse_eds(eds_v1, cq_source="auto")
    assert w1[0]["Concentration"] == pytest.approx(1000.0)
    assert w1[0]["Conc_Source"] == "file:eds_v1_analysis_txt"
    assert w1[0]["Control_Role"] == "standard"
    with pytest.raises(InputError, match="no usable Ct table"):
        parse_eds(eds_v1, cq_source="vendor")

    # Present Ct column containing Undetermined stays valid for vendor mode
    eds_v1_undet = tmp_path / "14-12-2026 - V1Undet.eds"
    ana_undet = "Well\tSample Name\tDetector Name\tTask\tCt\tQty\n0\tSTD1\tT1\tSTANDARD\tUndetermined\t1000.0\n"
    with zipfile.ZipFile(eds_v1_undet, "w") as zf:
        zf.writestr("apldbio/sds/experiment.xml", exp_xml)
        zf.writestr("apldbio/sds/plate_setup.xml", plate_xml)
        zf.writestr("apldbio/sds/analysis_result.txt", ana_undet)
    _, wu = parse_eds(eds_v1_undet, cq_source="vendor")
    assert wu[0]["Cq_Source"] == "vendor"
    assert np.isnan(wu[0]["Cq"])
    assert wu[0]["Concentration"] == pytest.approx(1000.0)
