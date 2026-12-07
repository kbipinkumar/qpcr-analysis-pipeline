"""Tests for QuantStudio .eds v1.3.x XML/text and v2.0.0 JSON parsing."""

import json
import logging
from pathlib import Path
import zipfile

import numpy as np
import pytest

from qpcr_pipeline import cli
from qpcr_pipeline.eds_parser import parse_eds
from qpcr_pipeline.thresholds import QCThresholds


def _write_synthetic_eds_v2(path: Path) -> Path:
    summary = {
        "experimentName": "SynthV2Exp",
        "runStatus": "COMPLETE",
        "instrumentType": "QuantStudio 5",
        "blockType": "96-well",
    }
    run_sum = {"startTime": "2026-01-10T10:00:00Z", "endTime": "2026-01-10T11:00:00Z"}
    plate = {
        "wells": [
            {"index": 0, "sampleName": "SampleA"},
            {"index": 1, "sampleName": "SampleB"},
        ]
    }
    analysis = {
        "wellResults": [
            {
                "wellIndex": 0,
                "reactionResults": [{
                    "targetName": "Gene1",
                    "amplificationResult": {"cq": 21.5, "deltaRn": [0.1 * c for c in range(1, 41)]},
                    "meltResult": {
                        "derivativeRnTemperatures": [75.0, 80.0, 85.0],
                        "derivativeRn": [1.0, 25.0, 2.0],
                        "peaks": [{"temperature": 80.0}],
                    },
                }],
            },
            {
                "wellIndex": 1,
                "reactionResults": [{
                    "targetName": "Gene1",
                    "amplificationResult": {"cq": -1.0, "deltaRn": [0.01] * 40},
                    "meltResult": {
                        "derivativeRnTemperatures": [75.0, 80.0, 85.0],
                        "derivativeRn": [0.5, 0.6, 0.4],
                        "peaks": [],
                    },
                }],
            },
        ]
    }
    with zipfile.ZipFile(path, "w") as zf:
        zf.writestr("summary.json", json.dumps(summary))
        zf.writestr("run/run_summary.json", json.dumps(run_sum))
        zf.writestr("setup/plate_setup.json", json.dumps(plate))
        zf.writestr("primary/analysis_result.json", json.dumps(analysis))
    return path


def _write_synthetic_eds_v1(path: Path, include_melt: bool = True, include_tc: bool = True) -> Path:
    manifest = (
        "Manifest-Version: 1.0\n"
        "Implementation-Title: QuantStudio 6 and 7 Software\n"
        "Implementation-Version: 1.2\n"
        "Specification-Version: 1.3.0\n"
    )
    experiment_xml = (
        '<?xml version="1.0" encoding="UTF-8"?>'
        '<Experiment><Name>SynthV1Exp</Name><RunState>COMPLETE</RunState>'
        '<RunStartTime>1455343126000</RunStartTime><RunEndTime>1455347757734</RunEndTime></Experiment>'
    )
    plate_setup_xml = (
        '<?xml version="1.0" encoding="UTF-8"?>'
        '<Plate><Rows>16</Rows><Columns>24</Columns></Plate>'
    )
    tc_xml = (
        '<?xml version="1.0" encoding="UTF-8"?>'
        '<TCProtocol><ProtocolName>FastSYBR</ProtocolName><UserName>LabUser</UserName>'
        '<CoverTemperature>105.0</CoverTemperature>'
        '<TCStage><StageFlag>CYCLING</StageFlag><NumOfRepetitions>40</NumOfRepetitions>'
        '<TCStep><CollectionFlag>0</CollectionFlag><Temperature>95.0</Temperature></TCStep>'
        '<TCStep><CollectionFlag>1</CollectionFlag><Temperature>58.0</Temperature></TCStep>'
        '</TCStage></TCProtocol>'
    )
    drn_1 = "\t".join(str(round(0.05 * i, 3)) for i in range(1, 41))
    drn_2 = "\t".join(["0.01"] * 40)
    analysis_txt = (
        "Session Name\t\n"
        "Well\tSample Name\tDetector\tTask\tCt\tAvg Ct\n"
        "0\tSampleA\tGene1\tTarget\t23.45\t23.45\n"
        f"Rn values\t{drn_1}\n"
        f"Delta Rn values\t{drn_1}\n"
        "DDCT Values\t0.0\n"
        "24\tSampleB\tGene1\tTarget\tUndetermined\t\n"
        f"Rn values\t{drn_2}\n"
        f"Delta Rn values\t{drn_2}\n"
        "DDCT Values\t\n"
        "Study RQ Values\tignored\n"
    )
    melt_txt = (
        "Session Name\t\n"
        "Well\tSample Name\tDetector\tTask\tTm\n"
        "0\tSampleA\tGene1\tTarget\t81.2\n"
        "Sample Temperatures\t75.0\t81.2\t85.0\n"
        "Rn values\t10.0\t8.0\t2.0\n"
        "Delta Rn Sample Temperatures\t75.0\t81.2\t85.0\n"
        "Delta Rn values\t1.0\t30.0\t1.5\n"
        "24\tSampleB\tGene1\tTarget\t\n"
        "Sample Temperatures\t75.0\t81.2\t85.0\n"
        "Rn values\t1.0\t1.0\t1.0\n"
        "Delta Rn Sample Temperatures\t75.0\t81.2\t85.0\n"
        "Delta Rn values\t0.2\t0.3\t0.1\n"
    )
    with zipfile.ZipFile(path, "w") as zf:
        zf.writestr("apldbio/sds/Manifest.mf", manifest)
        zf.writestr("apldbio/sds/experiment.xml", experiment_xml)
        zf.writestr("apldbio/sds/plate_setup.xml", plate_setup_xml)
        zf.writestr("apldbio/sds/analysis_result.txt", analysis_txt)
        if include_tc:
            zf.writestr("apldbio/sds/tcprotocol.xml", tc_xml)
        if include_melt:
            zf.writestr("apldbio/sds/meltcuve_result.txt", melt_txt)
    return path


def test_parse_eds_v2_json(tmp_path):
    eds = _write_synthetic_eds_v2(tmp_path / "10-01-2026 - V2 Run.eds")
    meta, wells = parse_eds(eds, thresholds=QCThresholds(undetermined_cq=42.0))

    assert meta["eds_spec_version"] is None
    assert meta["n_cycles"] == 40
    assert len(wells) == 2
    assert wells[0]["Well"] == "A1" and wells[0]["Amplified"] is True and wells[0]["Cq"] == pytest.approx(21.5)
    assert wells[1]["Well"] == "A2" and wells[1]["Amplified"] is False and wells[1]["Cq_Adj"] == pytest.approx(42.0)


def test_parse_eds_v1_xml_and_cli_pptx(tmp_path, monkeypatch):
    eds = _write_synthetic_eds_v1(tmp_path / "10-01-2026 - V1 Run.eds")
    meta, wells = parse_eds(eds)

    assert meta["eds_spec_version"] == "1.3.0"
    assert meta["n_cycles"] == 40
    assert meta["experimenter_id"] == "LabUser"
    assert meta["plate_format"] == "16x24 (384-well)"
    assert "QuantStudio 6 and 7 Software 1.2" == meta["software"]
    assert len(wells) == 2

    w0, w1 = wells[0], wells[1]
    assert w0["Well"] == "A1" and w0["Annealing_Temp_C"] == pytest.approx(58.0)
    assert w0["Amplified"] is True and w0["Cq"] == pytest.approx(23.45) and w0["Tm_C"] == pytest.approx(81.2)
    assert w1["Well"] == "B1" and w1["Amplified"] is False and np.isnan(w1["Cq"])

    monkeypatch.setattr("sys.argv", ["qpcr-analyze", str(eds), "--stage", "pptx"])
    cli.main()
    prov = json.loads((tmp_path / "10-01-2026 - V1 Run_eds" / "provenance.json").read_text(encoding="utf-8"))
    assert prov["status"] == "complete"
    assert prov["run"]["operator"] == {"value": "LabUser", "source": "eds"}
    assert prov["derived"] == {
        "n_cycles": 40,
        "delta_cq_bound_basis": "n_cycles",
        "cq_source_counts": {"vendor": 2},
        "task_values": {"Target": 2},
        "sample_type_values": {"<none>": 2},
    }
    from dataclasses import asdict
    from qpcr_pipeline.eds_params import DEFAULT_EDS_PARAMS
    assert prov["analysis_params"] == asdict(DEFAULT_EDS_PARAMS)
    assert "run_file_metadata_sources" in prov["inputs"]
    assert prov["inputs"]["run_file_metadata_sources"]["experiment_id"] == "file:apldbio/sds/experiment.xml#Name"
    assert isinstance(prov["assumptions"], list)
    assert "cq_source_requested" not in prov["assumptions"]
    assert prov["run"]["args"]["cq_source"] == "auto"
    assert "cq_method" in prov["derived_fields"]
    assert "experiment_id" not in prov["assumptions"]


def test_parse_eds_v1_missing_optional_files_warns(tmp_path, caplog):
    eds = _write_synthetic_eds_v1(tmp_path / "10-01-2026 - V1 Partial.eds", include_melt=False, include_tc=False)
    with caplog.at_level(logging.WARNING, logger="qpcr_pipeline"):
        meta, wells = parse_eds(eds)
    assert len(wells) == 2
    assert any("tcprotocol.xml" in w for w in meta["warnings"])
    assert any("meltcuve_result.txt" in w for w in meta["warnings"])


def test_parse_eds_unsupported_raises_value_error(tmp_path):
    bad = tmp_path / "bad.eds"
    with zipfile.ZipFile(bad, "w") as zf:
        zf.writestr("unknown.txt", "data")
    with pytest.raises(ValueError, match="Unsupported .eds version"):
        parse_eds(bad)


def test_parse_eds_v1_multistage_cycling_and_interior_blank_cycle(tmp_path):
    from qpcr_pipeline.eds_parser import _parse_num_series
    series = _parse_num_series(["1.0", "", "3.0", "", ""])
    assert len(series) == 3
    assert series[0] == pytest.approx(1.0) and np.isnan(series[1]) and series[2] == pytest.approx(3.0)

    eds = tmp_path / "10-01-2026 - V1 MultiStage.eds"
    tc_xml = (
        '<?xml version="1.0" encoding="UTF-8"?>'
        '<TCProtocol><ProtocolName>Multi</ProtocolName><CoverTemperature>105.0</CoverTemperature>'
        '<TCStage><StageFlag>CYCLING</StageFlag><NumOfRepetitions>10</NumOfRepetitions></TCStage>'
        '<TCStage><StageFlag>CYCLING</StageFlag><NumOfRepetitions>30</NumOfRepetitions>'
        '<TCStep><CollectionFlag>1</CollectionFlag><Temperature>60.0</Temperature></TCStep>'
        '</TCStage></TCProtocol>'
    )
    analysis_txt = "Session Name\t\nWell\tSample Name\tDetector\tTask\tCt\n0\tSampleA\tGene1\tTarget\t20.0\n"
    with zipfile.ZipFile(eds, "w") as zf:
        zf.writestr("apldbio/sds/experiment.xml", "<Experiment><Name>MS</Name></Experiment>")
        zf.writestr("apldbio/sds/plate_setup.xml", "<Plate><Rows>16</Rows><Columns>24</Columns></Plate>")
        zf.writestr("apldbio/sds/tcprotocol.xml", tc_xml)
        zf.writestr("apldbio/sds/analysis_result.txt", analysis_txt)
    meta, _ = parse_eds(eds)
    assert meta["n_cycles"] == 40


def test_eds_nan_temp_and_none_metadata_end_to_end(tmp_path, monkeypatch):
    """NaN Annealing_Temp_C and None metadata flow cleanly through reports, plots, PPTX, and CSV."""
    from tests.conftest import write_synthetic_eds_v2

    eds = write_synthetic_eds_v2(tmp_path / "10-01-2026 - NaN Temp Run.eds")
    meta, _ = parse_eds(eds)
    assert meta["lid_temp_c"] is None
    assert meta["thermal_protocol"] is None
    assert meta["bg_method"] is None

    monkeypatch.setattr("sys.argv", ["qpcr-analyze", str(eds), "--stage", "reports"])
    cli.main()

    out_dir = tmp_path / "10-01-2026 - NaN Temp Run_eds"
    summary_csv = (out_dir / "csv" / "10-01-2026 - NaN Temp Run_summary.csv").read_text(encoding="utf-8")
    assert "TargetA" in summary_csv
    md_text = (out_dir / "markdown" / "10-01-2026 - NaN Temp Run.md").read_text(encoding="utf-8")
    assert "not recorded" in md_text
    assert "| n/a |" in md_text
    assert (out_dir / "pptx" / "10-01-2026 - NaN Temp Run.pptx").exists()


def test_eds_v1_missing_melt_temps_and_missing_rox(tmp_path, caplog):
    from tests.conftest import write_synthetic_eds_v1_mc

    eds = write_synthetic_eds_v1_mc(
        tmp_path / "10-01-2026 - Missing Melt.eds",
        include_sample_temps=False,
    )
    with caplog.at_level(logging.WARNING, logger="qpcr_pipeline"):
        _, wells = parse_eds(eds)
    assert len(wells) == 3
    assert len(wells[0]["tmps"]) == 0
    assert len(wells[0]["dflt"]) == 0
    assert np.isnan(wells[0]["Tm_C"])
    assert any("SampleTemperatures" in w for w in caplog.messages)


def test_eds_missing_plate_geometry_raises_input_error(tmp_path):
    from qpcr_pipeline.errors import InputError

    bad_v2 = tmp_path / "bad_v2.eds"
    with zipfile.ZipFile(bad_v2, "w") as zf:
        zf.writestr("summary.json", json.dumps({"experimentName": "Bad"}))
    with pytest.raises(InputError, match="plate geometry"):
        parse_eds(bad_v2)

    bad_v1 = tmp_path / "bad_v1.eds"
    with zipfile.ZipFile(bad_v1, "w") as zf:
        zf.writestr("apldbio/sds/experiment.xml", "<Experiment><Name>Bad</Name></Experiment>")
        zf.writestr("apldbio/sds/analysis_result.txt", "Well\tSample Name\tDetector\tTask\tCt\n0\tS\tT\tTarget\t20\n")
    with pytest.raises(InputError, match="plate_setup.xml"):
        parse_eds(bad_v1)


def test_epoch_ms_to_iso_invalid_returns_none(caplog):
    from qpcr_pipeline.eds_parser import _epoch_ms_to_iso

    with caplog.at_level(logging.WARNING, logger="qpcr_pipeline"):
        assert _epoch_ms_to_iso("not-a-number") is None
    assert any("Invalid epoch timestamp" in m for m in caplog.messages)


def test_v1_missing_or_unmatched_reporter_skips_well_and_warns(tmp_path, caplog):
    from tests.conftest import write_synthetic_eds_v1_mc

    eds = write_synthetic_eds_v1_mc(tmp_path / "10-01-2026 - BadReporter.eds")
    with zipfile.ZipFile(eds, "r") as zin:
        items = {n: zin.read(n) for n in zin.namelist()}

    ps_txt = items["apldbio/sds/plate_setup.xml"].decode("utf-8")
    # Well 0 (A1): remove <Reporter> tag; Well 1 (A2): set <Reporter> to dye not in DyeList
    ps_txt = ps_txt.replace("<Reporter>SYBR</Reporter>", "", 1)
    ps_txt = ps_txt.replace("<Reporter>SYBR</Reporter>", "<Reporter>HEX</Reporter>", 1)
    items["apldbio/sds/plate_setup.xml"] = ps_txt.encode("utf-8")

    with zipfile.ZipFile(eds, "w") as zout:
        for k, v in items.items():
            zout.writestr(k, v)

    with caplog.at_level(logging.WARNING, logger="qpcr_pipeline"):
        meta, wells = parse_eds(eds)

    # Wells A1 and A2 must be skipped (never given a default dye); only A3 remains
    assert [w["Well"] for w in wells] == ["A3"]
    assert any("Skipped wells with missing/unmatched reporter dye: A1, A2" in m for m in caplog.messages)
    assert any("Skipped wells with missing/unmatched reporter dye: A1, A2" in w for w in meta["warnings"])


def test_v1_multiplex_wells_log_aggregated_warning_and_keep_first_detector(tmp_path, caplog):
    from tests.conftest import write_synthetic_eds_v1_mc

    eds = write_synthetic_eds_v1_mc(tmp_path / "10-01-2026 - Multiplex.eds")
    with zipfile.ZipFile(eds, "r") as zin:
        items = {n: zin.read(n) for n in zin.namelist()}

    ps_txt = items["apldbio/sds/plate_setup.xml"].decode("utf-8")
    second_task = "<DetectorTask><Detector><Name>TargetB</Name><Reporter>HEX</Reporter></Detector></DetectorTask>"
    # Add a second DetectorTask to well 0 and well 2
    ps_txt = ps_txt.replace(
        "<Detector><Name>TargetA</Name><Reporter>SYBR</Reporter></Detector></DetectorTask>",
        "<Detector><Name>TargetA</Name><Reporter>SYBR</Reporter></Detector></DetectorTask>" + second_task,
        1,
    )
    # Replace the third occurrence (well 2) by splitting on TargetA
    parts = ps_txt.rsplit("</DetectorTask></DetectorTaskList>", 1)
    ps_txt = f"</DetectorTask>{second_task}</DetectorTaskList>".join(parts)
    items["apldbio/sds/plate_setup.xml"] = ps_txt.encode("utf-8")

    with zipfile.ZipFile(eds, "w") as zout:
        for k, v in items.items():
            zout.writestr(k, v)

    with caplog.at_level(logging.WARNING, logger="qpcr_pipeline"):
        meta, wells = parse_eds(eds)

    # Only the first detector (TargetA) is analysed for each well
    assert [w["Well"] for w in wells] == ["A1", "A2", "A3"]
    assert all(w["Oligo_Combination"] == "TargetA" for w in wells)
    assert any("only the first detector is analysed" in m and "A1, A3" in m for m in caplog.messages)
    assert any("only the first detector is analysed" in w and "A1, A3" in w for w in meta["warnings"])


def test_eds_v2_block_384w_epoch_ts_and_peak_selection(tmp_path):
    eds = tmp_path / "10-01-2026 - V2 RealSchema.eds"
    with zipfile.ZipFile(eds, "w") as zf:
        zf.writestr("summary.json", json.dumps({"name": "RealV2", "blockType": "BLOCK_384W", "instrumentType": "QS5"}))
        zf.writestr("setup/plate_setup.json", json.dumps({
            "blockType": "BLOCK_384W",
            "targets": [{"name": "T1", "reporter": "FAM"}],
            "wells": [{"index": 25, "sampleName": "S26"}],
        }))
        zf.writestr("primary/analysis_result.json", json.dumps({
            "wellResults": [{
                "wellIndex": 25,
                "reactionResults": [{
                    "targetName": "T1",
                    "amplificationResult": {"cq": 18.5, "deltaRn": [0.1] * 40},
                    "meltResult": {
                        "derivativeRnTemperatures": [75.0, 82.0, 88.0],
                        "derivativeRn": [10.0, 5.0, 40.0],
                        "peaks": [
                            {"temperature": 75.0, "height": 100.0, "percentage": 25.0},
                            {"temperature": 88.0, "height": 400.0, "percentage": 100.0},
                        ],
                    },
                }],
            }]
        }))
    meta, wells = parse_eds(eds)
    assert meta["experiment_id"] == "RealV2"
    assert meta["plate_format"] == "16x24 (384-well)"
    assert meta["block_type"] == "BLOCK_384W"
    assert len(wells) == 1
    assert wells[0]["Well"] == "B2"  # 25 // 24 = 1 (B), 25 % 24 + 1 = 2
    assert wells[0]["Fluor"] == "FAM"
    assert wells[0]["Tm_C"] == pytest.approx(88.0)


def test_eds_and_eds_rdml_coexist_without_output_dir_collision(tmp_path, monkeypatch):
    from tests.conftest import write_minimal_rdml, write_synthetic_eds_v1_mc

    eds = write_synthetic_eds_v1_mc(tmp_path / "10-01-2026 - Coexist.eds")
    rdml = write_minimal_rdml(tmp_path / "10-01-2026 - Coexist.eds.rdml")

    monkeypatch.setattr("sys.argv", ["qpcr-analyze", str(eds), "--stage", "analyze"])
    cli.main()
    monkeypatch.setattr("sys.argv", ["qpcr-analyze", str(rdml), "--stage", "analyze"])
    cli.main()

    assert (tmp_path / "10-01-2026 - Coexist_eds" / "provenance.json").is_file()
    assert (tmp_path / "10-01-2026 - Coexist.eds_rdml" / "provenance.json").is_file()


def test_v2_annealing_temp_sources_match_well_values(tmp_path):
    # 1) Derived from run_method.json stages
    eds_stage = tmp_path / "10-01-2026 - StageTemp.eds"
    with zipfile.ZipFile(eds_stage, "w") as zf:
        zf.writestr("summary.json", json.dumps({"name": "Stage", "blockType": "BLOCK_96W"}))
        zf.writestr("setup/run_method.json", json.dumps({
            "stages": [{"repeat": 40, "steps": [{"ramp": {"temperature": 62.0}, "hold": {"collectionProfile": {"processing": "QUANT"}}}]}]
        }))
        zf.writestr("setup/plate_setup.json", json.dumps({"wells": [{"index": 0, "sampleName": "S1"}]}))
        zf.writestr("primary/analysis_result.json", json.dumps({
            "wellResults": [{"wellIndex": 0, "reactionResults": [{"targetName": "T1", "amplificationResult": {"cq": 20.0, "deltaRn": [0.1] * 40}, "meltResult": {}}]}]
        }))

    m1, w1 = parse_eds(eds_stage)
    assert w1[0]["Annealing_Temp_C"] == pytest.approx(62.0)
    assert m1["_sources"]["annealing_temp_c"] == "derived:run_method.json stages"

    # 2) Overridden by CLI default_temp
    m2, w2 = parse_eds(eds_stage, default_temp=58.0)
    assert w2[0]["Annealing_Temp_C"] == pytest.approx(58.0)
    assert m2["_sources"]["annealing_temp_c"] == "cli"

    # 3) Absent from run_method.json and no override -> NaN and not_recorded
    eds_none = tmp_path / "10-01-2026 - NoTemp.eds"
    with zipfile.ZipFile(eds_none, "w") as zf:
        zf.writestr("summary.json", json.dumps({"name": "NoTemp", "blockType": "BLOCK_96W"}))
        zf.writestr("setup/plate_setup.json", json.dumps({"wells": [{"index": 0, "sampleName": "S1"}]}))
        zf.writestr("primary/analysis_result.json", json.dumps({
            "wellResults": [{"wellIndex": 0, "reactionResults": [{"targetName": "T1", "amplificationResult": {"cq": 20.0, "deltaRn": [0.1] * 40}, "meltResult": {}}]}]
        }))

    m3, w3 = parse_eds(eds_none)
    assert np.isnan(w3[0]["Annealing_Temp_C"])
    assert m3["_sources"]["annealing_temp_c"] == "not_recorded"


def test_eds_v2_null_arrays_negative_cq_and_mismatched_melt(tmp_path):
    eds = tmp_path / "10-01-2026 - V2 NullGuards.eds"
    with zipfile.ZipFile(eds, "w") as zf:
        zf.writestr("summary.json", json.dumps({"name": "NullGuards", "blockType": "BLOCK_96W"}))
        zf.writestr("setup/plate_setup.json", json.dumps({
            "blockType": "BLOCK_96W",
            "targets": [{"name": "T1", "reporter": "FAM"}],
            "wells": [{"index": 0, "sampleName": "NTC"}],
        }))
        zf.writestr("primary/analysis_result.json", json.dumps({
            "wellResults": [{
                "wellIndex": 0,
                "reactionResults": [{
                    "targetName": "T1",
                    "amplificationResult": {"cq": -1.0, "deltaRn": None, "rn": [1.0, 1.1, 1.2]},
                    "meltResult": {
                        "derivativeRnTemperatures": [],
                        "derivativeRn": [10.0, 20.0],
                        "peaks": None,
                    },
                }],
            }]
        }))
    meta, wells = parse_eds(eds)
    assert meta["n_cycles"] == 3
    assert len(wells) == 1
    assert np.isnan(wells[0]["Cq"])
    assert wells[0]["Amplified"] is False
    assert np.isnan(wells[0]["Tm_C"])
    assert len(wells[0]["fls"]) == 3
