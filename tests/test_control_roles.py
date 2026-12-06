"""Tests for per-well control role mapping across EDS v2, EDS v1, RDML, and CLI overrides."""

import json
import logging
import zipfile

import pandas as pd
import pytest

from qpcr_pipeline import cli
from qpcr_pipeline.eds_parser import parse_eds
from qpcr_pipeline.rdml_parser import parse_rdml


def test_v2_control_roles_from_task_and_sample_type(tmp_path):
    eds = tmp_path / "10-01-2026 - V2Roles.eds"
    with zipfile.ZipFile(eds, "w") as zf:
        zf.writestr("summary.json", json.dumps({"name": "R", "blockType": "BLOCK_96W"}))
        zf.writestr("setup/plate_setup.json", json.dumps({
            "blockType": "BLOCK_96W",
            "samples": [{"name": "FallbackNTC", "type": "NTC"}],
            "wells": [
                {"index": 0, "sampleName": "MillIQ"},
                {"index": 1, "sampleName": "PTC"},
                {"index": 2, "sampleName": "Unk1"},
                {"index": 3, "sampleName": "FallbackNTC"},
                {"index": 4, "sampleName": "NoTask"},
            ],
        }))
        zf.writestr("primary/analysis_result.json", json.dumps({
            "wellResults": [
                {"wellIndex": 0, "reactionResults": [{"targetName": "T1", "task": "NTC", "amplificationResult": {"cq": -1.0, "deltaRn": [0.01] * 20}, "meltResult": {}}]},
                {"wellIndex": 1, "reactionResults": [{"targetName": "T1", "task": "POSITIVE_CONTROL", "amplificationResult": {"cq": 18.0, "deltaRn": [0.1] * 20}, "meltResult": {}}]},
                {"wellIndex": 2, "reactionResults": [{"targetName": "T1", "task": "STANDARD", "amplificationResult": {"cq": 22.0, "deltaRn": [0.1] * 20}, "meltResult": {}}]},
                {"wellIndex": 3, "reactionResults": [{"targetName": "T1", "amplificationResult": {"cq": -1.0, "deltaRn": [0.01] * 20}, "meltResult": {}}]},
                {"wellIndex": 4, "reactionResults": [{"targetName": "T1", "amplificationResult": {"cq": 25.0, "deltaRn": [0.1] * 20}, "meltResult": {}}]},
            ]
        }))

    _, wells = parse_eds(eds)
    assert [(w["Control_Role"], w["Control_Role_Source"], w["Vendor_Task"]) for w in wells] == [
        ("ntc", "file", "NTC"),
        ("positive", "file", "POSITIVE_CONTROL"),
        ("sample", "file", "STANDARD"),
        ("ntc", "file", "NTC"),
        ("unknown", "none", None),
    ]


def test_v1_control_roles_from_plate_setup_and_analysis_txt(tmp_path):
    eds = tmp_path / "10-01-2026 - V1Roles.eds"
    exp_xml = '<?xml version="1.0" encoding="UTF-8"?><Experiment><Name>V1</Name><FinalAnalysisCompleted>true</FinalAnalysisCompleted></Experiment>'
    plate_xml = (
        '<?xml version="1.0" encoding="UTF-8"?><Plate><Rows>8</Rows><Columns>12</Columns>'
        '<FeatureMap><Feature><Id>sample</Id></Feature>'
        '<FeatureValue><Index>0</Index><FeatureItem><Sample><Name>S0</Name></Sample></FeatureItem></FeatureValue>'
        '<FeatureValue><Index>1</Index><FeatureItem><Sample><Name>S1</Name></Sample></FeatureItem></FeatureValue>'
        '<FeatureValue><Index>2</Index><FeatureItem><Sample><Name>S2</Name></Sample></FeatureItem></FeatureValue>'
        '</FeatureMap>'
        '<FeatureMap><Feature><Id>detector-task</Id></Feature>'
        '<FeatureValue><Index>0</Index><FeatureItem><DetectorTaskList><DetectorTask><Task>NTC</Task><Detector><Name>T1</Name><Reporter>SYBR</Reporter></Detector></DetectorTask></DetectorTaskList></FeatureItem></FeatureValue>'
        '<FeatureValue><Index>1</Index><FeatureItem><DetectorTaskList><DetectorTask><Task>POSITIVE_CONTROL</Task><Detector><Name>T1</Name><Reporter>SYBR</Reporter></Detector></DetectorTask></DetectorTaskList></FeatureItem></FeatureValue>'
        '<FeatureValue><Index>2</Index><FeatureItem><DetectorTaskList><DetectorTask><Detector><Name>T1</Name><Reporter>SYBR</Reporter></Detector></DetectorTask></DetectorTaskList></FeatureItem></FeatureValue>'
        '</FeatureMap></Plate>'
    )
    flags = [3] * 20
    mc_xml = (
        f'<?xml version="1.0" encoding="UTF-8"?><MulticomponentData><TCStageFlags>{json.dumps(flags)}</TCStageFlags>'
        + "".join(f'<DyeData WellIndex="{i}"><DyeList>[SYBR]</DyeList></DyeData>' for i in range(3))
        + "".join(f'<SignalData WellIndex="{i}"><ChannelData>{json.dumps([100.0] * 20)}</ChannelData></SignalData>' for i in range(3))
        + '</MulticomponentData>'
    )
    txt = "Session\t\nWell\tSample Name\tDetector\tTask\tCt\n0\tS0\tT1\tNTC\tUndetermined\n1\tS1\tT1\tPOSITIVE_CONTROL\t19.0\n2\tS2\tT1\tUNKNOWN\t21.0\n"
    with zipfile.ZipFile(eds, "w") as zf:
        zf.writestr("apldbio/sds/experiment.xml", exp_xml)
        zf.writestr("apldbio/sds/plate_setup.xml", plate_xml)
        zf.writestr("apldbio/sds/multicomponentdata.xml", mc_xml)
        zf.writestr("apldbio/sds/analysis_result.txt", txt)

    _, wells = parse_eds(eds)
    assert [(w["Control_Role"], w["Control_Role_Source"], w["Vendor_Task"]) for w in wells] == [
        ("ntc", "file", "NTC"),
        ("positive", "file", "POSITIVE_CONTROL"),
        ("sample", "file", "UNKNOWN"),
    ]


def test_rdml_control_roles_unmapped_info_and_absent_roles(tmp_path, caplog):
    xml = (
        '<?xml version="1.0" encoding="UTF-8"?>'
        '<rdml xmlns="http://www.rdml.org" version="1.2">'
        '<sample id="S_NTC"><type>ntc</type></sample>'
        '<sample id="S_POS"><type>pos</type></sample>'
        '<sample id="S_UNKN"><type>unkn</type></sample>'
        '<sample id="S_NAC"><type>nac</type></sample>'
        '<sample id="S_NONE"/>'
        '<thermalCyclingConditions id="P1"><step><temperature><temperature>60</temperature><duration>30</duration><measure>real time</measure></temperature></step></thermalCyclingConditions>'
        '<experiment id="E"><run id="R"><pcrFormat><rows>8</rows><columns>12</columns></pcrFormat>'
        '<react id="1"><sample id="S_NTC"/><data><tar id="T1"/><adp><cyc>1</cyc><fluor>1</fluor></adp></data></react>'
        '<react id="2"><sample id="S_POS"/><data><tar id="T1"/><cq>18</cq><adp><cyc>1</cyc><fluor>1</fluor></adp></data></react>'
        '<react id="3"><sample id="S_UNKN"/><data><tar id="T1"/><cq>22</cq><adp><cyc>1</cyc><fluor>1</fluor></adp></data></react>'
        '<react id="4"><sample id="S_NAC"/><data><tar id="T1"/><adp><cyc>1</cyc><fluor>1</fluor></adp></data></react>'
        '<react id="5"><sample id="S_NONE"/><data><tar id="T1"/><cq>23</cq><adp><cyc>1</cyc><fluor>1</fluor></adp></data></react>'
        '</run></experiment></rdml>'
    )
    rdml = tmp_path / "15-01-2026 - RDMLRoles.rdml"
    with zipfile.ZipFile(rdml, "w") as zf:
        zf.writestr("rdml_data.xml", xml)

    with caplog.at_level(logging.INFO, logger="qpcr_pipeline"):
        _, wells = parse_rdml(rdml)

    assert [(w["Control_Role"], w["Control_Role_Source"], w["Vendor_Task"]) for w in wells] == [
        ("ntc", "file", "ntc"),
        ("positive", "file", "pos"),
        ("sample", "file", "unkn"),
        ("sample", "file", "nac"),
        ("unknown", "none", None),
    ]
    assert any("nac" in m and "mapped to 'sample'" in m for m in caplog.messages)


def test_cli_control_role_overrides_and_conflict_warning(tmp_path, monkeypatch, caplog):
    xml = (
        '<?xml version="1.0" encoding="UTF-8"?>'
        '<rdml xmlns="http://www.rdml.org" version="1.2">'
        '<sample id="Water"/><sample id="PosCtrl"><type>ntc</type></sample>'
        '<thermalCyclingConditions id="P1"><step><temperature><temperature>60</temperature><duration>30</duration><measure>real time</measure></temperature></step></thermalCyclingConditions>'
        '<experiment id="E"><run id="R"><pcrFormat><rows>8</rows><columns>12</columns></pcrFormat>'
        '<react id="1"><sample id="Water"/><data><tar id="T1"/><adp><cyc>1</cyc><fluor>1</fluor></adp></data></react>'
        '<react id="2"><sample id="PosCtrl"/><data><tar id="T1"/><cq>18</cq><adp><cyc>1</cyc><fluor>1</fluor></adp></data></react>'
        '</run></experiment></rdml>'
    )
    rdml = tmp_path / "15-01-2026 - CliRoles.rdml"
    with zipfile.ZipFile(rdml, "w") as zf:
        zf.writestr("rdml_data.xml", xml)

    monkeypatch.setattr("sys.argv", [
        "qpcr-analyze", str(rdml), "--stage", "analyze",
        "--ntc-sample", " Water ", "--pc-sample", "PosCtrl",
    ])
    with caplog.at_level(logging.WARNING, logger="qpcr_pipeline"):
        cli.main()

    out_dir = cli.output_dir_for(rdml)
    df = pd.read_csv(out_dir / "csv" / "15-01-2026 - CliRoles.csv", keep_default_na=False)
    assert list(df["Control_Role"]) == ["ntc", "positive"]
    assert list(df["Control_Role_Source"]) == ["cli", "cli"]
    assert any("CLI control role override conflicts with file role" in m for m in caplog.messages)

    prov = json.loads((out_dir / "provenance.json").read_text(encoding="utf-8"))
    assert prov["run"]["args"]["ntc_sample"] == [" Water "]
    assert prov["run"]["args"]["pc_sample"] == ["PosCtrl"]
