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
    assert [(w["Task"], w["Sample_Type"], w["Control_Role"], w["Control_Role_Source"], w["Control_Role_Basis"], w["Vendor_Task"]) for w in wells] == [
        ("NTC", None, "ntc", "file", "task", "NTC"),
        ("POSITIVE_CONTROL", None, "positive", "file", "task", "POSITIVE_CONTROL"),
        ("STANDARD", None, "standard", "file", "task", "STANDARD"),
        (None, "NTC", "ntc", "file", "sample_type", "NTC"),
        (None, None, "unknown", "none", "none", None),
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
    assert [(w["Task"], w["Sample_Type"], w["Control_Role"], w["Control_Role_Source"], w["Control_Role_Basis"], w["Vendor_Task"]) for w in wells] == [
        ("NTC", None, "ntc", "file", "task", "NTC"),
        ("POSITIVE_CONTROL", None, "positive", "file", "task", "POSITIVE_CONTROL"),
        ("UNKNOWN", None, "sample", "file", "task", "UNKNOWN"),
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

    assert [(w["Task"], w["Sample_Type"], w["Control_Role"], w["Control_Role_Source"], w["Control_Role_Basis"], w["Vendor_Task"]) for w in wells] == [
        (None, "ntc", "ntc", "file", "sample_type", "ntc"),
        (None, "pos", "positive", "file", "sample_type", "pos"),
        (None, "unkn", "sample", "file", "sample_type", "unkn"),
        (None, "nac", "sample", "file", "sample_type", "nac"),
        (None, None, "unknown", "none", "none", None),
    ]
    assert any("nac" in m and "Sample_Type" in m for m in caplog.messages)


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
    assert list(df["Control_Role_Basis"]) == ["cli", "cli"]
    assert list(df["Task"]) == ["", ""]
    assert list(df["Sample_Type"]) == ["", "ntc"]
    assert any("CLI control role override conflicts with file role" in m for m in caplog.messages)

    prov = json.loads((out_dir / "provenance.json").read_text(encoding="utf-8"))
    assert prov["run"]["args"]["ntc_sample"] == [" Water "]
    assert prov["run"]["args"]["pc_sample"] == ["PosCtrl"]


def test_v2_task_fallback_conflicts_duplicates_and_sentinels(tmp_path, monkeypatch, caplog):
    eds = tmp_path / "10-01-2026 - V2RawFields.eds"
    with zipfile.ZipFile(eds, "w") as zf:
        zf.writestr("summary.json", json.dumps({"name": "R", "blockType": "BLOCK_96W"}))
        zf.writestr("setup/plate_setup.json", json.dumps({
            "blockType": "BLOCK_96W",
            "samples": [
                {"name": "DupS", "type": "NTC"},
                {"name": "DupS", "type": "POSITIVE_CONTROL"},
                {"name": "ConflictS", "type": "POSITIVE_CONTROL"},
                {"name": "SentTypeS", "type": "SENTINEL_TYPE"},
            ],
            "wells": [
                {"index": 0, "sampleName": "DupS"},
                {"index": 1, "sampleName": "ConflictS"},
                {"index": 2, "sampleName": "FallbackTA", "targetAssignments": [{"targetName": "T1", "task": "SENTINEL_TASK"}]},
                {"index": 3, "sampleName": "SentTypeS"},
            ],
        }))
        zf.writestr("primary/analysis_result.json", json.dumps({
            "wellResults": [
                {"wellIndex": 0, "reactionResults": [{"targetName": "T1", "amplificationResult": {"cq": 22.0, "deltaRn": [0.1] * 10}, "meltResult": {}}]},
                {"wellIndex": 1, "reactionResults": [{"targetName": "T1", "task": "NTC", "amplificationResult": {"cq": -1.0, "deltaRn": [0.01] * 10}, "meltResult": {}}]},
                {"wellIndex": 2, "reactionResults": [{"targetName": "T1", "amplificationResult": {"cq": 20.0, "deltaRn": [0.1] * 10}, "meltResult": {}}]},
                {"wellIndex": 3, "reactionResults": [{"targetName": "T1", "amplificationResult": {"cq": 21.0, "deltaRn": [0.1] * 10}, "meltResult": {}}]},
            ]
        }))

    with caplog.at_level(logging.INFO, logger="qpcr_pipeline"):
        _, wells = parse_eds(eds)

    # 0: duplicate sample name -> Sample_Type None, role unknown
    assert (wells[0]["Task"], wells[0]["Sample_Type"], wells[0]["Control_Role"], wells[0]["Control_Role_Basis"]) == (None, None, "unknown", "none")
    # 1: Task=NTC vs Sample_Type=POSITIVE_CONTROL -> Task wins + warning
    assert (wells[1]["Task"], wells[1]["Sample_Type"], wells[1]["Control_Role"], wells[1]["Control_Role_Basis"]) == ("NTC", "POSITIVE_CONTROL", "ntc", "task")
    # 2: targetAssignments fallback -> SENTINEL_TASK verbatim, role sample
    assert (wells[2]["Task"], wells[2]["Sample_Type"], wells[2]["Control_Role"], wells[2]["Control_Role_Basis"], wells[2]["Vendor_Task"]) == ("SENTINEL_TASK", None, "sample", "task", "SENTINEL_TASK")
    # 3: Sample_Type -> SENTINEL_TYPE verbatim, role sample
    assert (wells[3]["Task"], wells[3]["Sample_Type"], wells[3]["Control_Role"], wells[3]["Control_Role_Basis"], wells[3]["Vendor_Task"]) == (None, "SENTINEL_TYPE", "sample", "sample_type", "SENTINEL_TYPE")

    assert any("Duplicate sample names" in m for m in caplog.messages)
    assert any("Task and Sample_Type map to different non-sample roles" in m for m in caplog.messages)
    assert any("SENTINEL_TASK" in m and "Task" in m for m in caplog.messages)
    assert any("SENTINEL_TYPE" in m and "Sample_Type" in m for m in caplog.messages)

    monkeypatch.setattr("sys.argv", ["qpcr-analyze", str(eds), "--stage", "analyze", "--ntc-sample", "SentTypeS"])
    cli.main()
    df = pd.read_csv(cli.output_dir_for(eds) / "csv" / "10-01-2026 - V2RawFields.csv", keep_default_na=False)
    assert list(df["Task"]) == ["", "NTC", "SENTINEL_TASK", ""]
    assert list(df["Sample_Type"]) == ["", "POSITIVE_CONTROL", "", "SENTINEL_TYPE"]
    assert list(df["Control_Role"]) == ["unknown", "ntc", "sample", "ntc"]
    assert list(df["Control_Role_Basis"]) == ["none", "task", "task", "cli"]


def test_v1_vendor_only_raw_task_and_none_sample_type(tmp_path):
    eds = tmp_path / "10-01-2026 - V1VendorRoles.eds"
    exp_xml = '<?xml version="1.0" encoding="UTF-8"?><Experiment><Name>V1V</Name><FinalAnalysisCompleted>true</FinalAnalysisCompleted></Experiment>'
    plate_xml = '<?xml version="1.0" encoding="UTF-8"?><Plate><Rows>8</Rows><Columns>12</Columns></Plate>'
    txt = "Session\t\nWell\tSample Name\tDetector\tTask\tCt\n1\tS0\tT1\tSENTINEL_TASK\t20.5\n2\tS1\tT1\t\tUndetermined\n"
    with zipfile.ZipFile(eds, "w") as zf:
        zf.writestr("apldbio/sds/experiment.xml", exp_xml)
        zf.writestr("apldbio/sds/plate_setup.xml", plate_xml)
        zf.writestr("apldbio/sds/analysis_result.txt", txt)

    _, wells = parse_eds(eds)
    assert [(w["Task"], w["Sample_Type"], w["Control_Role"], w["Control_Role_Basis"], w["Vendor_Task"]) for w in wells] == [
        ("SENTINEL_TASK", None, "sample", "task", "SENTINEL_TASK"),
        (None, None, "unknown", "none", None),
    ]


def test_sources_and_provenance_task_sample_type_counts(tmp_path, monkeypatch):
    eds = tmp_path / "10-01-2026 - ProvCounts.eds"
    with zipfile.ZipFile(eds, "w") as zf:
        zf.writestr("summary.json", json.dumps({"name": "R", "blockType": "BLOCK_96W"}))
        zf.writestr("setup/plate_setup.json", json.dumps({
            "blockType": "BLOCK_96W",
            "samples": [{"name": "S1", "type": "NTC"}],
            "wells": [
                {"index": 0, "sampleName": "S1"},
                {"index": 1, "sampleName": "S2", "targetAssignments": [{"targetName": "T1", "task": "POSITIVE_CONTROL"}]},
            ],
        }))
        zf.writestr("primary/analysis_result.json", json.dumps({
            "wellResults": [
                {"wellIndex": 0, "reactionResults": [{"targetName": "T1", "amplificationResult": {"cq": -1.0, "deltaRn": [0.01] * 10}, "meltResult": {}}]},
                {"wellIndex": 1, "reactionResults": [{"targetName": "T1", "amplificationResult": {"cq": 18.0, "deltaRn": [0.1] * 10}, "meltResult": {}}]},
            ]
        }))

    meta_v2, _ = parse_eds(eds)
    assert meta_v2["_sources"]["task"] == "file:setup/plate_setup.json#wells[].targetAssignments[].task"
    assert meta_v2["_sources"]["sample_type"] == "file:setup/plate_setup.json#samples[].type"

    monkeypatch.setattr("sys.argv", ["qpcr-analyze", str(eds), "--stage", "analyze"])
    cli.main()
    prov = json.loads((cli.output_dir_for(eds) / "provenance.json").read_text(encoding="utf-8"))
    assert prov["schema_version"] == 8
    assert prov["derived"]["task_values"] == {"<none>": 1, "POSITIVE_CONTROL": 1}
    assert prov["derived"]["sample_type_values"] == {"<none>": 1, "NTC": 1}


def test_pptx_per_well_content_column_uses_task_sample_type_or_na(tmp_path, monkeypatch):
    from pptx import Presentation

    eds = tmp_path / "10-01-2026 - PptxContent.eds"
    with zipfile.ZipFile(eds, "w") as zf:
        zf.writestr("summary.json", json.dumps({"name": "R", "blockType": "BLOCK_96W"}))
        zf.writestr("setup/plate_setup.json", json.dumps({
            "blockType": "BLOCK_96W",
            "samples": [{"name": "S_POS", "type": "POSITIVE_CONTROL"}],
            "wells": [
                {"index": 0, "sampleName": "S_NTC"},
                {"index": 1, "sampleName": "S_POS"},
                {"index": 2, "sampleName": "S_NONE"},
            ],
        }))
        zf.writestr("primary/analysis_result.json", json.dumps({
            "wellResults": [
                {"wellIndex": 0, "reactionResults": [{"targetName": "T1", "task": "NTC", "amplificationResult": {"cq": -1.0, "deltaRn": [0.01] * 10}, "meltResult": {"derivativeRnTemperatures": [60.0, 80.0, 95.0], "derivativeRn": [0.0, 1.0, 0.0]}}]},
                {"wellIndex": 1, "reactionResults": [{"targetName": "T1", "amplificationResult": {"cq": 18.0, "deltaRn": [0.1] * 10}, "meltResult": {"derivativeRnTemperatures": [60.0, 80.0, 95.0], "derivativeRn": [0.0, 5.0, 0.0]}}]},
                {"wellIndex": 2, "reactionResults": [{"targetName": "T1", "amplificationResult": {"cq": 22.0, "deltaRn": [0.1] * 10}, "meltResult": {"derivativeRnTemperatures": [60.0, 80.0, 95.0], "derivativeRn": [0.0, 4.0, 0.0]}}]},
            ]
        }))

    monkeypatch.setattr("sys.argv", ["qpcr-analyze", str(eds), "--stage", "pptx"])
    cli.main()
    prs = Presentation(str(cli.output_dir_for(eds) / "pptx" / "10-01-2026 - PptxContent.pptx"))
    # Find the per-well table slide (contains "Content" column header)
    tbl = next(
        sh.table
        for sl in prs.slides
        for sh in sl.shapes
        if sh.has_table and "Content" in [sh.table.cell(0, j).text for j in range(len(sh.table.columns))]
    )
    headers = [tbl.cell(0, j).text for j in range(len(tbl.columns))]
    c_idx = headers.index("Content")
    s_idx = headers.index("Sample")
    by_sample = {tbl.cell(i, s_idx).text: tbl.cell(i, c_idx).text for i in range(1, len(tbl.rows))}
    assert by_sample == {"S_NTC": "NTC", "S_POS": "POSITIVE_CONTROL", "S_NONE": "n/a"}


def test_qc_metrics_excludes_standard_roles_when_requested():
    import pandas as pd
    from qpcr_pipeline.control_roles import ROLE_STANDARD, map_control_role
    from qpcr_pipeline.qc_metrics import build_summary_and_qc

    assert map_control_role(None, "std", is_rdml=True)[0] == ROLE_STANDARD
    df = pd.DataFrame([
        {"Well": "A1", "Oligo_Combination": "O1", "Annealing_Temp_C": 60.0, "Template": "STD1", "Control_Role": ROLE_STANDARD, "Amplified": True, "Cq": 20.0, "Cq_Adj": 20.0, "Tm_C": 80.0, "Melt_Peak_dFdT": 5.0, "Max_RFU": 1000.0},
        {"Well": "A2", "Oligo_Combination": "O1", "Annealing_Temp_C": 60.0, "Template": "S1", "Control_Role": "sample", "Amplified": True, "Cq": 25.0, "Cq_Adj": 25.0, "Tm_C": 80.0, "Melt_Peak_dFdT": 5.0, "Max_RFU": 1000.0},
    ])
    summary_all, _ = build_summary_and_qc(df, n_cycles=40, exclude_standard_roles=False)
    assert set(summary_all["Template"]) == {"STD1", "S1"}
    summary_excl, _ = build_summary_and_qc(df, n_cycles=40, exclude_standard_roles=True)
    assert set(summary_excl["Template"]) == {"S1"}
