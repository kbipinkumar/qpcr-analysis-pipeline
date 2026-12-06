"""Guard tests: sentinel metadata values must propagate verbatim from EDS to metadata.json."""

import json
import zipfile

from qpcr_pipeline import cli
from qpcr_pipeline.eds_parser import parse_eds


def test_eds_v1_sentinel_propagation(tmp_path, monkeypatch):
    eds = tmp_path / "10-01-2026 - Sentinel V1.eds"
    manifest = (
        "Manifest-Version: 1.0\n"
        "Implementation-Title: SENTINEL-SW\n"
        "Implementation-Version: 9.9\n"
        "Specification-Version: 1.99\n"
    )
    exp_xml = (
        '<?xml version="1.0" encoding="UTF-8"?>'
        '<Experiment><Name>SENTINEL-EXP</Name><RunState>SENTINEL-STATE</RunState>'
        '<Operator>SENTINEL-OP</Operator><InstrumentTypeId>SENTINEL-INSTRUMENT</InstrumentTypeId>'
        '<RunStartTime>1700000000000</RunStartTime><RunEndTime>1700003600000</RunEndTime></Experiment>'
    )
    plate_xml = (
        '<?xml version="1.0" encoding="UTF-8"?>'
        '<Plate><Rows>8</Rows><Columns>12</Columns>'
        '<PlateKind><Name>SENTINEL-PLATE</Name></PlateKind>'
        '<PassiveReferenceDye>SENTINEL-ROX</PassiveReferenceDye>'
        '<FeatureMap><Feature><Id>sample</Id></Feature>'
        '<FeatureValue><Index>0</Index><FeatureItem><Sample><Name>S1</Name></Sample></FeatureItem></FeatureValue></FeatureMap>'
        '<FeatureMap><Feature><Id>detector-task</Id></Feature>'
        '<FeatureValue><Index>0</Index><FeatureItem><DetectorTaskList><DetectorTask>'
        '<Detector><Name>T1</Name><Reporter>SYBR</Reporter></Detector>'
        '</DetectorTask></DetectorTaskList></FeatureItem></FeatureValue></FeatureMap>'
        '</Plate>'
    )
    tc_xml = (
        '<?xml version="1.0" encoding="UTF-8"?>'
        '<TCProtocol><ProtocolName>SENTINEL-PROTO</ProtocolName><UserName>TC-OP</UserName>'
        '<CoverTemperature>99</CoverTemperature><SampleVolume>25</SampleVolume>'
        '<TCStage><StageFlag>HOLD</StageFlag><NumOfRepetitions>1</NumOfRepetitions></TCStage>'
        '<TCStage><StageFlag>CYCLING</StageFlag><NumOfRepetitions>40</NumOfRepetitions>'
        '<TCStep><CollectionFlag>1</CollectionFlag><Temperature>61.5</Temperature></TCStep>'
        '</TCStage></TCProtocol>'
    )
    flags = [3] * 40
    mc_xml = (
        '<?xml version="1.0" encoding="UTF-8"?>'
        f'<MulticomponentData><TCStageFlags>{json.dumps(flags)}</TCStageFlags>'
        '<DyeData WellIndex="0"><DyeList>[ROX, SYBR]</DyeList></DyeData>'
        f'<SignalData WellIndex="0"><ChannelData>{json.dumps([1000.0] * 40)}</ChannelData>'
        f'<ChannelData>{json.dumps([200.0] * 40)}</ChannelData></SignalData>'
        '</MulticomponentData>'
    )
    with zipfile.ZipFile(eds, "w") as zf:
        zf.writestr("apldbio/sds/Manifest.mf", manifest)
        zf.writestr("apldbio/sds/experiment.xml", exp_xml)
        zf.writestr("apldbio/sds/plate_setup.xml", plate_xml)
        zf.writestr("apldbio/sds/tcprotocol.xml", tc_xml)
        zf.writestr("apldbio/sds/multicomponentdata.xml", mc_xml)

    meta, _ = parse_eds(eds)
    assert meta["experiment_id"] == "SENTINEL-EXP"
    assert meta["run_id"] == "SENTINEL-STATE"
    assert meta["experimenter_id"] == "SENTINEL-OP"
    assert meta["instrument"] == "SENTINEL-INSTRUMENT"
    assert meta["software"] == "SENTINEL-SW 9.9"
    assert meta["eds_spec_version"] == "1.99"
    assert meta["plate_format"] == "SENTINEL-PLATE"
    assert meta["lid_temp_c"] == "99"
    assert meta["sample_volume"] == "25"
    assert meta["passive_reference"] == "SENTINEL-ROX"
    assert "SENTINEL-PROTO: HOLD x1 | CYCLING x40" == meta["thermal_protocol"]
    assert meta["_sources"]["instrument"].startswith("file:apldbio/sds/experiment.xml#")
    assert meta["_sources"]["lid_temp_c"].startswith("file:apldbio/sds/tcprotocol.xml#")

    monkeypatch.setattr("sys.argv", ["qpcr-analyze", str(eds), "--stage", "analyze"])
    cli.main()
    meta_json = json.loads(
        (tmp_path / "10-01-2026 - Sentinel V1" / "csv" / "10-01-2026 - Sentinel V1_metadata.json").read_text(encoding="utf-8")
    )
    assert meta_json["instrument"] == "SENTINEL-INSTRUMENT"
    assert meta_json["lid_temp_c"] == "99"
    assert meta_json["sample_volume"] == "25"
    assert meta_json["passive_reference"] == "SENTINEL-ROX"


def test_eds_v2_sentinel_propagation(tmp_path, monkeypatch):
    # synthetic, structure per documentation, unverified
    eds = tmp_path / "10-01-2026 - Sentinel V2.eds"
    summary = {
        "experimentName": "SENTINEL-EXP",
        "runStatus": "SENTINEL-STATE",
        "instrumentType": "SENTINEL-INSTRUMENT",
        "blockType": "96-well",
    }
    run_sum = {"startTime": "2026-02-01T00:00:00Z", "endTime": "2026-02-01T01:00:00Z"}
    run_method = {
        "sampleVolume": "25",
        "coverTemperature": "99",
        "stages": [{"SENTINEL-STAGE": 1}],
    }
    plate = {
        "passiveReference": "SENTINEL-ROX",
        "wells": [{"index": 0, "sampleName": "S1"}],
    }
    analysis = {
        "wellResults": [{
            "wellIndex": 0,
            "reactionResults": [{
                "targetName": "T1",
                "amplificationResult": {"cq": 20.0, "deltaRn": [0.1 * c for c in range(1, 41)]},
                "meltResult": {},
            }],
        }],
    }
    with zipfile.ZipFile(eds, "w") as zf:
        zf.writestr("summary.json", json.dumps(summary))
        zf.writestr("run/run_summary.json", json.dumps(run_sum))
        zf.writestr("setup/run_method.json", json.dumps(run_method))
        zf.writestr("setup/plate_setup.json", json.dumps(plate))
        zf.writestr("primary/analysis_result.json", json.dumps(analysis))

    meta, _ = parse_eds(eds)
    assert meta["eds_spec_version"] is None
    assert meta["experiment_id"] == "SENTINEL-EXP"
    assert meta["run_id"] == "SENTINEL-STATE"
    assert meta["instrument"] == "SENTINEL-INSTRUMENT (96-well)"
    assert meta["date_made"] == "2026-02-01T00:00:00Z"
    assert meta["date_updated"] == "2026-02-01T01:00:00Z"
    assert meta["lid_temp_c"] == "99"
    assert meta["sample_volume"] == "25"
    assert meta["passive_reference"] == "SENTINEL-ROX"
    assert "SENTINEL-STAGE" in meta["thermal_protocol"]
    assert meta["_sources"]["instrument"].startswith("file:summary.json#")
    assert meta["_sources"]["lid_temp_c"] == "file:setup/run_method.json#coverTemperature"
    assert meta["_sources"]["sample_volume"] == "file:setup/run_method.json#sampleVolume"
    assert meta["_sources"]["passive_reference"] == "file:setup/plate_setup.json#passiveReference"
    assert meta["_sources"]["instrument_serial"] == "not_parsed"
    assert meta["_sources"]["firmware"] == "not_parsed"

    monkeypatch.setattr("sys.argv", ["qpcr-analyze", str(eds), "--stage", "analyze"])
    cli.main()
    meta_json = json.loads(
        (tmp_path / "10-01-2026 - Sentinel V2" / "csv" / "10-01-2026 - Sentinel V2_metadata.json").read_text(encoding="utf-8")
    )
    assert meta_json["lid_temp_c"] == "99"
    assert meta_json["sample_volume"] == "25"
    assert meta_json["passive_reference"] == "SENTINEL-ROX"
