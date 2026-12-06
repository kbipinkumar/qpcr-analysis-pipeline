"""Guard tests: minimal blank EDS v1/v2 archives must not invent metadata or data."""

import json
import logging
import zipfile

import numpy as np

from qpcr_pipeline.eds_parser import parse_eds

FORBIDDEN_VALUES = ("COMPLETE", "105", 62.0, "QuantStudio", "Appletini")


def _assert_no_forbidden(obj):
    if isinstance(obj, dict):
        for v in obj.values():
            _assert_no_forbidden(v)
    elif isinstance(obj, (list, tuple)):
        for v in obj:
            _assert_no_forbidden(v)
    elif isinstance(obj, str):
        for bad in FORBIDDEN_VALUES:
            if isinstance(bad, str):
                assert bad not in obj, f"Fabricated string {bad!r} found in {obj!r}"
    elif isinstance(obj, (int, float)) and not isinstance(obj, bool):
        assert obj != 62.0, "Fabricated annealing temp 62.0 found"


def test_blank_eds_v1_canary(tmp_path, caplog):
    eds = tmp_path / "10-01-2026 - Blank V1.eds"
    flags = [3] * 20 + [4] * 10
    exp_xml = '<?xml version="1.0" encoding="UTF-8"?><Experiment/>'
    plate_xml = (
        '<?xml version="1.0" encoding="UTF-8"?>'
        '<Plate><Rows>8</Rows><Columns>12</Columns>'
        '<FeatureMap><Feature><Id>sample</Id></Feature>'
        '<FeatureValue><Index>0</Index><FeatureItem><Sample><Name>S1</Name></Sample></FeatureItem></FeatureValue></FeatureMap>'
        '<FeatureMap><Feature><Id>detector-task</Id></Feature>'
        '<FeatureValue><Index>0</Index><FeatureItem><DetectorTaskList><DetectorTask>'
        '<Detector><Name>T1</Name><Reporter>SYBR</Reporter></Detector>'
        '</DetectorTask></DetectorTaskList></FeatureItem></FeatureValue></FeatureMap>'
        '</Plate>'
    )
    mc_xml = (
        '<?xml version="1.0" encoding="UTF-8"?>'
        f'<MulticomponentData><TCStageFlags>{json.dumps(flags)}</TCStageFlags>'
        '<DyeData WellIndex="0"><DyeList>[SYBR]</DyeList></DyeData>'
        f'<SignalData WellIndex="0"><ChannelData>{json.dumps([100.0] * 30)}</ChannelData></SignalData>'
        '</MulticomponentData>'
    )
    with zipfile.ZipFile(eds, "w") as zf:
        zf.writestr("apldbio/sds/experiment.xml", exp_xml)
        zf.writestr("apldbio/sds/plate_setup.xml", plate_xml)
        zf.writestr("apldbio/sds/multicomponentdata.xml", mc_xml)

    with caplog.at_level(logging.WARNING, logger="qpcr_pipeline"):
        meta, wells = parse_eds(eds)

    for key in (
        "eds_spec_version", "experiment_id", "run_id", "experimenter_id",
        "instrument", "date_made", "date_updated", "software",
        "thermal_protocol", "lid_temp_c", "sample_volume",
        "passive_reference",
    ):
        assert meta[key] is None, f"Expected meta[{key!r}] to be None"
        assert meta["_sources"][key] == "not_recorded"
    for key in ("instrument_serial", "firmware"):
        assert meta[key] is None
        assert meta["_sources"][key] == "not_parsed"

    assert any("tcprotocol.xml" in m for m in caplog.messages)
    assert any("SampleTemperatures" in m for m in caplog.messages)
    assert any("without ROX dye" in m for m in caplog.messages)

    assert len(wells) == 1
    w = wells[0]
    assert np.isnan(w["Annealing_Temp_C"])
    assert len(w["tmps"]) == 0 and len(w["dflt"]) == 0
    assert np.isnan(w["Tm_C"])
    assert w["ROX_Normalised"] is False
    _assert_no_forbidden(meta)
    _assert_no_forbidden([{k: v for k, v in w.items() if k not in ("cycs", "fls", "tmps", "dflt")}])


def test_blank_eds_v2_canary(tmp_path, caplog):
    eds = tmp_path / "10-01-2026 - Blank V2.eds"
    with zipfile.ZipFile(eds, "w") as zf:
        zf.writestr("summary.json", json.dumps({}))
        zf.writestr("setup/plate_setup.json", json.dumps({"rows": 8, "columns": 12, "wells": []}))
        zf.writestr("primary/analysis_result.json", json.dumps({
            "wellResults": [{
                "wellIndex": 0,
                "reactionResults": [{
                    "targetName": "T1",
                    "amplificationResult": {"cq": -1.0, "deltaRn": [0.01] * 20},
                    "meltResult": {},
                }],
            }]
        }))

    with caplog.at_level(logging.WARNING, logger="qpcr_pipeline"):
        meta, wells = parse_eds(eds)

    for key in (
        "eds_spec_version", "experiment_id", "run_id", "instrument",
        "date_made", "date_updated", "thermal_protocol", "lid_temp_c",
        "sample_volume", "passive_reference",
    ):
        assert meta[key] is None, f"Expected meta[{key!r}] to be None"
        assert meta["_sources"][key] == "not_recorded"
    for key in ("experimenter_id", "software", "bg_method", "instrument_serial", "firmware"):
        assert meta[key] is None, f"Expected meta[{key!r}] to be None"
        assert meta["_sources"][key] == "not_parsed"

    assert any("unverified against a real file" in m for m in caplog.messages)
    assert any("unverified against a real file" in w for w in meta["warnings"])
    assert len(wells) == 1
    w = wells[0]
    assert np.isnan(w["Annealing_Temp_C"])
    assert len(w["tmps"]) == 0 and len(w["dflt"]) == 0
    assert np.isnan(w["Tm_C"])
    _assert_no_forbidden(meta)
    _assert_no_forbidden([{k: v for k, v in w.items() if k not in ("cycs", "fls", "tmps", "dflt")}])
