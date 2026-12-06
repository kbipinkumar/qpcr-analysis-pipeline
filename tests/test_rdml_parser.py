"""Tests for RDML parser: QuantStudio 1.2 exports, CFX gradient, dye/Fluor, blank-canary & sentinels."""

import json
import logging
import zipfile

import numpy as np
import pytest
from pptx import Presentation

from qpcr_pipeline import cli
from qpcr_pipeline.errors import InputError
from qpcr_pipeline.rdml_parser import parse_rdml


def _write_rdml(path, xml_str: str):
    with zipfile.ZipFile(path, "w") as zf:
        zf.writestr("rdml_data.xml", xml_str.encode("utf-8"))
    return path


def test_rdml_v12_float_cycles_nan_cq_and_invalid_cyc(tmp_path):
    xml = (
        '<?xml version="1.0" encoding="UTF-8"?>'
        '<rdml xmlns="http://www.rdml.org" version="1.2">'
        '<dye id="SYBR"/>'
        '<target id="T1"><dyeId/></target>'
        '<thermalCyclingConditions id="QS_Proto">'
        '<lidTemperature>105.0</lidTemperature>'
        '<step><temperature><temperature>95.0</temperature><duration>10</duration></temperature></step>'
        '<step><temperature><temperature>60.0</temperature><duration>60</duration><measure>real time</measure></temperature></step>'
        '</thermalCyclingConditions>'
        '<experiment id="Exp1"><run id="Run1">'
        '<instrument>QS5</instrument>'
        '<cqDetectionMethod>Ct</cqDetectionMethod>'
        '<pcrFormat><rows>16</rows><columns>24</columns></pcrFormat>'
        '<react id="1"><sample id="S1"/><data><tar id="T1"/><cq>NaN</cq>'
        '<adp><cyc>1.0</cyc><fluor>0.1</fluor></adp>'
        '<adp><cyc>2.0</cyc><fluor>0.2</fluor></adp>'
        '</data></react>'
        '<react id="2"><sample id="S2"/><data><tar id="T1"/><cq>19.5</cq>'
        '<adp><cyc>1.0</cyc><fluor>0.1</fluor></adp>'
        '<adp><cyc>2.0</cyc><fluor>0.5</fluor></adp>'
        '</data></react>'
        '</run></experiment></rdml>'
    )
    rdml = _write_rdml(tmp_path / "15-01-2026 - V12.rdml", xml)
    meta, wells = parse_rdml(rdml)

    assert meta["rdml_version"] == "1.2"
    assert meta["experimenter_id"] is None
    assert meta["_sources"]["experimenter_id"] == "not_recorded"
    assert meta["read_step_temp_c"] == pytest.approx(60.0)
    assert meta["row_temp_map"] == {}
    assert meta["_sources"]["annealing_temp_c"] == "derived:thermalCyclingConditions"
    assert np.isnan(wells[0]["Cq"])
    assert wells[0]["Amplified"] is False
    assert wells[1]["Cq"] == pytest.approx(19.5)
    assert wells[0]["Annealing_Temp_C"] == pytest.approx(60.0)
    assert wells[0]["Fluor"] == "SYBR"
    assert list(wells[0]["cycs"]) == [1.0, 2.0]

    bad_rdml = _write_rdml(tmp_path / "bad_cyc.rdml", xml.replace("<cyc>1.0</cyc>", "<cyc>1.5</cyc>", 1))
    with pytest.raises(InputError, match="1.5"):
        parse_rdml(bad_rdml)


def test_rdml_non_gradient_multiple_realtime_temps_returns_nan(tmp_path, caplog):
    xml = (
        '<?xml version="1.0" encoding="UTF-8"?>'
        '<rdml xmlns="http://www.rdml.org" version="1.2">'
        '<thermalCyclingConditions id="MultiRT">'
        '<step><temperature><temperature>60.0</temperature><duration>30</duration><measure>real time</measure></temperature></step>'
        '<step><temperature><temperature>72.0</temperature><duration>30</duration><measure>real time</measure></temperature></step>'
        '</thermalCyclingConditions>'
        '<experiment id="E"><run id="R">'
        '<pcrFormat><rows>8</rows><columns>12</columns></pcrFormat>'
        '<react id="1"><sample id="S1"/><data><tar id="T1"/><cq>20.0</cq>'
        '<adp><cyc>1.0</cyc><fluor>0.2</fluor></adp></data></react>'
        '</run></experiment></rdml>'
    )
    rdml = _write_rdml(tmp_path / "15-01-2026 - MultiRT.rdml", xml)
    with caplog.at_level(logging.WARNING, logger="qpcr_pipeline"):
        meta, wells = parse_rdml(rdml)
    assert meta["read_step_temp_c"] is None
    assert np.isnan(wells[0]["Annealing_Temp_C"])
    assert meta["_sources"]["annealing_temp_c"] == "not_recorded"
    assert any("Multiple real-time measurement temperatures" in m for m in caplog.messages)


def test_rdml_cfx_gradient_two_runs_and_md_override(tmp_path, monkeypatch):
    # Mirror CFX structure: 8-row plate, two <run> elements (only first has adp/mdp),
    # gradient in step 1 + real-time measure in step 2 at 72 C.
    xml = (
        '<?xml version="1.0" encoding="UTF-8"?>'
        '<rdml xmlns="http://www.rdml.org" version="1.1">'
        '<dye id="SYBR"/>'
        '<target id="T1"><dyeId/></target>'
        '<experimenter id="admin"/>'
        '<thermalCyclingConditions id="CFX_Grad">'
        '<lidTemperature>105</lidTemperature>'
        '<step><gradient><highTemperature>65</highTemperature><lowTemperature>51</lowTemperature><duration>30</duration></gradient></step>'
        '<step><temperature><temperature>72</temperature><duration>30</duration><measure>real time</measure></temperature></step>'
        '</thermalCyclingConditions>'
        '<experiment id="CFXExp">'
        '<run id="Run1">'
        '<pcrFormat><rows>8</rows><columns>12</columns></pcrFormat>'
        '<react id="1"><sample id="S1"/><data><tar id="T1"/><cq>20.0</cq>'
        '<adp><cyc>1</cyc><fluor>100</fluor></adp><mdp><tmp>80</tmp><fluor>500</fluor></mdp></data></react>'
        '<react id="13"><sample id="S2"/><data><tar id="T1"/><cq>21.0</cq>'
        '<adp><cyc>1</cyc><fluor>100</fluor></adp><mdp><tmp>80</tmp><fluor>500</fluor></mdp></data></react>'
        '</run>'
        '<run id="Run2"><pcrFormat><rows>8</rows><columns>12</columns></pcrFormat></run>'
        '</experiment></rdml>'
    )
    rdml = _write_rdml(tmp_path / "15-01-2026 - CFX Grad.rdml", xml)

    # Without .md: 8 rows -> step = (65 - 51) / 7 = 2.0 C/row -> A=65.0, B=63.0
    meta, wells = parse_rdml(rdml)
    assert meta["read_step_temp_c"] == pytest.approx(72.0)
    assert meta["row_temp_map"] == {"A": 65.0, "B": 63.0}
    assert meta["_sources"]["annealing_temp_c"] == "assumed"
    assert wells[0]["Annealing_Temp_C"] == pytest.approx(65.0)
    assert wells[1]["Annealing_Temp_C"] == pytest.approx(63.0)

    # End-to-end CLI: provenance assumptions includes annealing_temp_c, report includes note + read_step_temp_c
    monkeypatch.setattr("sys.argv", ["qpcr-analyze", str(rdml), "--stage", "reports"])
    cli.main()
    out_dir = tmp_path / "15-01-2026 - CFX Grad_rdml"
    prov = json.loads((out_dir / "provenance.json").read_text(encoding="utf-8"))
    assert "annealing_temp_c" in prov["assumptions"]
    md_text = (out_dir / "markdown" / "15-01-2026 - CFX Grad.md").read_text(encoding="utf-8")
    assert "linear gradient across rows, orientation unverified" in md_text
    assert "Read Step Temp" in md_text

    # With .md temperatures: design_doc source
    meta_md, _ = parse_rdml(rdml, md_temps=[62, 58])
    assert meta_md["row_temp_map"] == {"A": 62.0, "B": 58.0}
    assert meta_md["_sources"]["annealing_temp_c"] == "design_doc"


def test_rdml_no_dye_pptx_shows_na(tmp_path, monkeypatch):
    xml = (
        '<?xml version="1.0" encoding="UTF-8"?>'
        '<rdml xmlns="http://www.rdml.org" version="1.2">'
        '<thermalCyclingConditions id="P1">'
        '<step><temperature><temperature>60</temperature><duration>30</duration><measure>real time</measure></temperature></step>'
        '</thermalCyclingConditions>'
        '<experiment id="E"><run id="R">'
        '<pcrFormat><rows>8</rows><columns>12</columns></pcrFormat>'
        '<react id="1"><sample id="S1"/><data><tar id="T1"/><cq>20.0</cq>'
        '<adp><cyc>1</cyc><fluor>100</fluor></adp><adp><cyc>2</cyc><fluor>200</fluor></adp>'
        '<mdp><tmp>75</tmp><fluor>500</fluor></mdp><mdp><tmp>82</tmp><fluor>100</fluor></mdp>'
        '</data></react></run></experiment></rdml>'
    )
    rdml = _write_rdml(tmp_path / "15-01-2026 - NoDye.rdml", xml)
    _, wells = parse_rdml(rdml)
    assert wells[0]["Fluor"] is None

    monkeypatch.setattr("sys.argv", ["qpcr-analyze", str(rdml), "--stage", "pptx"])
    cli.main()
    prs = Presentation(str(tmp_path / "15-01-2026 - NoDye_rdml" / "pptx" / "15-01-2026 - NoDye.pptx"))
    table_texts = []
    for slide in prs.slides:
        for sh in slide.shapes:
            if sh.has_table:
                for row in sh.table.rows:
                    table_texts.append([c.text for c in row.cells])
    assert any("n/a" in row and "S1" in row for row in table_texts)
    assert not any("FAM" in row for row in table_texts)


def test_rdml_blank_canary_and_sentinel_propagation(tmp_path):
    blank_xml = (
        '<?xml version="1.0" encoding="UTF-8"?>'
        '<rdml xmlns="http://www.rdml.org">'
        '<experiment><run>'
        '<pcrFormat><rows>8</rows><columns>12</columns></pcrFormat>'
        '<react id="1"><sample id="S1"/><data><tar id="T1"/>'
        '<adp><cyc>1</cyc><fluor>100</fluor></adp></data></react>'
        '</run></experiment></rdml>'
    )
    blank_rdml = _write_rdml(tmp_path / "15-01-2026 - BlankRDML.rdml", blank_xml)
    meta_b, wells_b = parse_rdml(blank_rdml)
    for k in ("rdml_version", "date_made", "date_updated", "experimenter_id", "lab_name",
              "thermal_protocol", "lid_temp_c", "gradient_range", "read_step_temp_c",
              "experiment_id", "run_id", "instrument", "software", "bg_method", "cq_method"):
        assert meta_b[k] is None
        assert meta_b["_sources"][k] == "not_recorded"
    assert np.isnan(wells_b[0]["Annealing_Temp_C"])

    sent_xml = (
        '<?xml version="1.0" encoding="UTF-8"?>'
        '<rdml xmlns="http://www.rdml.org" version="1.9">'
        '<dateMade>2026-03-01T00:00:00</dateMade>'
        '<dateUpdated>2026-03-01T01:00:00</dateUpdated>'
        '<experimenter id="SENTINEL-OP"><labName>SENTINEL-LAB</labName></experimenter>'
        '<thermalCyclingConditions id="SENTINEL-PROTO">'
        '<lidTemperature>99</lidTemperature>'
        '<step><temperature><temperature>61.5</temperature><duration>30</duration><measure>real time</measure></temperature></step>'
        '</thermalCyclingConditions>'
        '<experiment id="SENTINEL-EXP"><run id="SENTINEL-RUN">'
        '<instrument>SENTINEL-INST</instrument>'
        '<dataCollectionSoftware><name>SENTINEL-SW</name><version>1.0</version></dataCollectionSoftware>'
        '<backgroundDeterminationMethod>SENTINEL-BG</backgroundDeterminationMethod>'
        '<cqDetectionMethod>SENTINEL-CQ</cqDetectionMethod>'
        '<pcrFormat><rows>8</rows><columns>12</columns></pcrFormat>'
        '<react id="1"><sample id="S1"/><data><tar id="T1"/><cq>20</cq>'
        '<adp><cyc>1</cyc><fluor>100</fluor></adp></data></react>'
        '</run></experiment></rdml>'
    )
    sent_rdml = _write_rdml(tmp_path / "15-01-2026 - SentinelRDML.rdml", sent_xml)
    meta_s, _ = parse_rdml(sent_rdml)
    assert meta_s["rdml_version"] == "1.9"
    assert meta_s["experimenter_id"] == "SENTINEL-OP"
    assert meta_s["lab_name"] == "SENTINEL-LAB"
    assert meta_s["thermal_protocol"] == "SENTINEL-PROTO"
    assert meta_s["lid_temp_c"] == "99"
    assert meta_s["read_step_temp_c"] == pytest.approx(61.5)
    assert meta_s["experiment_id"] == "SENTINEL-EXP"
    assert meta_s["run_id"] == "SENTINEL-RUN"
    assert meta_s["instrument"] == "SENTINEL-INST"
    assert meta_s["software"] == "SENTINEL-SW 1.0"
    assert meta_s["bg_method"] == "SENTINEL-BG"
    assert meta_s["cq_method"] == "SENTINEL-CQ"
