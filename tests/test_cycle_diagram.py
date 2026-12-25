"""Tests for normalized protocol model and schematic PCR cycle diagram (--cycle-diagram)."""

import json
import zipfile

import pytest
from pptx import Presentation

from qpcr_pipeline import cli
from qpcr_pipeline.cycle_diagram import plot_cycle_diagram
from qpcr_pipeline.protocol_model import extract_protocol_model
from tests.conftest import write_synthetic_eds_v1_mc


def test_extract_protocol_model_v2_rdml_and_v1(tmp_path):
    # 1) EDS v2 with HOLD, PCR x45, and CONTINUOUS melt
    eds_v2 = tmp_path / "10-01-2026 - V2Proto.eds"
    with zipfile.ZipFile(eds_v2, "w") as zf:
        zf.writestr("summary.json", json.dumps({"name": "P", "blockType": "BLOCK_96W"}))
        zf.writestr("setup/run_method.json", json.dumps({
            "coverTemperature": 105.0,
            "stages": [
                {"type": "HOLD", "repeat": 1, "steps": [{"ramp": {"temperature": 95.0, "rate": 1.6}, "hold": {"duration": 180}}]},
                {"repeat": 45, "steps": [{"ramp": {"temperature": 60.0, "rate": 1.6}, "hold": {"duration": 60, "collectionProfile": {"processing": "QUANT"}}}]},
                {"repeat": 1, "steps": [{"ramp": {"temperature": 95.0, "rate": 0.05, "collectionProfile": {"collectionMode": "CONTINUOUS"}}, "hold": {"duration": 15}}]},
            ],
        }))
    m2 = extract_protocol_model(eds_v2)
    assert m2.lid_temp_c == "105.0"
    assert [(s.name, s.repeat, len(s.steps)) for s in m2.stages] == [("HOLD", 1, 1), ("PCR", 45, 1), ("MELT", 1, 1)]
    assert m2.stages[1].steps[0].collects is True
    assert m2.stages[2].steps[0].melt is True and m2.stages[2].steps[0].ramp_rate == pytest.approx(0.05)

    # 2) RDML with CFX-like gradient loop (no measurement) followed by real-time loop
    rdml = tmp_path / "15-01-2026 - CFXProto.rdml"
    xml = (
        '<?xml version="1.0" encoding="UTF-8"?>'
        '<rdml xmlns="http://www.rdml.org" version="1.1">'
        '<thermalCyclingConditions id="CFX"><lidTemperature>105</lidTemperature>'
        '<step><nr>1</nr><gradient><highTemperature>65</highTemperature><lowTemperature>55</lowTemperature><duration>30</duration></gradient></step>'
        '<step><nr>2</nr><loop><goto>1</goto><repeat>35</repeat></loop></step>'
        '<step><nr>3</nr><temperature><temperature>72</temperature><duration>20</duration><measure>real time</measure></temperature></step>'
        '<step><nr>4</nr><loop><goto>3</goto><repeat>35</repeat></loop></step>'
        '</thermalCyclingConditions></rdml>'
    )
    with zipfile.ZipFile(rdml, "w") as zf:
        zf.writestr("rdml_data.xml", xml)
    mr = extract_protocol_model(rdml)
    assert mr.lid_temp_c == "105"
    assert len(mr.stages) == 2
    assert mr.stages[0].repeat == 35 and mr.stages[0].steps[0].gradient == (55.0, 65.0)
    assert mr.stages[1].repeat == 35 and mr.stages[1].steps[0].collects is True and mr.stages[1].steps[0].temperature == pytest.approx(72.0)

    # 3) EDS v1 tcprotocol.xml
    eds_v1 = write_synthetic_eds_v1_mc(tmp_path / "10-01-2026 - V1Proto.eds")
    m1 = extract_protocol_model(eds_v1)
    assert m1.lid_temp_c == "105.0"
    assert len(m1.stages) >= 1


def test_cycle_diagram_drawing_and_cli_slide_order(tmp_path, monkeypatch):
    rdml = tmp_path / "15-01-2026 - CycleCLI.rdml"
    xml = (
        '<?xml version="1.0" encoding="UTF-8"?>'
        '<rdml xmlns="http://www.rdml.org" version="1.1">'
        '<thermalCyclingConditions id="CFX"><lidTemperature>105</lidTemperature>'
        '<step><nr>1</nr><gradient><highTemperature>65</highTemperature><lowTemperature>55</lowTemperature><duration>30</duration></gradient></step>'
        '<step><nr>2</nr><loop><goto>1</goto><repeat>40</repeat></loop></step>'
        '<step><nr>3</nr><temperature><temperature>95</temperature><duration>15</duration><ramp>0.1</ramp><measure>meltcurve</measure></temperature></step>'
        '</thermalCyclingConditions>'
        '<experiment id="E"><run id="R"><pcrFormat><rows>8</rows><columns>12</columns></pcrFormat>'
        '<react id="1"><sample id="S1"/><data><tar id="T1"/><cq>20</cq>'
        '<adp><cyc>1</cyc><fluor>100</fluor></adp><adp><cyc>2</cyc><fluor>200</fluor></adp>'
        '<mdp><tmp>80</tmp><fluor>500</fluor></mdp><mdp><tmp>82</tmp><fluor>100</fluor></mdp>'
        '</data></react></run></experiment></rdml>'
    )
    with zipfile.ZipFile(rdml, "w") as zf:
        zf.writestr("rdml_data.xml", xml)

    png_dir = tmp_path / "png_only"
    svg_dir = tmp_path / "svg_only"
    png_dir.mkdir()
    svg_dir.mkdir()
    model = extract_protocol_model(rdml)
    png_p = plot_cycle_diagram(model, png_dir, svg_dir, "smoke")
    assert png_p is not None and png_p.stat().st_size > 0
    svg_txt = (svg_dir / "smoke - PCR_Cycle.svg").read_text(encoding="utf-8")
    assert "Time axis is schematic" in svg_txt
    assert "55–65 °C" in svg_txt
    assert "×40" in svg_txt

    monkeypatch.setattr("sys.argv", ["qpcr-analyze", str(rdml), "--stage", "reports", "--cycle-diagram"])
    cli.main()
    out_dir = cli.output_dir_for(rdml)
    prs = Presentation(str(out_dir / "pptx" / "15-01-2026 - CycleCLI.pptx"))
    # Slide 1 (idx 0) = Title, Slide 2 (idx 1) = Metadata, Slide 3 (idx 2) = Thermal Protocol
    slide3_texts = [sh.text_frame.text for sh in prs.slides[2].shapes if sh.has_text_frame]
    assert any("Thermal Protocol" in t for t in slide3_texts)
    md_text = (out_dir / "markdown" / "15-01-2026 - CycleCLI.md").read_text(encoding="utf-8")
    assert "## Thermal protocol" in md_text
    assert "PCR_Cycle.png" in md_text


def test_stage_title_has_melt_precedence():
    from qpcr_pipeline.cycle_diagram import _stage_title
    assert _stage_title("CYCLING", has_melt=True) == "Melt Curve"
    assert _stage_title("CYCLING", has_melt=False) == "PCR"
    assert _stage_title("PCR", has_melt=True) == "PCR"


def test_no_cycle_diagram_provenance(tmp_path):
    from qpcr_pipeline.cli_args import build_arg_parser, cycle_diagram_enabled
    parser = build_arg_parser()
    assert cycle_diagram_enabled(parser.parse_args(["run.rdml"])) is True
    assert cycle_diagram_enabled(parser.parse_args(["run.rdml", "--no-cycle-diagram"])) is False
    assert cycle_diagram_enabled(parser.parse_args(["run.rdml", "--cycle-diagram", "--no-cycle-diagram"])) is False


def test_rdml_melt_endpoint_scoped_to_experiment(tmp_path, caplog):
    # Case 1: scoped to matching thermalCyclingConditionsId (ignores unrelated E2 melt endpoint)
    rdml_scoped = tmp_path / "15-01-2026 - ScopedMelt.rdml"
    xml_scoped = (
        '<?xml version="1.0" encoding="UTF-8"?>'
        '<rdml xmlns="http://www.rdml.org" version="1.1">'
        '<thermalCyclingConditions id="TCC1"><lidTemperature>95</lidTemperature>'
        '<step><nr>1</nr><temperature><temperature>60</temperature><duration>5</duration><measure>meltcurve</measure></temperature></step>'
        '</thermalCyclingConditions>'
        '<experiment id="E1"><run id="R1"><thermalCyclingConditionsId id="TCC1"/>'
        '<react id="1"><data><tar id="T1"/><mdp><tmp>80</tmp><fluor>100</fluor></mdp></data></react>'
        '</run></experiment>'
        '<experiment id="E2"><run id="R2"><thermalCyclingConditionsId id="OTHER"/>'
        '<react id="1"><data><tar id="T1"/><mdp><tmp>99</tmp><fluor>100</fluor></mdp></data></react>'
        '</run></experiment></rdml>'
    )
    with zipfile.ZipFile(rdml_scoped, "w") as zf:
        zf.writestr("rdml_data.xml", xml_scoped)
    m_scoped = extract_protocol_model(rdml_scoped)
    assert m_scoped.stages[0].steps[0].melt_end_temp == pytest.approx(80.0)

    # Case 2: ambiguous (multiple runs, none references TCC1) -> melt_end_temp is None + WARNING
    rdml_amb = tmp_path / "15-01-2026 - AmbMelt.rdml"
    xml_amb = (
        '<?xml version="1.0" encoding="UTF-8"?>'
        '<rdml xmlns="http://www.rdml.org" version="1.1">'
        '<thermalCyclingConditions id="TCC1"><lidTemperature>95</lidTemperature>'
        '<step><nr>1</nr><temperature><temperature>60</temperature><duration>5</duration><measure>meltcurve</measure></temperature></step>'
        '</thermalCyclingConditions>'
        '<experiment id="E1"><run id="R1">'
        '<react id="1"><data><tar id="T1"/><mdp><tmp>80</tmp><fluor>100</fluor></mdp></data></react>'
        '</run></experiment>'
        '<experiment id="E2"><run id="R2">'
        '<react id="1"><data><tar id="T1"/><mdp><tmp>95</tmp><fluor>100</fluor></mdp></data></react>'
        '</run></experiment></rdml>'
    )
    with zipfile.ZipFile(rdml_amb, "w") as zf:
        zf.writestr("rdml_data.xml", xml_amb)
    with caplog.at_level("WARNING", logger="qpcr_pipeline"):
        m_amb = extract_protocol_model(rdml_amb)
    assert m_amb.stages[0].steps[0].melt_end_temp is None
    assert any("unambiguous" in r.message for r in caplog.records)

    # Case 3: sole run omitting thermalCyclingConditionsId -> warns AND uses sole run's readings
    rdml_sole = tmp_path / "15-01-2026 - SoleMelt.rdml"
    xml_sole = (
        '<?xml version="1.0" encoding="UTF-8"?>'
        '<rdml xmlns="http://www.rdml.org" version="1.1">'
        '<thermalCyclingConditions id="TCC1"><lidTemperature>95</lidTemperature>'
        '<step><nr>1</nr><temperature><temperature>60</temperature><duration>5</duration><measure>meltcurve</measure></temperature></step>'
        '</thermalCyclingConditions>'
        '<experiment id="E1"><run id="R1">'
        '<react id="1"><data><tar id="T1"/><mdp><tmp>84</tmp><fluor>100</fluor></mdp></data></react>'
        '</run></experiment></rdml>'
    )
    with zipfile.ZipFile(rdml_sole, "w") as zf:
        zf.writestr("rdml_data.xml", xml_sole)
    caplog.clear()
    with caplog.at_level("WARNING", logger="qpcr_pipeline"):
        m_sole = extract_protocol_model(rdml_sole)
    assert m_sole.stages[0].steps[0].melt_end_temp == pytest.approx(84.0)
    assert any("sole run" in r.message.lower() for r in caplog.records)

    # Case 4: sole run explicitly referencing a DIFFERENT protocol -> melt_end_temp is None + WARNING
    rdml_mismatch = tmp_path / "15-01-2026 - MismatchMelt.rdml"
    xml_mismatch = (
        '<?xml version="1.0" encoding="UTF-8"?>'
        '<rdml xmlns="http://www.rdml.org" version="1.1">'
        '<thermalCyclingConditions id="TCC1"><lidTemperature>95</lidTemperature>'
        '<step><nr>1</nr><temperature><temperature>60</temperature><duration>5</duration><measure>meltcurve</measure></temperature></step>'
        '</thermalCyclingConditions>'
        '<experiment id="E1"><run id="R1"><thermalCyclingConditionsId id="OTHER"/>'
        '<react id="1"><data><tar id="T1"/><mdp><tmp>88</tmp><fluor>100</fluor></mdp></data></react>'
        '</run></experiment></rdml>'
    )
    with zipfile.ZipFile(rdml_mismatch, "w") as zf:
        zf.writestr("rdml_data.xml", xml_mismatch)
    caplog.clear()
    with caplog.at_level("WARNING", logger="qpcr_pipeline"):
        m_mis = extract_protocol_model(rdml_mismatch)
    assert m_mis.stages[0].steps[0].melt_end_temp is None
    assert any("other" in r.message.lower() for r in caplog.records)


def test_fmt_hhmmss_preserves_fractional_seconds():
    from qpcr_pipeline.cycle_diagram import _fmt_hhmmss
    assert _fmt_hhmmss(0.4) == "00:00:00.4"
    assert _fmt_hhmmss(59.9999) == "00:01:00"
    assert _fmt_hhmmss(0.0001) == "00:00:00"
    assert _fmt_hhmmss(60.0) == "00:01:00"
