"""Tests for non-qPCR oligo fluorescence extraction, QC, quenching, plots, PPTX, and reports."""

import json
import zipfile

import pandas as pd
from pptx import Presentation

from qpcr_pipeline import cli
from qpcr_pipeline.oligo_fluor_parser import is_oligo_fluorescence_eds, parse_oligo_fluor_eds


def _write_synthetic_oligo_v2(path, *, with_quencher=True, n_rep=4, single_read=False):
    stages = [
        {"type": "HOLD", "repeat": 1, "steps": [{"ramp": {"temperature": 25.0}, "hold": {"duration": 60, "collectionProfile": {"processing": "QUANT"}}}]},
    ]
    if not single_read:
        stages.extend([
            {"type": None, "repeat": 1, "steps": [
                {"ramp": {"temperature": 95.0}, "hold": {"duration": 120}},
                {"ramp": {"temperature": 50.0}, "hold": {"duration": 60, "collectionProfile": {"processing": "QUANT"}}},
            ]},
            {"type": "POST_READ", "repeat": 1, "steps": [{"ramp": {"temperature": 25.0}, "hold": {"duration": 60, "collectionProfile": {"processing": "QUANT"}}}]},
        ])

    samples = ["Oligo", "CompA"] + (["QuenchA"] if with_quencher else [])
    wells_setup = []
    well_data = []
    idx = 0
    for s in samples:
        for r in range(n_rep):
            wells_setup.append({
                "index": idx,
                "sampleName": s,
                "targetAssignments": [{"targetName": "Probe1"}],
            })
            if s == "Oligo":
                vals = [500000.0 + r * 1000.0] if single_read else [500000.0 + r * 1000.0, 520000.0 + r * 900.0, 510000.0 + r * 800.0]
            elif s == "CompA":
                vals = [1500000.0 + r * 2000.0] if single_read else [1500000.0 + r * 2000.0, 1400000.0 + r * 1800.0, 1600000.0 + r * 1500.0]
            else:
                vals = [25000.0 + r * 200.0] if single_read else [25000.0 + r * 200.0, 30000.0 + r * 250.0, 22000.0 + r * 150.0]
            well_data.append({
                "wellIndex": idx,
                "bubbleFound": False,
                "temperatures": [25.0] if single_read else [25.0, 50.0, 25.0],
                "dyeData": [
                    {"dyeName": "FAM", "fluorescences": vals},
                    {"dyeName": "ROX", "fluorescences": [10000.0] * len(vals)},
                ],
            })
            idx += 1

    with zipfile.ZipFile(path, "w") as zf:
        zf.writestr("summary.json", json.dumps({
            "name": "SynOligoFluor",
            "blockType": "BLOCK_96W",
            "instrumentType": "QS5",
            "runStatus": "COMPLETED",
            "analysis": {"primary": {"id": "algo.primary", "version": "1.8.1"}},
        }))
        zf.writestr("run/run_summary.json", json.dumps({"instrumentSerialNumber": "SN001", "firmwareVersion": "1.6.1"}))
        zf.writestr("setup/run_method.json", json.dumps({"coverTemperature": 105.0, "sampleVolume": 20.0, "stages": stages}))
        zf.writestr("setup/plate_setup.json", json.dumps({
            "blockType": "BLOCK_96W",
            "passiveReference": "ROX",
            "targets": [{"name": "Probe1", "reporter": "FAM"}],
            "samples": [{"name": s} for s in samples],
            "wells": wells_setup,
        }))
        zf.writestr("primary/multicomponent_data.json", json.dumps({"wellData": well_data}))
    return path


def test_oligo_fluor_v2_auto_detect_with_quencher_and_n3(tmp_path, monkeypatch):
    eds = _write_synthetic_oligo_v2(tmp_path / "14-12-2026 - SynOligo.eds", with_quencher=True, n_rep=4, single_read=False)
    md = tmp_path / "14-12-2026 - SynOligo.md"
    md.write_text(
        "# SynOligo\n\n- Operator: Tester\n\n### Plate Samples\n\n"
        "| S. No | Sample | Description |\n|---|---|---|\n"
        "| 1 | Oligo | Probe only |\n| 2 | CompA | Complement |\n| 3 | QuenchA | Quencher complement |\n",
        encoding="utf-8",
    )

    assert is_oligo_fluorescence_eds(eds) is True
    meta, records = parse_oligo_fluor_eds(eds)
    assert meta["total_timepoints"] == 3
    assert len(records) == 36  # 12 wells x 3 reads

    monkeypatch.setattr("sys.argv", ["qpcr-analyze", str(eds), "--stage", "all"])
    cli.main()

    out_dir = cli.output_dir_for(eds)
    df_sum = pd.read_csv(out_dir / "csv" / "14-12-2026 - SynOligo_summary.csv")
    assert "Quenching_Eff_Pct" in df_sum.columns
    assert (out_dir / "csv" / "14-12-2026 - SynOligo_summary_n3.csv").is_file()
    assert (out_dir / "csv" / "14-12-2026 - SynOligo_comparison.csv").is_file()

    # Check Inkscape-editable SVG fonttype, condition descriptions, and PPTX slides
    svg_txt = (out_dir / "svg" / "14-12-2026 - SynOligo - Fluorescence_Primary.svg").read_text(encoding="utf-8")
    assert "<text" in svg_txt
    assert "Probe only" in svg_txt
    assert "Quencher complement" in svg_txt

    prs = Presentation(str(out_dir / "pptx" / "14-12-2026 - SynOligo.pptx"))
    assert len(prs.slides) == 10  # Title, Setup, Primary, Quenching, Sec n=3, Comparison, Heatmap, + 3 Addendum

    md_out = (out_dir / "markdown" / "14-12-2026 - SynOligo.md").read_text(encoding="utf-8")
    assert "Quenching Eff. %" in md_out
    assert "Probe only" in md_out
    assert "Cq" not in md_out  # no qPCR Cq/melt boilerplate


def test_oligo_fluor_single_read_no_quencher_omits_quenching(tmp_path, monkeypatch):
    eds = _write_synthetic_oligo_v2(tmp_path / "14-12-2026 - NoQuench.eds", with_quencher=False, n_rep=3, single_read=True)

    monkeypatch.setattr("sys.argv", ["qpcr-analyze", str(eds), "--mode", "oligo-fluorescence", "--stage", "all"])
    cli.main()

    out_dir = cli.output_dir_for(eds)
    df_sum = pd.read_csv(out_dir / "csv" / "14-12-2026 - NoQuench_summary.csv")
    assert "Quenching_Eff_Pct" not in df_sum.columns
    assert not (out_dir / "csv" / "14-12-2026 - NoQuench_summary_n3.csv").exists()
    assert not (out_dir / "png" / "14-12-2026 - NoQuench - Quenching_Efficiency.png").exists()

    prs = Presentation(str(out_dir / "pptx" / "14-12-2026 - NoQuench.pptx"))
    # Title, Setup, Primary, Comparison, Heatmap, + 1 Addendum = 6 slides
    assert len(prs.slides) == 6


def test_oligo_fluor_v1_xml_fallback(tmp_path):
    eds = tmp_path / "14-12-2026 - V1Oligo.eds"
    exp_xml = '<?xml version="1.0" encoding="UTF-8"?><Experiment><Name>V1Oligo</Name><Operator>Op1</Operator></Experiment>'
    plate_xml = (
        '<?xml version="1.0" encoding="UTF-8"?><Plate><Rows>8</Rows><Columns>12</Columns>'
        '<PassiveReferenceDye>ROX</PassiveReferenceDye>'
        '<FeatureMap><Feature><Id>sample</Id></Feature>'
        '<FeatureValue><Index>0</Index><FeatureItem><Sample><Name>Oligo</Name></Sample></FeatureItem></FeatureValue>'
        '<FeatureValue><Index>1</Index><FeatureItem><Sample><Name>Comp1</Name></Sample></FeatureItem></FeatureValue>'
        '</FeatureMap>'
        '<FeatureMap><Feature><Id>detector-task</Id></Feature>'
        '<FeatureValue><Index>0</Index><FeatureItem><DetectorTaskList><DetectorTask><Detector><Name>Probe1</Name><Reporter>FAM</Reporter></Detector></DetectorTask></DetectorTaskList></FeatureItem></FeatureValue>'
        '<FeatureValue><Index>1</Index><FeatureItem><DetectorTaskList><DetectorTask><Detector><Name>Probe1</Name><Reporter>FAM</Reporter></Detector></DetectorTask></DetectorTaskList></FeatureItem></FeatureValue>'
        '</FeatureMap></Plate>'
    )
    mc_xml = (
        '<?xml version="1.0" encoding="UTF-8"?><MulticomponentData>'
        '<TCStageFlags>[3]</TCStageFlags><SampleTemperatures>25.0</SampleTemperatures>'
        '<DyeData WellIndex="0"><DyeList>[FAM, ROX]</DyeList></DyeData>'
        '<SignalData WellIndex="0"><ChannelData>[[100000.0], [10000.0]]</ChannelData></SignalData>'
        '<DyeData WellIndex="1"><DyeList>[FAM, ROX]</DyeList></DyeData>'
        '<SignalData WellIndex="1"><ChannelData>[[300000.0], [10000.0]]</ChannelData></SignalData>'
        '</MulticomponentData>'
    )
    with zipfile.ZipFile(eds, "w") as zf:
        zf.writestr("apldbio/sds/experiment.xml", exp_xml)
        zf.writestr("apldbio/sds/plate_setup.xml", plate_xml)
        zf.writestr("apldbio/sds/multicomponentdata.xml", mc_xml)

    assert is_oligo_fluorescence_eds(eds) is True
    meta, records = parse_oligo_fluor_eds(eds)
    assert meta["total_timepoints"] == 1
    assert len(records) == 2
    assert records[0]["Signal"] == 100000.0
    assert records[1]["Signal"] == 300000.0
