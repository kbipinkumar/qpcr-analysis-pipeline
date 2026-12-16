"""Tests for non-qPCR oligo fluorescence extraction, QC, quenching, plots, PPTX, and reports."""

import json
import logging
import zipfile

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest
from pptx import Presentation

from qpcr_pipeline import cli
from qpcr_pipeline.design_parser import parse_md_design
from qpcr_pipeline.errors import InputError
from qpcr_pipeline.oligo_fluor_metrics import (
    assign_plate_qc,
    build_cross_stage_comparison,
    has_any_quencher,
    is_quencher_sample,
    select_best_n3,
    summarize_oligo_fluorescence,
)
from qpcr_pipeline.oligo_fluor_parser import is_oligo_fluorescence_eds, parse_oligo_fluor_eds
from qpcr_pipeline.oligo_fluor_reports import build_oligo_markdown
from qpcr_pipeline.plotting import save_dual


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
        '<SignalData WellIndex="0"><ChannelData>[100000.0]</ChannelData><ChannelData>[10000.0]</ChannelData></SignalData>'
        '<DyeData WellIndex="1"><DyeList>[FAM, ROX]</DyeList></DyeData>'
        '<SignalData WellIndex="1"><ChannelData>[300000.0]</ChannelData><ChannelData>[10000.0]</ChannelData></SignalData>'
        '</MulticomponentData>'
    )
    with zipfile.ZipFile(eds, "w") as zf:
        zf.writestr("apldbio/sds/experiment.xml", exp_xml)
        zf.writestr("apldbio/sds/plate_setup.xml", plate_xml)
        zf.writestr("apldbio/sds/multicomponentdata.xml", mc_xml)

    assert is_oligo_fluorescence_eds(eds) is True
    meta, records = parse_oligo_fluor_eds(eds)
    assert meta["total_timepoints"] == 1
    assert meta["reads"][0]["stage_type"] is None
    assert meta["_sources"]["reads_stage_type"] == "not_recorded"
    assert len(records) == 2
    assert records[0]["Signal"] == 100000.0
    assert records[1]["Signal"] == 300000.0


def test_negative_quencher_not_classified_as_quenched():
    df = pd.DataFrame([{"Target": "P1", "Sample_Name": "S1", "Condition": "No quencher", "Assigned": True}])
    plate_samples = [{"Sample": "S1", "Description": "No quencher"}]
    assert has_any_quencher(df, plate_samples) is False
    plate_samples_pos = [{"Sample": "S1", "Description": "Quencher complement"}]
    assert has_any_quencher(df, plate_samples_pos) is True


def test_negative_quencher_description_overrides_positive_sample_name():
    plate_samples = [{"Sample": "BHQ_Control", "Description": "no quencher"}]
    assert is_quencher_sample("BHQ_Control", plate_samples) is False
    df = pd.DataFrame([{"Target": "P1", "Sample_Name": "BHQ_Control", "Assigned": True}])
    assert has_any_quencher(df, plate_samples) is False
    assert is_quencher_sample("BHQ_Control", [{"Sample": "BHQ_Control", "Description": "probe control"}]) is True
    assert is_quencher_sample("BHQ_Control") is True
    assert is_quencher_sample("BHQ_Control", [{"Sample": "BHQ_Control", "Description": "BHQ-free"}]) is False
    assert is_quencher_sample("S1", [{"Sample": "S1", "Description": "no BHQ"}]) is False
    assert is_quencher_sample("S1", [{"Sample": "S1", "Description": "without BHQ1"}]) is False
    assert is_quencher_sample("S1", [{"Sample": "S1", "Description": "BHQ1-free"}]) is False
    assert is_quencher_sample("BHQ1") is True
    assert is_quencher_sample("S1", [{"Sample": "S1", "Description": "No quenching"}]) is False
    assert is_quencher_sample("S1", [{"Sample": "S1", "Description": "Non-quenching control"}]) is False
    assert is_quencher_sample("S1", [{"Sample": "S1", "Description": "not quenched"}]) is False
    assert is_quencher_sample("S1", [{"Sample": "S1", "Description": "no dark quencher"}]) is False
    assert is_quencher_sample("S1", [{"Sample": "S1", "Description": "BHQ1 conjugate"}]) is True
    assert is_quencher_sample("S1", [{"Sample": "S1", "Description": "without a fluorescent quencher"}]) is False
    assert is_quencher_sample("S1", [{"Sample": "S1", "Description": "with a fluorescent quencher"}]) is True
    assert is_quencher_sample("S1", [{"Sample": "S1", "Description": "normal quencher"}]) is True
    assert is_quencher_sample("S1", [{"Sample": "S1", "Description": "universal quencher"}]) is True


def test_missing_oligo_baseline_emits_nan_and_warning(caplog):
    records = [
        {"Well": "A1", "Row": "A", "Col": 1, "Target": "P1", "Dye": "FAM", "Sample_Name": "CompA",
         "Read_Index": 0, "Read_Label": "Read 1", "Read_Short": "R1", "Temp_C": 25.0,
         "Signal": 1000.0, "ROX_Signal": 100.0, "Bubble_Found": False, "Assigned": True},
    ]
    df = assign_plate_qc(pd.DataFrame(records))
    with caplog.at_level(logging.WARNING):
        summary = summarize_oligo_fluorescence(df, has_quencher=False)
    assert np.isnan(summary["Ratio_vs_Oligo"].iloc[0])
    assert any("No explicit 'Oligo' baseline" in m for m in caplog.messages)


def test_n3_selection_requires_complete_reads_and_same_temp_keys():
    records = []
    # 4 wells across 2 same-temp reads (25.0 C), well A1 missing Read 1
    for i, w in enumerate(["A1", "A2", "A3", "A4"]):
        for ri in (0, 1):
            sig = np.nan if (w == "A1" and ri == 0) else 1000.0 + i * 10.0 + ri * 50.0
            records.append({
                "Well": w, "Row": "A", "Col": i + 1, "Target": "P1", "Dye": "FAM",
                "Sample_Name": "Oligo", "Read_Index": ri, "Read_Label": f"Read {ri+1}",
                "Read_Short": f"R{ri+1}", "Temp_C": 25.0, "Signal": sig,
                "ROX_Signal": 100.0, "Bubble_Found": False, "Assigned": True,
            })
    df = assign_plate_qc(pd.DataFrame(records))
    df, selected_map, has_n3 = select_best_n3(df)
    assert has_n3 is True
    assert selected_map[("P1", "Oligo", "FAM")] == ["A2", "A3", "A4"]
    summary = summarize_oligo_fluorescence(df, has_quencher=False)
    comp = build_cross_stage_comparison(df, summary, has_quencher=False)
    assert "r0_Mean" in comp.columns and "r1_Mean" in comp.columns


def test_design_parser_bullet_and_decimal_temps(tmp_path):
    md = tmp_path / "design.md"
    md.write_text(
        "### Fluorescent Oligos\n- -5'-Probe\n- 5'-ProbeB\n1. ProbeC\n---\n**Note**\n-   \n\n"
        "### Read Temperatures\n- 37.5 °C\n- -2.5 °C\n",
        encoding="utf-8",
    )
    info = parse_md_design(md)
    assert info["fluorescent_oligos"] == ["-5'-Probe", "5'-ProbeB", "ProbeC"]
    assert info["read_temperatures"] == [37.5, -2.5]


def test_v1_missing_signal_and_out_of_range_well(tmp_path):
    eds = tmp_path / "14-12-2026 - V1Missing.eds"
    exp_xml = '<?xml version="1.0" encoding="UTF-8"?><Experiment><Name>V1</Name><Operator>Op1</Operator></Experiment>'
    plate_xml = (
        '<?xml version="1.0" encoding="UTF-8"?><Plate><Rows>8</Rows><Columns>12</Columns>'
        '<PassiveReferenceDye>ROX</PassiveReferenceDye>'
        '<FeatureMap><Feature><Id>sample</Id></Feature>'
        '<FeatureValue><Index>0</Index><FeatureItem><Sample><Name>Oligo</Name></Sample></FeatureItem></FeatureValue>'
        '</FeatureMap></Plate>'
    )
    mc_xml = '<?xml version="1.0" encoding="UTF-8"?><MulticomponentData><TCStageFlags>[3]</TCStageFlags><SampleTemperatures>25.0</SampleTemperatures></MulticomponentData>'
    with zipfile.ZipFile(eds, "w") as zf:
        zf.writestr("apldbio/sds/experiment.xml", exp_xml)
        zf.writestr("apldbio/sds/plate_setup.xml", plate_xml)
        zf.writestr("apldbio/sds/multicomponentdata.xml", mc_xml)
    _, records = parse_oligo_fluor_eds(eds)
    assert len(records) == 1
    assert np.isnan(records[0]["Signal"])
    df = assign_plate_qc(pd.DataFrame(records))
    assert df["QC_Flag"].iloc[0] == "MISSING_SIGNAL"

    # Out-of-range well index -> InputError
    plate_bad = plate_xml.replace("<Index>0</Index>", "<Index>999</Index>")
    with zipfile.ZipFile(eds, "w") as zf:
        zf.writestr("apldbio/sds/experiment.xml", exp_xml)
        zf.writestr("apldbio/sds/plate_setup.xml", plate_bad)
        zf.writestr("apldbio/sds/multicomponentdata.xml", mc_xml)
    with pytest.raises(InputError):
        parse_oligo_fluor_eds(eds)


def test_v1_malformed_channel_data_raises_input_error(tmp_path):
    eds = tmp_path / "14-12-2026 - V1BadChan.eds"
    exp_xml = '<?xml version="1.0" encoding="UTF-8"?><Experiment><Name>V1Bad</Name><Operator>Op1</Operator></Experiment>'
    plate_xml = (
        '<?xml version="1.0" encoding="UTF-8"?><Plate><Rows>8</Rows><Columns>12</Columns>'
        '<PassiveReferenceDye>ROX</PassiveReferenceDye>'
        '<FeatureMap><Feature><Id>sample</Id></Feature>'
        '<FeatureValue><Index>0</Index><FeatureItem><Sample><Name>Oligo</Name></Sample></FeatureItem></FeatureValue>'
        '</FeatureMap></Plate>'
    )
    mc_xml = (
        '<?xml version="1.0" encoding="UTF-8"?><MulticomponentData><TCStageFlags>[3]</TCStageFlags>'
        '<DyeData WellIndex="0"><DyeList>[FAM, ROX]</DyeList></DyeData>'
        '<SignalData WellIndex="0"><ChannelData>123</ChannelData><ChannelData>[10000.0]</ChannelData></SignalData>'
        '</MulticomponentData>'
    )
    with zipfile.ZipFile(eds, "w") as zf:
        zf.writestr("apldbio/sds/experiment.xml", exp_xml)
        zf.writestr("apldbio/sds/plate_setup.xml", plate_xml)
        zf.writestr("apldbio/sds/multicomponentdata.xml", mc_xml)
    with pytest.raises(InputError):
        parse_oligo_fluor_eds(eds)

    # Non-numeric element inside flat array raises InputError (not TypeError)
    mc_null = mc_xml.replace("<ChannelData>123</ChannelData>", "<ChannelData>[null]</ChannelData>")
    with zipfile.ZipFile(eds, "w") as zf:
        zf.writestr("apldbio/sds/experiment.xml", exp_xml)
        zf.writestr("apldbio/sds/plate_setup.xml", plate_xml)
        zf.writestr("apldbio/sds/multicomponentdata.xml", mc_null)
    with pytest.raises(InputError):
        parse_oligo_fluor_eds(eds)

    # Longer second channel determines n_pts and pads shorter channel with NaN
    mc_len = (
        '<?xml version="1.0" encoding="UTF-8"?><MulticomponentData><TCStageFlags>[3]</TCStageFlags>'
        '<DyeData WellIndex="0"><DyeList>[FAM, ROX]</DyeList></DyeData>'
        '<SignalData WellIndex="0"><ChannelData>[100.0]</ChannelData><ChannelData>[10.0, 20.0, 30.0]</ChannelData></SignalData>'
        '</MulticomponentData>'
    )
    with zipfile.ZipFile(eds, "w") as zf:
        zf.writestr("apldbio/sds/experiment.xml", exp_xml)
        zf.writestr("apldbio/sds/plate_setup.xml", plate_xml)
        zf.writestr("apldbio/sds/multicomponentdata.xml", mc_len)
    meta, recs = parse_oligo_fluor_eds(eds)
    assert meta["total_timepoints"] == 3
    assert len(recs) == 3
    assert recs[0]["Signal"] == 100.0 and np.isnan(recs[2]["Signal"])
    assert recs[2]["ROX_Signal"] == 30.0


def test_save_dual_closes_fig_on_svg_error(tmp_path, monkeypatch):
    fig, ax = plt.subplots()
    ax.plot([0, 1], [0, 1])
    closed = []
    orig_close = plt.close
    monkeypatch.setattr(plt, "close", lambda f=None: (closed.append(f), orig_close(f)))

    def fail_svg(*args, **kwargs):
        if str(args[0]).endswith(".svg"):
            raise OSError("svg write failed")

    orig_savefig = fig.savefig
    monkeypatch.setattr(fig, "savefig", lambda p, **kw: fail_svg(p) if str(p).endswith(".svg") else orig_savefig(p, **kw))
    written = []
    with pytest.raises(OSError):
        save_dual(fig, tmp_path, tmp_path, "base", "stem", written_files=written)
    assert len(closed) == 1
    assert len(written) == 1 and written[0].suffix == ".png"


def test_cli_unsupported_flags_and_provenance_effective_mode(tmp_path, monkeypatch):
    eds = _write_synthetic_oligo_v2(tmp_path / "14-12-2026 - ProvTest.eds", with_quencher=False, n_rep=3, single_read=True)
    monkeypatch.setattr("sys.argv", ["qpcr-analyze", str(eds), "--mode", "oligo-fluorescence", "--telemetry", "on"])
    with pytest.raises(SystemExit) as exc:
        cli.main()
    assert exc.value.code != 0

    monkeypatch.setattr("sys.argv", ["qpcr-analyze", str(eds), "--mode", "auto", "--stage", "analyze"])
    cli.main()
    prov = json.loads((cli.output_dir_for(eds) / "provenance.json").read_text(encoding="utf-8"))
    assert prov["run"]["args"]["effective_mode"] == "oligo-fluorescence"
    assert "analysis_params" not in prov


@pytest.mark.parametrize(
    ("outcome", "expected_prefix"),
    [
        ("complete", "Done: 4 wells,"),
        ("no_usable_signal", "Done (partial: partial:no_usable_signal): 4 wells,"),
        ("no_records", "Done (partial: partial:no_records): 0 wells,"),
    ],
)
def test_cli_completion_counts_distinct_wells(tmp_path, monkeypatch, capsys, outcome, expected_prefix):
    from qpcr_pipeline import oligo_fluor_pipeline

    eds = _write_synthetic_oligo_v2(tmp_path / "14-12-2026 - Count.eds", with_quencher=False, n_rep=2)
    if outcome != "complete":
        meta, records = parse_oligo_fluor_eds(eds)
        if outcome == "no_records":
            records = []
        else:
            for record in records:
                record["Signal"] = None
        monkeypatch.setattr(oligo_fluor_pipeline, "parse_oligo_fluor_eds", lambda *args: (meta, records))

    monkeypatch.setattr("sys.argv", ["qpcr-analyze", str(eds), "--mode", "oligo-fluorescence", "--stage", "analyze"])
    cli.main()

    assert expected_prefix in capsys.readouterr().out


def test_markdown_pipe_escaping():
    df_w = pd.DataFrame([{"Well": "A1", "Target": "P1", "Sample_Name": "S1", "Condition": "A | B", "Read_Label": "R1", "Signal": 100.0, "QC_Flag": "OK", "Selected_n3": True, "Assigned": True, "Read_Index": 0}])
    df_s = pd.DataFrame([{"Target": "P1", "Dye": "FAM", "Sample_Name": "S1", "Condition": "A | B", "Read_Index": 0, "Read_Label": "R1", "Read_Short": "R1", "Temp_C": 25.0, "N": 1, "Mean": 100.0, "SD": 0.0, "CV_Pct": 0.0, "Ratio_vs_Oligo": 1.0, "Delta_vs_Oligo": 0.0}])
    df_c = pd.DataFrame([{"Target": "P1", "Dye": "FAM", "Sample_Name": "S1", "Condition": "A | B", "r0_Mean": 100.0, "r0_Ratio": 1.0}])
    md = build_oligo_markdown(
        "b", "2026-12-14", "T", "Op",
        {"n_rows": 8, "n_cols": 12, "reads": [{"read_index": 0, "label": "R1"}]},
        {}, [], [], "10 uL", df_w, df_s, df_c,
        has_quencher=False, has_n3=False, plot_paths={}, provenance_footer="footer",
    )
    assert "A \\| B" in md


def test_oligo_fluor_all_null_signals_handled_cleanly(tmp_path, monkeypatch):
    eds = tmp_path / "14-12-2026 - NullSig.eds"
    with zipfile.ZipFile(eds, "w") as zf:
        zf.writestr("summary.json", json.dumps({"name": "NullSig", "blockType": "BLOCK_96W"}))
        zf.writestr("setup/run_method.json", json.dumps({"stages": [{"type": "HOLD", "repeat": 1, "steps": [{"ramp": {"temperature": 25.0}, "hold": {"duration": 60, "collectionProfile": {"processing": "QUANT"}}}]}]}))
        zf.writestr("setup/plate_setup.json", json.dumps({
            "blockType": "BLOCK_96W",
            "targets": [{"name": "P1", "reporter": "FAM"}],
            "samples": [{"name": "Oligo"}],
            "wells": [{"index": 0, "sampleName": "Oligo", "targetAssignments": [{"targetName": "P1"}]}],
        }))
        zf.writestr("primary/multicomponent_data.json", json.dumps({"wellData": [{"wellIndex": 0, "temperatures": [25.0], "dyeData": [{"dyeName": "FAM", "fluorescences": [None]}]}]}))

    monkeypatch.setattr("sys.argv", ["qpcr-analyze", str(eds), "--mode", "oligo-fluorescence", "--stage", "all"])
    cli.main()
    out_dir = cli.output_dir_for(eds)
    assert (out_dir / "csv" / "14-12-2026 - NullSig.csv").is_file()
    assert (out_dir / "csv" / "14-12-2026 - NullSig_metadata.json").is_file()
    prov = json.loads((out_dir / "provenance.json").read_text(encoding="utf-8"))
    assert prov["status"] == "incomplete"
    assert prov["error"]["type"] == "PartialOutput"


def test_multi_dye_separation_across_n3_comparison_and_plots(tmp_path):
    records = []
    for dye, base_sig in (("FAM", 1000.0), ("VIC", 2000.0)):
        for i, w in enumerate(["A1", "A2", "A3", "A4"]):
            for ri in (0, 1):
                records.append({
                    "Well": f"{w}_{dye}", "Row": "A", "Col": i + 1, "Target": "P1", "Dye": dye,
                    "Sample_Name": "Oligo", "Read_Index": ri, "Read_Label": f"Read {ri + 1}",
                    "Read_Short": f"R{ri + 1}", "Temp_C": 25.0, "Signal": base_sig + i * 10.0 + ri * 100.0,
                    "ROX_Signal": 100.0, "Bubble_Found": False, "Assigned": True,
                })
    df = assign_plate_qc(pd.DataFrame(records))
    df, selected_map, has_n3 = select_best_n3(df)
    assert has_n3 is True
    assert ("P1", "Oligo", "FAM") in selected_map
    assert ("P1", "Oligo", "VIC") in selected_map

    summary = summarize_oligo_fluorescence(df, has_quencher=False)
    comp = build_cross_stage_comparison(df, summary, has_quencher=False)
    assert set(comp["Dye"]) == {"FAM", "VIC"}
    assert len(comp) == 2

    from qpcr_pipeline.oligo_fluor_plotting import plot_grouped_stages
    plot_grouped_stages(summary, tmp_path, tmp_path, "multi", "Primary", "Multi-Dye")
    svg_txt = (tmp_path / "multi - Primary.svg").read_text(encoding="utf-8")
    assert "(FAM)" in svg_txt and "(VIC)" in svg_txt


def test_cross_stage_comparison_preserves_missing_pre_and_mid_reads():
    # Pre-read (ri=0) is missing for CompA; mid-read (ri=1) has all-NaN signals across all rows
    reads_meta = [
        {"read_index": 0, "label": "Read 1", "short_label": "R1"},
        {"read_index": 1, "label": "Read 2", "short_label": "R2"},
        {"read_index": 2, "label": "Read 3", "short_label": "R3"},
    ]
    records = [
        {"Well": "A1", "Row": "A", "Col": 1, "Target": "P1", "Dye": "FAM", "Sample_Name": "Oligo",
         "Read_Index": 0, "Read_Label": "Read 1", "Read_Short": "R1", "Temp_C": 25.0, "Signal": 100.0, "ROX_Signal": 10.0, "Bubble_Found": False, "Assigned": True},
        {"Well": "A1", "Row": "A", "Col": 1, "Target": "P1", "Dye": "FAM", "Sample_Name": "Oligo",
         "Read_Index": 2, "Read_Label": "Read 3", "Read_Short": "R3", "Temp_C": 25.0, "Signal": 200.0, "ROX_Signal": 10.0, "Bubble_Found": False, "Assigned": True},
        {"Well": "A2", "Row": "A", "Col": 2, "Target": "P1", "Dye": "FAM", "Sample_Name": "CompA",
         "Read_Index": 2, "Read_Label": "Read 3", "Read_Short": "R3", "Temp_C": 25.0, "Signal": 400.0, "ROX_Signal": 10.0, "Bubble_Found": False, "Assigned": True},
    ]
    df = assign_plate_qc(pd.DataFrame(records))
    summary = summarize_oligo_fluorescence(df, has_quencher=False)
    comp = build_cross_stage_comparison(df, summary, has_quencher=False, reads_meta=reads_meta)
    assert "r1_Mean" in comp.columns
    comp_a = comp[comp["Sample_Name"] == "CompA"].iloc[0]
    assert np.isnan(comp_a["r0_Mean"])
    assert np.isnan(comp_a["Post_vs_Pre_Pct"])
    assert np.isnan(comp_a["Mid_vs_Pre_Pct"])


def test_markdown_image_url_encodes_hash_and_spaces(tmp_path):
    from pathlib import Path
    df_w = pd.DataFrame([{"Well": "A1", "Target": "P1", "Sample_Name": "S1", "Condition": "S1", "Read_Label": "R1", "Signal": 100.0, "QC_Flag": "OK", "Selected_n3": True, "Assigned": True, "Read_Index": 0}])
    df_s = pd.DataFrame([{"Target": "P1", "Dye": "FAM", "Sample_Name": "S1", "Condition": "S1", "Read_Index": 0, "Read_Label": "R1", "Read_Short": "R1", "Temp_C": 25.0, "N": 1, "Mean": 100.0, "SD": 0.0, "CV_Pct": 0.0, "Ratio_vs_Oligo": 1.0, "Delta_vs_Oligo": 0.0}])
    df_c = pd.DataFrame([{"Target": "P1", "Dye": "FAM", "Sample_Name": "S1", "Condition": "S1", "r0_Mean": 100.0, "r0_Ratio": 1.0}])
    md = build_oligo_markdown(
        "b", "2026-12-14", "T", "Op",
        {"n_rows": 8, "n_cols": 12, "reads": [{"read_index": 0, "label": "R1"}]},
        {}, [], [], "10 uL", df_w, df_s, df_c,
        has_quencher=False, has_n3=False,
        plot_paths={"combined_primary": Path("png/run #1 - Primary.png")},
        provenance_footer="footer",
    )
    assert "](../png/run%20%231%20-%20Primary.png)" in md


def test_v1_inferred_reporter_from_dyelist_included_in_active_dyes(tmp_path):
    eds = tmp_path / "14-12-2026 - V1InferredDye.eds"
    exp_xml = '<?xml version="1.0" encoding="UTF-8"?><Experiment><Name>V1Dye</Name><Operator>Op1</Operator></Experiment>'
    plate_xml = (
        '<?xml version="1.0" encoding="UTF-8"?><Plate><Rows>8</Rows><Columns>12</Columns>'
        '<PassiveReferenceDye>ROX</PassiveReferenceDye>'
        '<FeatureMap><Feature><Id>sample</Id></Feature>'
        '<FeatureValue><Index>0</Index><FeatureItem><Sample><Name>Oligo</Name></Sample></FeatureItem></FeatureValue>'
        '</FeatureMap></Plate>'
    )
    mc_xml = (
        '<?xml version="1.0" encoding="UTF-8"?><MulticomponentData><TCStageFlags>[3]</TCStageFlags>'
        '<DyeData WellIndex="0"><DyeList>[FAM, ROX]</DyeList></DyeData>'
        '<SignalData WellIndex="0"><ChannelData>[12345.0]</ChannelData><ChannelData>[10000.0]</ChannelData></SignalData>'
        '</MulticomponentData>'
    )
    with zipfile.ZipFile(eds, "w") as zf:
        zf.writestr("apldbio/sds/experiment.xml", exp_xml)
        zf.writestr("apldbio/sds/plate_setup.xml", plate_xml)
        zf.writestr("apldbio/sds/multicomponentdata.xml", mc_xml)

    meta, recs = parse_oligo_fluor_eds(eds)
    assert meta["active_dyes"] == ["FAM"]
    assert recs[0]["Dye"] == "FAM"
    df_w = assign_plate_qc(pd.DataFrame(recs))
    summary = summarize_oligo_fluorescence(df_w, has_quencher=False)
    comp = build_cross_stage_comparison(df_w, summary, has_quencher=False)
    md = build_oligo_markdown("b", "2026-12-14", "T", "Op", meta, {}, [], [], "10 uL", df_w, summary, comp, has_quencher=False, has_n3=False, plot_paths={})
    assert "FAM / ROX" in md


def test_multiplex_well_assignments_v2_and_v1(tmp_path):
    v2_eds = tmp_path / "14-12-2026 - V2Multiplex.eds"
    with zipfile.ZipFile(v2_eds, "w") as zf:
        zf.writestr("summary.json", json.dumps({"name": "V2Mux", "blockType": "BLOCK_96W"}))
        zf.writestr("setup/run_method.json", json.dumps({
            "stages": [{"type": "HOLD", "repeat": 1, "steps": [{"ramp": {"temperature": 25.0}, "hold": {"duration": 60, "collectionProfile": {"processing": "QUANT"}}}]}],
        }))
        zf.writestr("setup/plate_setup.json", json.dumps({
            "blockType": "BLOCK_96W",
            "passiveReference": "ROX",
            "targets": [{"name": "T1", "reporter": "FAM"}, {"name": "T2", "reporter": "VIC"}],
            "samples": [{"name": "Oligo"}],
            "wells": [{"index": 0, "sampleName": "Oligo", "targetAssignments": [{"targetName": "T1"}, {"targetName": "T2"}]}],
        }))
        zf.writestr("primary/multicomponent_data.json", json.dumps({
            "collectionPoints": [{"stage": 1, "step": 1, "cycle": 1, "point": 1}],
            "wellData": [{
                "wellIndex": 0,
                "temperatures": [25.0],
                "dyeData": [
                    {"dyeName": "FAM", "fluorescences": [1100.0]},
                    {"dyeName": "VIC", "fluorescences": [2200.0]},
                    {"dyeName": "ROX", "fluorescences": [100.0]},
                ],
            }],
        }))

    meta_v2, recs_v2 = parse_oligo_fluor_eds(v2_eds)
    assert meta_v2["active_dyes"] == ["FAM", "VIC"]
    assert [(r["Target"], r["Dye"], r["Signal"]) for r in recs_v2] == [
        ("T1", "FAM", 1100.0),
        ("T2", "VIC", 2200.0),
    ]

    v1_eds = tmp_path / "14-12-2026 - V1Multiplex.eds"
    exp_xml = '<?xml version="1.0" encoding="UTF-8"?><Experiment><Name>V1Mux</Name></Experiment>'
    plate_xml = (
        '<?xml version="1.0" encoding="UTF-8"?><Plate><Rows>8</Rows><Columns>12</Columns>'
        '<PassiveReferenceDye>ROX</PassiveReferenceDye>'
        '<FeatureMap><Feature><Id>sample</Id></Feature>'
        '<FeatureValue><Index>0</Index><FeatureItem><Sample><Name>Oligo</Name></Sample></FeatureItem></FeatureValue>'
        '</FeatureMap>'
        '<FeatureMap><Feature><Id>detector-task</Id></Feature>'
        '<FeatureValue><Index>0</Index><FeatureItem><DetectorTaskList>'
        '<DetectorTask><Detector><Name>T1</Name><Reporter>FAM</Reporter></Detector></DetectorTask>'
        '<DetectorTask><Detector><Name>T2</Name><Reporter>VIC</Reporter></Detector></DetectorTask>'
        '</DetectorTaskList></FeatureItem></FeatureValue>'
        '</FeatureMap></Plate>'
    )
    mc_xml = (
        '<?xml version="1.0" encoding="UTF-8"?><MulticomponentData><TCStageFlags>[3]</TCStageFlags>'
        '<DyeData WellIndex="0"><DyeList>[FAM, VIC, ROX]</DyeList></DyeData>'
        '<SignalData WellIndex="0"><ChannelData>[3300.0]</ChannelData><ChannelData>[4400.0]</ChannelData><ChannelData>[100.0]</ChannelData></SignalData>'
        '</MulticomponentData>'
    )
    with zipfile.ZipFile(v1_eds, "w") as zf:
        zf.writestr("apldbio/sds/experiment.xml", exp_xml)
        zf.writestr("apldbio/sds/plate_setup.xml", plate_xml)
        zf.writestr("apldbio/sds/multicomponentdata.xml", mc_xml)

    meta_v1, recs_v1 = parse_oligo_fluor_eds(v1_eds)
    assert meta_v1["active_dyes"] == ["FAM", "VIC"]
    assert [(r["Target"], r["Dye"], r["Signal"]) for r in recs_v1] == [
        ("T1", "FAM", 3300.0),
        ("T2", "VIC", 4400.0),
    ]


def test_unanalysed_v2_qpcr_with_cycling_or_melt_not_classified_as_oligo(tmp_path):
    cyc_eds = tmp_path / "14-12-2026 - UnanalysedV2PCR.eds"
    with zipfile.ZipFile(cyc_eds, "w") as zf:
        zf.writestr("summary.json", json.dumps({"name": "PCR", "blockType": "BLOCK_96W"}))
        zf.writestr("setup/run_method.json", json.dumps({
            "stages": [{"type": None, "repeat": 40, "steps": [{"ramp": {"temperature": 60.0}, "hold": {"duration": 30, "collectionProfile": {"processing": "QUANT"}}}]}],
        }))
        zf.writestr("primary/multicomponent_data.json", json.dumps({"wellData": []}))
    assert is_oligo_fluorescence_eds(cyc_eds) is False

    melt_eds = tmp_path / "14-12-2026 - UnanalysedV2Melt.eds"
    with zipfile.ZipFile(melt_eds, "w") as zf:
        zf.writestr("summary.json", json.dumps({"name": "Melt", "blockType": "BLOCK_96W"}))
        zf.writestr("setup/run_method.json", json.dumps({
            "stages": [{"type": None, "repeat": 1, "steps": [{"ramp": {"temperature": 95.0, "collectionProfile": {"collectionMode": "CONTINUOUS"}}, "hold": {"duration": 15}}]}],
        }))
        zf.writestr("primary/multicomponent_data.json", json.dumps({"wellData": []}))
    assert is_oligo_fluorescence_eds(melt_eds) is False

    cp_eds = tmp_path / "14-12-2026 - UnanalysedV2CollectionPoints.eds"
    with zipfile.ZipFile(cp_eds, "w") as zf:
        zf.writestr("summary.json", json.dumps({"name": "CP", "blockType": "BLOCK_96W"}))
        zf.writestr("primary/multicomponent_data.json", json.dumps({
            "collectionPoints": [{"stage": 2, "step": 2, "cycle": 2, "point": 1}],
            "wellData": [],
        }))
    assert is_oligo_fluorescence_eds(cp_eds) is False


def test_v2_rejects_non_integer_and_bool_well_indices(tmp_path):
    for bad_key, mc_idx, setup_idx in (("wellIndex", 1.9, 0), ("setup", 0, True)):
        eds = tmp_path / f"14-12-2026 - BadIdx_{bad_key}.eds"
        with zipfile.ZipFile(eds, "w") as zf:
            zf.writestr("summary.json", json.dumps({"name": "BadIdx", "blockType": "BLOCK_96W"}))
            zf.writestr("setup/plate_setup.json", json.dumps({
                "blockType": "BLOCK_96W",
                "targets": [{"name": "P1", "reporter": "FAM"}],
                "wells": [{"index": setup_idx, "sampleName": "Oligo", "targetAssignments": [{"targetName": "P1"}]}],
            }))
            zf.writestr("primary/multicomponent_data.json", json.dumps({
                "wellData": [{"wellIndex": mc_idx, "dyeData": [{"dyeName": "FAM", "fluorescences": [100.0]}]}],
            }))
        with pytest.raises(InputError, match="expected integer"):
            parse_oligo_fluor_eds(eds)


def test_v1_melt_only_export_not_classified_as_oligo(tmp_path):
    melt_flag_eds = tmp_path / "14-12-2026 - V1MeltFlag.eds"
    with zipfile.ZipFile(melt_flag_eds, "w") as zf:
        zf.writestr("apldbio/sds/multicomponentdata.xml", "<MulticomponentData><TCStageFlags>[4]</TCStageFlags></MulticomponentData>")
    assert is_oligo_fluorescence_eds(melt_flag_eds) is False

    melt_tc_eds = tmp_path / "14-12-2026 - V1MeltTC.eds"
    with zipfile.ZipFile(melt_tc_eds, "w") as zf:
        zf.writestr("apldbio/sds/multicomponentdata.xml", "<MulticomponentData><TCStageFlags>[3]</TCStageFlags></MulticomponentData>")
        zf.writestr("apldbio/sds/tcprotocol.xml", "<TCProtocol><TCStage><StageFlag>MELTCURVE</StageFlag><NumOfRepetitions>1</NumOfRepetitions></TCStage></TCProtocol>")
    assert is_oligo_fluorescence_eds(melt_tc_eds) is False


def test_explicit_parse_rejects_v2_cycling_or_melt(tmp_path):
    cyc_eds = tmp_path / "14-12-2026 - ExplicitPCR.eds"
    with zipfile.ZipFile(cyc_eds, "w") as zf:
        zf.writestr("summary.json", json.dumps({"name": "PCR", "blockType": "BLOCK_96W"}))
        zf.writestr("setup/run_method.json", json.dumps({
            "stages": [{"type": None, "repeat": 40, "steps": [{"ramp": {"temperature": 60.0}, "hold": {"duration": 30, "collectionProfile": {"processing": "QUANT"}}}]}],
        }))
        zf.writestr("primary/multicomponent_data.json", json.dumps({"wellData": []}))
    with pytest.raises(InputError, match="cycling or continuous melt"):
        parse_oligo_fluor_eds(cyc_eds)


def test_v2_out_of_order_collection_points_matched_by_stage_step(tmp_path):
    eds = tmp_path / "14-12-2026 - OutOfOrderCP.eds"
    with zipfile.ZipFile(eds, "w") as zf:
        zf.writestr("summary.json", json.dumps({"name": "OOOCP", "blockType": "BLOCK_96W"}))
        zf.writestr("setup/run_method.json", json.dumps({
            "stages": [
                {"type": "HOLD", "repeat": 1, "steps": [{"ramp": {"temperature": 25.0}, "hold": {"duration": 60, "collectionProfile": {"processing": "QUANT"}}}]},
                {"type": "POST_READ", "repeat": 1, "steps": [{"ramp": {"temperature": 50.0}, "hold": {"duration": 60, "collectionProfile": {"processing": "QUANT"}}}]},
            ],
        }))
        zf.writestr("setup/plate_setup.json", json.dumps({
            "blockType": "BLOCK_96W",
            "targets": [{"name": "P1", "reporter": "FAM"}],
            "wells": [{"index": 0, "sampleName": "Oligo", "targetAssignments": [{"targetName": "P1"}]}],
        }))
        zf.writestr("primary/multicomponent_data.json", json.dumps({
            "collectionPoints": [
                {"stage": 2, "step": 1, "cycle": 1, "point": 1},
                {"stage": 1, "step": 1, "cycle": 1, "point": 1},
            ],
            "wellData": [{"wellIndex": 0, "temperatures": [50.0, 25.0], "dyeData": [{"dyeName": "FAM", "fluorescences": [200.0, 100.0]}]}],
        }))

    _, recs = parse_oligo_fluor_eds(eds)
    assert [(r["Temp_C"], r["Signal"]) for r in recs] == [(25.0, 100.0), (50.0, 200.0)]


def test_v1_empty_channel_data_preserves_assigned_wells(tmp_path):
    eds = tmp_path / "14-12-2026 - V1EmptyChan.eds"
    exp_xml = '<?xml version="1.0" encoding="UTF-8"?><Experiment><Name>V1Empty</Name></Experiment>'
    plate_xml = (
        '<?xml version="1.0" encoding="UTF-8"?><Plate><Rows>8</Rows><Columns>12</Columns>'
        '<PassiveReferenceDye>ROX</PassiveReferenceDye>'
        '<FeatureMap><Feature><Id>sample</Id></Feature>'
        '<FeatureValue><Index>0</Index><FeatureItem><Sample><Name>Oligo</Name></Sample></FeatureItem></FeatureValue>'
        '</FeatureMap></Plate>'
    )
    mc_xml = (
        '<?xml version="1.0" encoding="UTF-8"?><MulticomponentData><TCStageFlags>[3, 3]</TCStageFlags>'
        '<DyeData WellIndex="0"><DyeList>[FAM, ROX]</DyeList></DyeData>'
        '<SignalData WellIndex="0"><ChannelData>[]</ChannelData><ChannelData>[]</ChannelData></SignalData>'
        '</MulticomponentData>'
    )
    with zipfile.ZipFile(eds, "w") as zf:
        zf.writestr("apldbio/sds/experiment.xml", exp_xml)
        zf.writestr("apldbio/sds/plate_setup.xml", plate_xml)
        zf.writestr("apldbio/sds/multicomponentdata.xml", mc_xml)

    meta, recs = parse_oligo_fluor_eds(eds)
    assert meta["total_timepoints"] == 2
    assert len(recs) == 2
    df = assign_plate_qc(pd.DataFrame(recs))
    assert list(df["QC_Flag"]) == ["MISSING_SIGNAL", "MISSING_SIGNAL"]


def test_multiplex_heatmap_separates_panels_by_dye(tmp_path):
    from qpcr_pipeline.oligo_fluor_plotting import plot_plate_qc_heatmap
    df = pd.DataFrame([
        {"Well_Index": 0, "Dye": "FAM", "Read_Index": 0, "Signal": 1000.0},
        {"Well_Index": 0, "Dye": "VIC", "Read_Index": 0, "Signal": 5000.0},
    ])
    plot_plate_qc_heatmap(df, 8, 12, tmp_path, tmp_path, "mux")
    svg_txt = (tmp_path / "mux - Plate_QC_Heatmap.svg").read_text(encoding="utf-8")
    assert "FAM (log10 RFU)" in svg_txt
    assert "VIC (log10 RFU)" in svg_txt


def test_explicit_parse_rejects_v1_cycling_or_melt(tmp_path):
    melt_eds = tmp_path / "14-12-2026 - V1ExplicitMelt.eds"
    with zipfile.ZipFile(melt_eds, "w") as zf:
        zf.writestr("apldbio/sds/experiment.xml", "<Experiment><Name>M</Name></Experiment>")
        zf.writestr("apldbio/sds/plate_setup.xml", "<Plate><Rows>8</Rows><Columns>12</Columns></Plate>")
        zf.writestr("apldbio/sds/multicomponentdata.xml", "<MulticomponentData><TCStageFlags>[3, 4]</TCStageFlags></MulticomponentData>")
    with pytest.raises(InputError, match="melt stage flags"):
        parse_oligo_fluor_eds(melt_eds)

    cyc_eds = tmp_path / "14-12-2026 - V1ExplicitCyc.eds"
    with zipfile.ZipFile(cyc_eds, "w") as zf:
        zf.writestr("apldbio/sds/experiment.xml", "<Experiment><Name>C</Name></Experiment>")
        zf.writestr("apldbio/sds/plate_setup.xml", "<Plate><Rows>8</Rows><Columns>12</Columns></Plate>")
        zf.writestr("apldbio/sds/multicomponentdata.xml", "<MulticomponentData><TCStageFlags>[3]</TCStageFlags></MulticomponentData>")
        zf.writestr("apldbio/sds/tcprotocol.xml", "<TCProtocol><TCStage><StageFlag>CYCLING</StageFlag><NumOfRepetitions>40</NumOfRepetitions></TCStage></TCProtocol>")
    with pytest.raises(InputError, match="cycling or melt"):
        parse_oligo_fluor_eds(cyc_eds)

    cyc_one_eds = tmp_path / "14-12-2026 - V1ExplicitCycOne.eds"
    with zipfile.ZipFile(cyc_one_eds, "w") as zf:
        zf.writestr("apldbio/sds/experiment.xml", "<Experiment><Name>C1</Name></Experiment>")
        zf.writestr("apldbio/sds/plate_setup.xml", "<Plate><Rows>8</Rows><Columns>12</Columns></Plate>")
        zf.writestr("apldbio/sds/multicomponentdata.xml", "<MulticomponentData><TCStageFlags>[3]</TCStageFlags></MulticomponentData>")
        zf.writestr("apldbio/sds/tcprotocol.xml", "<TCProtocol><TCStage><StageFlag>CYCLING</StageFlag><NumOfRepetitions>1</NumOfRepetitions></TCStage></TCProtocol>")
    assert is_oligo_fluorescence_eds(cyc_one_eds) is False
    with pytest.raises(InputError, match="cycling or melt"):
        parse_oligo_fluor_eds(cyc_one_eds)


def test_v1_partial_channel_data_uses_tcstageflags_lower_bound(tmp_path):
    eds = tmp_path / "14-12-2026 - V1PartialChan.eds"
    exp_xml = '<?xml version="1.0" encoding="UTF-8"?><Experiment><Name>V1Part</Name></Experiment>'
    plate_xml = (
        '<?xml version="1.0" encoding="UTF-8"?><Plate><Rows>8</Rows><Columns>12</Columns>'
        '<PassiveReferenceDye>ROX</PassiveReferenceDye>'
        '<FeatureMap><Feature><Id>sample</Id></Feature>'
        '<FeatureValue><Index>0</Index><FeatureItem><Sample><Name>Oligo</Name></Sample></FeatureItem></FeatureValue>'
        '</FeatureMap></Plate>'
    )
    mc_xml = (
        '<?xml version="1.0" encoding="UTF-8"?><MulticomponentData><TCStageFlags>[3, 3]</TCStageFlags>'
        '<DyeData WellIndex="0"><DyeList>[FAM, ROX]</DyeList></DyeData>'
        '<SignalData WellIndex="0"><ChannelData>[500.0]</ChannelData><ChannelData>[100.0]</ChannelData></SignalData>'
        '</MulticomponentData>'
    )
    with zipfile.ZipFile(eds, "w") as zf:
        zf.writestr("apldbio/sds/experiment.xml", exp_xml)
        zf.writestr("apldbio/sds/plate_setup.xml", plate_xml)
        zf.writestr("apldbio/sds/multicomponentdata.xml", mc_xml)

    meta, recs = parse_oligo_fluor_eds(eds)
    assert meta["total_timepoints"] == 2
    assert len(recs) == 2
    assert recs[0]["Signal"] == 500.0 and np.isnan(recs[1]["Signal"])


def test_single_replicate_sd_is_nan(tmp_path):
    from qpcr_pipeline.oligo_fluor_plotting import plot_grouped_stages
    df = assign_plate_qc(pd.DataFrame([{
        "Well_Index": 0, "Well": "A1", "Row": "A", "Column": 1, "Target": "P1", "Dye": "FAM",
        "Sample_Name": "Oligo", "Read_Index": 0, "Read_Label": "Read 1", "Read_Short": "R1",
        "Temp_C": 25.0, "Signal": 500.0, "ROX_Signal": 100.0, "Bubble_Found": False, "Assigned": True,
    }]))
    summary = summarize_oligo_fluorescence(df, has_quencher=False)
    assert int(summary["N"].iloc[0]) == 1
    assert np.isnan(summary["SD"].iloc[0])
    assert np.isnan(summary["CV_Pct"].iloc[0])
    plot_grouped_stages(summary, tmp_path, tmp_path, "n1", "Primary", "Single Replicate")
    assert (tmp_path / "n1 - Primary.png").is_file()


def test_v2_missing_multicomponent_json_raises_input_error(tmp_path):
    eds = tmp_path / "14-12-2026 - V2NoMC.eds"
    with zipfile.ZipFile(eds, "w") as zf:
        zf.writestr("summary.json", json.dumps({"name": "NoMC", "blockType": "BLOCK_96W"}))
        zf.writestr("setup/plate_setup.json", json.dumps({"blockType": "BLOCK_96W"}))
    with pytest.raises(InputError, match="multicomponent_data.json"):
        parse_oligo_fluor_eds(eds)


def test_v2_unassigned_multiplex_well_preserves_all_measured_dyes(tmp_path):
    eds = tmp_path / "14-12-2026 - V2UnassignedMux.eds"
    with zipfile.ZipFile(eds, "w") as zf:
        zf.writestr("summary.json", json.dumps({"name": "UnMux", "blockType": "BLOCK_96W"}))
        zf.writestr("setup/plate_setup.json", json.dumps({
            "blockType": "BLOCK_96W",
            "passiveReference": "ROX",
            "wells": [],
        }))
        zf.writestr("primary/multicomponent_data.json", json.dumps({
            "wellData": [{
                "wellIndex": 0,
                "temperatures": [25.0],
                "dyeData": [
                    {"dyeName": "FAM", "fluorescences": [111.0]},
                    {"dyeName": "HEX", "fluorescences": [222.0]},
                    {"dyeName": "ROX", "fluorescences": [50.0]},
                ],
            }],
        }))
    _, recs = parse_oligo_fluor_eds(eds)
    assert [(r["Assigned"], r["Dye"], r["Signal"]) for r in recs] == [
        (False, "FAM", 111.0),
        (False, "HEX", 222.0),
    ]


def test_pptx_comparison_slide_labels_percentage_columns(tmp_path):
    from qpcr_pipeline.oligo_fluor_pptx import build_oligo_pptx
    reads = [
        {"read_index": 0, "label": "Read 1", "short_label": "R1"},
        {"read_index": 1, "label": "Read 2", "short_label": "R2"},
        {"read_index": 2, "label": "Read 3", "short_label": "R3"},
    ]
    df_w = pd.DataFrame([{"Well": "A1", "Target": "P1", "Dye": "FAM", "Sample_Name": "Oligo", "Read_Index": 0, "Signal": 100.0, "Assigned": True}])
    comp_df = pd.DataFrame([{"Target": "P1", "Dye": "FAM", "Sample_Name": "Oligo", "Condition": "Oligo", "r0_Mean": 100.0, "r0_Ratio": 1.0, "r1_Mean": 110.0, "r1_Ratio": 1.1, "r2_Mean": 120.0, "r2_Ratio": 1.2, "Mid_vs_Pre_Pct": 110.0, "Post_vs_Pre_Pct": 120.0, "p_Post_vs_Pre": 0.5}])
    out_pptx = build_oligo_pptx("b", "2026-12-15", "T", "Op", {"reads": reads}, df_w, comp_df, tmp_path, has_quencher=False, has_n3=False, plot_paths={}, stage_plots=[])
    prs = Presentation(str(out_pptx))
    tbl = next(sh.table for sh in prs.slides[2].shapes if sh.has_table)
    headers = [c.text for c in tbl.rows[0].cells]
    assert "R2 vs R1 (%)" in headers
    assert "Post vs Pre (%)" in headers


def test_long_legend_wraps_within_figure_width(tmp_path):
    from qpcr_pipeline.oligo_fluor_plotting import plot_grouped_stages
    rows = []
    for ri in (0, 1):
        for i in range(5):
            rows.append({
                "Read_Index": ri, "Read_Label": f"Read {ri+1}", "Read_Short": f"R{ri+1}",
                "Target": "T1", "Sample_Name": f"S{i}", "Dye": "FAM",
                "Condition": f"Very Long Condition Description Sample Number {i+1}",
                "Mean": 1000.0 + i * 100.0, "SD": 10.0,
            })
    summary = pd.DataFrame(rows)
    png_path = plot_grouped_stages(summary, tmp_path, tmp_path, "wrap", "Stacked", "Title", vertical_stack=True)
    assert png_path.is_file()
    svg_txt = (tmp_path / "wrap - Stacked.svg").read_text(encoding="utf-8")
    assert "Very Long Condition Description Sample Number 5" in svg_txt


def test_n3_max_le_3_marks_only_complete_wells_selected():
    records = [
        {"Well": "A1", "Row": "A", "Column": 1, "Target": "P1", "Dye": "FAM", "Sample_Name": "Oligo", "Read_Index": 0, "Read_Label": "R1", "Read_Short": "R1", "Temp_C": 25.0, "Signal": 100.0, "ROX_Signal": 10.0, "Bubble_Found": False, "Assigned": True},
        {"Well": "A2", "Row": "A", "Column": 2, "Target": "P1", "Dye": "FAM", "Sample_Name": "Oligo", "Read_Index": 0, "Read_Label": "R1", "Read_Short": "R1", "Temp_C": 25.0, "Signal": 100.0, "ROX_Signal": 10.0, "Bubble_Found": False, "Assigned": True},
        {"Well": "A3", "Row": "A", "Column": 3, "Target": "P1", "Dye": "FAM", "Sample_Name": "Oligo", "Read_Index": 0, "Read_Label": "R1", "Read_Short": "R1", "Temp_C": 25.0, "Signal": 100.0, "ROX_Signal": 10.0, "Bubble_Found": False, "Assigned": True},
        {"Well": "A1", "Row": "A", "Column": 1, "Target": "P1", "Dye": "FAM", "Sample_Name": "Oligo", "Read_Index": 1, "Read_Label": "R2", "Read_Short": "R2", "Temp_C": 50.0, "Signal": 200.0, "ROX_Signal": 10.0, "Bubble_Found": False, "Assigned": True},
        {"Well": "A2", "Row": "A", "Column": 2, "Target": "P1", "Dye": "FAM", "Sample_Name": "Oligo", "Read_Index": 1, "Read_Label": "R2", "Read_Short": "R2", "Temp_C": 50.0, "Signal": 200.0, "ROX_Signal": 10.0, "Bubble_Found": False, "Assigned": True},
        {"Well": "A4", "Row": "A", "Column": 4, "Target": "P1", "Dye": "FAM", "Sample_Name": "Oligo", "Read_Index": 1, "Read_Label": "R2", "Read_Short": "R2", "Temp_C": 50.0, "Signal": 200.0, "ROX_Signal": 10.0, "Bubble_Found": False, "Assigned": True},
    ]
    df, _, has_n3 = select_best_n3(assign_plate_qc(pd.DataFrame(records)))
    assert has_n3 is False
    sel_wells = set(df.loc[df["Selected_N3"], "Well"])
    assert sel_wells == {"A1", "A2"}


def test_v1_unassigned_multiplex_well_preserves_all_measured_dyes(tmp_path):
    eds = tmp_path / "14-12-2026 - V1UnassignedMux.eds"
    exp_xml = '<?xml version="1.0" encoding="UTF-8"?><Experiment><Name>V1UnMux</Name></Experiment>'
    plate_xml = '<?xml version="1.0" encoding="UTF-8"?><Plate><Rows>8</Rows><Columns>12</Columns><PassiveReferenceDye>ROX</PassiveReferenceDye></Plate>'
    mc_xml = (
        '<?xml version="1.0" encoding="UTF-8"?><MulticomponentData><TCStageFlags>[3]</TCStageFlags>'
        '<DyeData WellIndex="0"><DyeList>[FAM, HEX, ROX]</DyeList></DyeData>'
        '<SignalData WellIndex="0"><ChannelData>[111.0]</ChannelData><ChannelData>[222.0]</ChannelData><ChannelData>[50.0]</ChannelData></SignalData>'
        '</MulticomponentData>'
    )
    with zipfile.ZipFile(eds, "w") as zf:
        zf.writestr("apldbio/sds/experiment.xml", exp_xml)
        zf.writestr("apldbio/sds/plate_setup.xml", plate_xml)
        zf.writestr("apldbio/sds/multicomponentdata.xml", mc_xml)
    _, recs = parse_oligo_fluor_eds(eds)
    assert [(r["Assigned"], r["Dye"], r["Signal"]) for r in recs] == [
        (False, "FAM", 111.0),
        (False, "HEX", 222.0),
    ]

    # Empty <Sample><Name/> FeatureValue must also be treated as unassigned
    plate_empty_sample = (
        '<?xml version="1.0" encoding="UTF-8"?><Plate><Rows>8</Rows><Columns>12</Columns>'
        '<PassiveReferenceDye>ROX</PassiveReferenceDye>'
        '<FeatureMap><Feature><Id>sample</Id></Feature>'
        '<FeatureValue><Index>0</Index><FeatureItem><Sample><Name>   </Name></Sample></FeatureItem></FeatureValue>'
        '</FeatureMap></Plate>'
    )
    with zipfile.ZipFile(eds, "w") as zf:
        zf.writestr("apldbio/sds/experiment.xml", exp_xml)
        zf.writestr("apldbio/sds/plate_setup.xml", plate_empty_sample)
        zf.writestr("apldbio/sds/multicomponentdata.xml", mc_xml)
    _, recs_empty = parse_oligo_fluor_eds(eds)
    assert [(r["Assigned"], r["Dye"], r["Signal"]) for r in recs_empty] == [
        (False, "FAM", 111.0),
        (False, "HEX", 222.0),
    ]


def test_latex_stage_tables_chunk_large_runs():
    from qpcr_pipeline.oligo_fluor_reports import _split_tables_tex
    df = pd.DataFrame([
        {
            "Read_Index": 0, "Read_Label": "Read 1: 25 °C", "Dye": "FAM", "Target": "T1",
            "Sample_Name": f"S{i}", "Condition": f"S{i}", "N": 1, "Mean": 100.0 + i,
            "SD": np.nan, "CV_Pct": np.nan, "Ratio_vs_Oligo": 1.0, "Delta_vs_Oligo": 0.0,
        }
        for i in range(40)
    ])
    tex = _split_tables_tex(df, has_quencher=False)
    assert tex.count("\\begin{table}[H]") == 2
    assert "(cont. 2/2)" in tex


def test_latex_figures_constrain_height_and_keep_aspect_ratio(tmp_path, monkeypatch):
    from qpcr_pipeline import oligo_fluor_reports
    captured = {}
    monkeypatch.setattr(oligo_fluor_reports, "compile_tex_to_pdf", lambda b, tex, *a, **kw: captured.setdefault("tex", tex))
    df_w = pd.DataFrame([{"Well": "A1", "Target": "P1", "Sample_Name": "S1", "Condition": "S1", "Read_Label": "R1", "Signal": 100.0, "QC_Flag": "OK", "Assigned": True, "Read_Index": 0}])
    df_s = pd.DataFrame([{"Target": "P1", "Dye": "FAM", "Sample_Name": "S1", "Condition": "S1", "Read_Index": 0, "Read_Label": "R1", "Read_Short": "R1", "Temp_C": 25.0, "N": 1, "Mean": 100.0, "SD": np.nan, "CV_Pct": np.nan, "Ratio_vs_Oligo": 1.0, "Delta_vs_Oligo": 0.0}])
    oligo_fluor_reports.build_oligo_latex_and_pdf(
        "b", "2026-12-15", "T", "Op", {"reads": [{"read_index": 0, "label": "R1"}]},
        [], [], "10 uL", df_w, df_s, tmp_path, tmp_path,
        has_quencher=False, plot_paths={"combined_primary": tmp_path / "p.png"},
    )
    assert "width=0.95\\textwidth,height=0.78\\textheight,keepaspectratio" in captured["tex"]


def test_pptx_comparison_table_paginates_large_runs(tmp_path):
    from qpcr_pipeline.oligo_fluor_pptx import build_oligo_pptx
    reads = [{"read_index": 0, "label": "Read 1", "short_label": "R1"}]
    df_w = pd.DataFrame([{"Well": "A1", "Target": "P1", "Dye": "FAM", "Sample_Name": "S0", "Read_Index": 0, "Signal": 100.0, "Assigned": True}])
    comp_df = pd.DataFrame([
        {"Target": "P1", "Dye": "FAM", "Sample_Name": f"S{i}", "Condition": f"S{i}", "r0_Mean": 100.0 + i, "r0_Ratio": 1.0}
        for i in range(15)
    ])
    out_pptx = build_oligo_pptx("b", "2026-12-15", "T", "Op", {"reads": reads}, df_w, comp_df, tmp_path, has_quencher=False, has_n3=False, plot_paths={}, stage_plots=[])
    prs = Presentation(str(out_pptx))
    # Title, Setup, + 2 Comparison slides = 4 slides
    assert len(prs.slides) == 4
    t1 = next(sh.table for sh in prs.slides[2].shapes if sh.has_table)
    t2 = next(sh.table for sh in prs.slides[3].shapes if sh.has_table)
    assert len(t1.rows) == 11  # header + 10 rows
    assert len(t2.rows) == 6   # header + 5 rows


def test_n3_truncated_search_flagged_as_approximate():
    records = [
        {
            "Well": f"A{i+1}", "Row": "A", "Column": i + 1, "Target": "P1", "Dye": "FAM",
            "Sample_Name": "Oligo", "Read_Index": 0, "Read_Label": "R1", "Read_Short": "R1",
            "Temp_C": 25.0, "Signal": 100.0 + i, "ROX_Signal": 10.0, "Bubble_Found": False, "Assigned": True,
        }
        for i in range(33)
    ]
    df, _, has_n3 = select_best_n3(assign_plate_qc(pd.DataFrame(records)))
    assert has_n3 is True
    assert bool(df["N3_Search_Truncated"].all()) is True


def test_bubble_flagged_well_excluded_from_summary_n3_comparison_and_usable_count(tmp_path):
    from qpcr_pipeline.oligo_fluor_pptx import build_oligo_pptx
    records = [
        {"Well": f"A{i+1}", "Row": "A", "Column": i + 1, "Target": "P1", "Dye": "FAM", "Sample_Name": "Oligo",
         "Read_Index": 0, "Read_Label": "R1", "Read_Short": "R1", "Temp_C": 25.0,
         "Signal": 1000.0 if i == 3 else 100.0, "ROX_Signal": 10.0,
         "Bubble_Found": (i == 3), "Assigned": True}
        for i in range(4)
    ]
    df = assign_plate_qc(pd.DataFrame(records))
    df, _, has_n3 = select_best_n3(df)
    assert has_n3 is False  # only 3 usable wells remain after excluding BUBBLE well A4
    assert not bool(df.loc[df["Well"] == "A4", "Selected_N3"].iloc[0])
    summary = summarize_oligo_fluorescence(df, has_quencher=False)
    assert int(summary["N"].iloc[0]) == 3
    assert summary["Mean"].iloc[0] == pytest.approx(100.0)
    out_pptx = build_oligo_pptx("b", "2026-12-15", "T", "Op", {"reads": [{"read_index": 0, "label": "R1", "short_label": "R1"}]}, df, pd.DataFrame(), tmp_path, has_quencher=False, has_n3=False, plot_paths={}, stage_plots=[])
    prs = Presentation(str(out_pptx))
    assert "Primary (n = 3)" in prs.slides[0].shapes[0].text_frame.text


def test_v2_conflicting_collection_points_raises_input_error(tmp_path):
    eds = tmp_path / "14-12-2026 - BadCP.eds"
    with zipfile.ZipFile(eds, "w") as zf:
        zf.writestr("summary.json", json.dumps({"name": "BadCP", "blockType": "BLOCK_96W"}))
        zf.writestr("setup/run_method.json", json.dumps({
            "stages": [
                {"type": "HOLD", "repeat": 1, "steps": [{"ramp": {"temperature": 25.0}, "hold": {"duration": 60, "collectionProfile": {"processing": "QUANT"}}}]},
                {"type": "POST_READ", "repeat": 1, "steps": [{"ramp": {"temperature": 50.0}, "hold": {"duration": 60, "collectionProfile": {"processing": "QUANT"}}}]},
            ],
        }))
        zf.writestr("setup/plate_setup.json", json.dumps({
            "blockType": "BLOCK_96W",
            "targets": [{"name": "P1", "reporter": "FAM"}],
            "wells": [{"index": 0, "sampleName": "Oligo", "targetAssignments": [{"targetName": "P1"}]}],
        }))
        zf.writestr("primary/multicomponent_data.json", json.dumps({
            "collectionPoints": [{"stage": 2, "step": 1, "cycle": 1, "point": 1}, {"stage": 2, "step": 99}],
            "wellData": [{"wellIndex": 0, "temperatures": [50.0, 25.0], "dyeData": [{"dyeName": "FAM", "fluorescences": [200.0, 100.0]}]}],
        }))
    with pytest.raises(InputError, match="collectionPoints"):
        parse_oligo_fluor_eds(eds)


def test_v2_segmented_quant_hold_extracted(tmp_path):
    eds = tmp_path / "14-12-2026 - SegQuant.eds"
    with zipfile.ZipFile(eds, "w") as zf:
        zf.writestr("summary.json", json.dumps({"name": "SegQuant", "blockType": "BLOCK_96W"}))
        zf.writestr("setup/run_method.json", json.dumps({
            "stages": [
                {"type": "HOLD", "repeat": 1, "steps": [{"ramp": {"temperature": 25.0}, "hold": {"duration": 60, "collectionProfile": {"processing": "QUANT"}}}]},
                {"type": "POST_READ", "repeat": 1, "steps": [{"segments": [{"ramp": {"temperature": 50.0}, "hold": {"duration": 60, "collectionProfile": {"processing": "QUANT"}}}]}]},
            ],
        }))
        zf.writestr("setup/plate_setup.json", json.dumps({
            "blockType": "BLOCK_96W",
            "targets": [{"name": "P1", "reporter": "FAM"}],
            "wells": [{"index": 0, "sampleName": "Oligo", "targetAssignments": [{"targetName": "P1"}]}],
        }))
        zf.writestr("primary/multicomponent_data.json", json.dumps({
            "collectionPoints": [
                {"stage": 1, "step": 1, "cycle": 1, "point": 1},
                {"stage": 2, "step": 1, "cycle": 1, "point": 1},
            ],
            "wellData": [{"wellIndex": 0, "temperatures": [25.0, 50.0], "dyeData": [{"dyeName": "FAM", "fluorescences": [100.0, 200.0]}]}],
        }))
    meta, recs = parse_oligo_fluor_eds(eds)
    assert meta["total_timepoints"] == 2
    assert [(r["Temp_C"], r["Signal"]) for r in recs] == [(25.0, 100.0), (50.0, 200.0)]


def test_v2_empty_setup_well_object_not_marked_assigned(tmp_path):
    eds = tmp_path / "14-12-2026 - EmptySetupWell.eds"
    with zipfile.ZipFile(eds, "w") as zf:
        zf.writestr("summary.json", json.dumps({"name": "EmptyW", "blockType": "BLOCK_96W"}))
        zf.writestr("setup/plate_setup.json", json.dumps({
            "blockType": "BLOCK_96W",
            "wells": [{"index": 0}],
        }))
        zf.writestr("primary/multicomponent_data.json", json.dumps({
            "wellData": [{"wellIndex": 0, "temperatures": [25.0], "dyeData": [{"dyeName": "FAM", "fluorescences": [123.0]}]}],
        }))
    _, recs = parse_oligo_fluor_eds(eds)
    assert len(recs) == 1
    assert recs[0]["Assigned"] is False
    assert recs[0]["Dye"] == "FAM"
    assert recs[0]["Signal"] == 123.0


def test_v2_multiple_unresolved_targets_do_not_share_single_channel(tmp_path):
    eds = tmp_path / "14-12-2026 - MultiUnres.eds"
    with zipfile.ZipFile(eds, "w") as zf:
        zf.writestr("summary.json", json.dumps({"name": "MultiUnres", "blockType": "BLOCK_96W"}))
        zf.writestr("setup/plate_setup.json", json.dumps({
            "blockType": "BLOCK_96W",
            "wells": [{"index": 0, "sampleName": "Oligo", "targetAssignments": [{"targetName": "T1"}, {"targetName": "T2"}]}],
        }))
        zf.writestr("primary/multicomponent_data.json", json.dumps({
            "wellData": [{"wellIndex": 0, "temperatures": [25.0], "dyeData": [{"dyeName": "FAM", "fluorescences": [100.0]}]}],
        }))
    meta, recs = parse_oligo_fluor_eds(eds)
    assert [(r["Target"], r["Dye"]) for r in recs] == [("T1", "Unresolved"), ("T2", "Unresolved")]
    assert any("Unresolved reporter dye" in w for w in meta["warnings"])

    # T1 has FAM, T2 has no reporter, and only FAM is measured -> T2 must remain Unresolved
    eds_mixed = tmp_path / "14-12-2026 - MixedUnres.eds"
    with zipfile.ZipFile(eds_mixed, "w") as zf:
        zf.writestr("summary.json", json.dumps({"name": "MixedUnres", "blockType": "BLOCK_96W"}))
        zf.writestr("setup/plate_setup.json", json.dumps({
            "blockType": "BLOCK_96W",
            "targets": [{"name": "T1", "reporter": "FAM"}],
            "wells": [{"index": 0, "sampleName": "Oligo", "targetAssignments": [{"targetName": "T1"}, {"targetName": "T2"}]}],
        }))
        zf.writestr("primary/multicomponent_data.json", json.dumps({
            "wellData": [{"wellIndex": 0, "temperatures": [25.0], "dyeData": [{"dyeName": "FAM", "fluorescences": [100.0]}]}],
        }))
    _, recs_m = parse_oligo_fluor_eds(eds_mixed)
    assert [(r["Target"], r["Dye"]) for r in recs_m] == [("T1", "FAM"), ("T2", "Unresolved")]


def test_v1_tcstageflags_1_single_hold_auto_dispatches_and_parses(tmp_path):
    eds = tmp_path / "14-12-2026 - V1HoldFlag1.eds"
    with zipfile.ZipFile(eds, "w") as zf:
        zf.writestr("apldbio/sds/experiment.xml", "<Experiment><Name>V1H1</Name></Experiment>")
        zf.writestr("apldbio/sds/plate_setup.xml", (
            '<?xml version="1.0" encoding="UTF-8"?><Plate><Rows>8</Rows><Columns>12</Columns>'
            '<PassiveReferenceDye>ROX</PassiveReferenceDye>'
            '<FeatureMap><Feature><Id>sample</Id></Feature>'
            '<FeatureValue><Index>0</Index><FeatureItem><Sample><Name>Oligo</Name></Sample></FeatureItem></FeatureValue>'
            '</FeatureMap></Plate>'
        ))
        zf.writestr("apldbio/sds/tcprotocol.xml", "<TCProtocol><TCStage><StageFlag>HOLD</StageFlag><NumOfRepetitions>1</NumOfRepetitions></TCStage></TCProtocol>")
        zf.writestr("apldbio/sds/multicomponentdata.xml", (
            '<?xml version="1.0" encoding="UTF-8"?><MulticomponentData><TCStageFlags>[1]</TCStageFlags>'
            '<DyeData WellIndex="0"><DyeList>[FAM, ROX]</DyeList></DyeData>'
            '<SignalData WellIndex="0"><ChannelData>[777.0]</ChannelData><ChannelData>[100.0]</ChannelData></SignalData>'
            '</MulticomponentData>'
        ))
    assert is_oligo_fluorescence_eds(eds) is True
    meta, recs = parse_oligo_fluor_eds(eds)
    assert meta["total_timepoints"] == 1
    assert len(recs) == 1
    assert recs[0]["Dye"] == "FAM" and recs[0]["Signal"] == 777.0


def test_grouped_bar_positions_contiguous_and_centered_across_unequal_groups(monkeypatch, tmp_path):
    from qpcr_pipeline import oligo_fluor_plotting
    rows = []
    # Group A: 2 series (Shared, A_only); Group B: 4 series (Shared, B1, B2, B3); Group C: 1 series (C_only)
    group_defs = [
        ("GrpA", ["Shared", "A_only"]),
        ("GrpB", ["Shared", "B1", "B2", "B3"]),
        ("GrpC", ["C_only"]),
    ]
    for ri in (0, 1, 2):
        for tgt, conds in group_defs:
            for j, c in enumerate(conds):
                rows.append({
                    "Read_Index": ri, "Read_Label": f"Read {ri + 1}", "Read_Short": f"R{ri + 1}",
                    "Target": tgt, "Sample_Name": c, "Dye": "FAM", "Condition": c,
                    "Mean": 100.0 + j * 10.0, "SD": 5.0,
                })
    summary = pd.DataFrame(rows)
    captured = []
    monkeypatch.setattr(oligo_fluor_plotting, "save_dual", lambda fig, *a, **kw: (captured.append(fig), tmp_path / "out.png")[-1])
    oligo_fluor_plotting.plot_grouped_stages(summary, tmp_path, tmp_path, "b", "s", "T", vertical_stack=True)
    fig = captured[0]

    expected_pairs = sum(len(conds) for _, conds in group_defs)
    all_widths = set()
    panel_series_colors = []

    for ax in fig.axes:
        ticks = ax.get_xticks()
        patches = list(ax.patches)
        # 4. Number of bars equals existing (group, series) pairs; no zero-height placeholders or extra text labels
        assert len(patches) == expected_pairs
        assert all(p.get_height() > 0 for p in patches)
        assert len(ax.texts) == expected_pairs

        for p in patches:
            all_widths.add(round(p.get_width(), 9))
        # 3. All bars share one width across groups and panels
        assert len(all_widths) == 1
        w = next(iter(all_widths))

        for t_idx, (_tgt, conds) in enumerate(group_defs):
            grp_patches = sorted(
                [p for p in patches if abs((p.get_x() + p.get_width() / 2.0) - ticks[t_idx]) < 0.5],
                key=lambda p: p.get_x(),
            )
            assert len(grp_patches) == len(conds)
            centres = [p.get_x() + p.get_width() / 2.0 for p in grp_patches]
            # 1. Adjacent bar centres differ by exactly one bar width (no gaps)
            for c0, c1 in zip(centres, centres[1:]):
                assert (c1 - c0) == pytest.approx(w, abs=1e-9)
            # 2. Mean of a group's bar centres equals its tick position
            assert np.mean(centres) == pytest.approx(ticks[t_idx], abs=1e-9)

        # 6. Shared series appears in GrpA and GrpB with identical colour
        grp_a_first = min([p for p in patches if abs((p.get_x() + p.get_width() / 2.0) - ticks[0]) < 0.5], key=lambda p: p.get_x())
        grp_b_first = min([p for p in patches if abs((p.get_x() + p.get_width() / 2.0) - ticks[1]) < 0.5], key=lambda p: p.get_x())
        assert grp_a_first.get_facecolor() == grp_b_first.get_facecolor()
        panel_series_colors.append([p.get_facecolor() for p in sorted(patches, key=lambda p: p.get_x())])

    # 5. Series order and colour identical across panels; legend lists every series once
    assert all(cols == panel_series_colors[0] for cols in panel_series_colors)
    leg_labels = [t.get_text() for t in fig.legends[0].get_texts()]
    assert leg_labels == ["Shared", "A_only", "B1", "B2", "B3", "C_only"]
    plt.close(fig)


def test_v2_invalid_json_container_types_handled_cleanly(tmp_path):
    eds = tmp_path / "14-12-2026 - BadStages.eds"
    with zipfile.ZipFile(eds, "w") as zf:
        zf.writestr("summary.json", json.dumps({"name": "Bad", "blockType": "BLOCK_96W"}))
        zf.writestr("setup/run_method.json", json.dumps({"stages": 1}))
        zf.writestr("primary/multicomponent_data.json", json.dumps({"wellData": []}))
    assert is_oligo_fluorescence_eds(eds) is False
    with pytest.raises(InputError, match="stages"):
        parse_oligo_fluor_eds(eds)

    eds2 = tmp_path / "14-12-2026 - BadWellData.eds"
    with zipfile.ZipFile(eds2, "w") as zf:
        zf.writestr("summary.json", json.dumps({"name": "Bad2", "blockType": "BLOCK_96W"}))
        zf.writestr("primary/multicomponent_data.json", json.dumps({"wellData": [None]}))
    assert is_oligo_fluorescence_eds(eds2) is False
    with pytest.raises(InputError, match="wellData"):
        parse_oligo_fluor_eds(eds2)


def test_v1_multiple_unresolved_targets_do_not_share_single_channel(tmp_path):
    eds = tmp_path / "14-12-2026 - V1MultiUnres.eds"
    exp_xml = '<?xml version="1.0" encoding="UTF-8"?><Experiment><Name>V1MU</Name></Experiment>'
    plate_xml = (
        '<?xml version="1.0" encoding="UTF-8"?><Plate><Rows>8</Rows><Columns>12</Columns>'
        '<FeatureMap><Feature><Id>sample</Id></Feature>'
        '<FeatureValue><Index>0</Index><FeatureItem><Sample><Name>Oligo</Name></Sample></FeatureItem></FeatureValue>'
        '</FeatureMap>'
        '<FeatureMap><Feature><Id>detector-task</Id></Feature>'
        '<FeatureValue><Index>0</Index><FeatureItem><DetectorTaskList>'
        '<DetectorTask><Detector><Name>T1</Name><Reporter></Reporter></Detector></DetectorTask>'
        '<DetectorTask><Detector><Name>T2</Name><Reporter></Reporter></Detector></DetectorTask>'
        '</DetectorTaskList></FeatureItem></FeatureValue>'
        '</FeatureMap></Plate>'
    )
    mc_xml = (
        '<?xml version="1.0" encoding="UTF-8"?><MulticomponentData><TCStageFlags>[3]</TCStageFlags>'
        '<DyeData WellIndex="0"><DyeList>[FAM]</DyeList></DyeData>'
        '<SignalData WellIndex="0"><ChannelData>[100.0]</ChannelData></SignalData>'
        '</MulticomponentData>'
    )
    with zipfile.ZipFile(eds, "w") as zf:
        zf.writestr("apldbio/sds/experiment.xml", exp_xml)
        zf.writestr("apldbio/sds/plate_setup.xml", plate_xml)
        zf.writestr("apldbio/sds/multicomponentdata.xml", mc_xml)
    meta, recs = parse_oligo_fluor_eds(eds)
    assert [(r["Target"], r["Dye"]) for r in recs] == [("T1", "Unresolved"), ("T2", "Unresolved")]
    assert any("Unresolved reporter dye" in w for w in meta["warnings"])


def test_v2_malformed_fluorescence_and_temperature_elements_raise_input_error(tmp_path):
    for field, dye_vals, temp_vals in (
        ("fluorescences", [[100.0]], [25.0]),
        ("temperatures", [100.0], [[25.0]]),
    ):
        eds = tmp_path / f"14-12-2026 - BadElem_{field}.eds"
        with zipfile.ZipFile(eds, "w") as zf:
            zf.writestr("summary.json", json.dumps({"name": "BadElem", "blockType": "BLOCK_96W"}))
            zf.writestr("setup/plate_setup.json", json.dumps({
                "blockType": "BLOCK_96W",
                "targets": [{"name": "P1", "reporter": "FAM"}],
                "wells": [{"index": 0, "sampleName": "Oligo", "targetAssignments": [{"targetName": "P1"}]}],
            }))
            zf.writestr("primary/multicomponent_data.json", json.dumps({
                "wellData": [{"wellIndex": 0, "temperatures": temp_vals, "dyeData": [{"dyeName": "FAM", "fluorescences": dye_vals}]}],
            }))
        with pytest.raises(InputError, match="expected number or null"):
            parse_oligo_fluor_eds(eds)


def test_v1_reporter_inference_records_warning_and_assumption(tmp_path):
    eds = tmp_path / "14-12-2026 - V1Infer.eds"
    exp_xml = '<?xml version="1.0" encoding="UTF-8"?><Experiment><Name>V1Inf</Name></Experiment>'
    plate_xml = (
        '<?xml version="1.0" encoding="UTF-8"?><Plate><Rows>8</Rows><Columns>12</Columns>'
        '<PassiveReferenceDye>ROX</PassiveReferenceDye>'
        '<FeatureMap><Feature><Id>sample</Id></Feature>'
        '<FeatureValue><Index>0</Index><FeatureItem><Sample><Name>Oligo</Name></Sample></FeatureItem></FeatureValue>'
        '</FeatureMap>'
        '<FeatureMap><Feature><Id>detector-task</Id></Feature>'
        '<FeatureValue><Index>0</Index><FeatureItem><DetectorTaskList>'
        '<DetectorTask><Detector><Name>T1</Name><Reporter></Reporter></Detector></DetectorTask>'
        '</DetectorTaskList></FeatureItem></FeatureValue>'
        '</FeatureMap></Plate>'
    )
    mc_xml = (
        '<?xml version="1.0" encoding="UTF-8"?><MulticomponentData><TCStageFlags>[3]</TCStageFlags>'
        '<DyeData WellIndex="0"><DyeList>[FAM, ROX]</DyeList></DyeData>'
        '<SignalData WellIndex="0"><ChannelData>[100.0]</ChannelData><ChannelData>[50.0]</ChannelData></SignalData>'
        '</MulticomponentData>'
    )
    with zipfile.ZipFile(eds, "w") as zf:
        zf.writestr("apldbio/sds/experiment.xml", exp_xml)
        zf.writestr("apldbio/sds/plate_setup.xml", plate_xml)
        zf.writestr("apldbio/sds/multicomponentdata.xml", mc_xml)
    meta, recs = parse_oligo_fluor_eds(eds)
    assert [r["Dye"] for r in recs] == ["FAM"]
    assert any("Inferred single non-passive reporter dye" in w and "A1" in w for w in meta["warnings"])
    assert meta["_sources"]["reporter_inference"] == "assumed:single_non_passive_dye"


def test_provenance_includes_prefixed_assumed_sources(tmp_path):
    from qpcr_pipeline.provenance import build_provenance

    eds = tmp_path / "14-12-2026 - V2Assumed.eds"
    with zipfile.ZipFile(eds, "w") as zf:
        zf.writestr("summary.json", json.dumps({"name": "V2Assumed", "blockType": "BLOCK_96W"}))
        zf.writestr("setup/plate_setup.json", json.dumps({
            "blockType": "BLOCK_96W",
            "passiveReference": "ROX",
            "targets": [{"name": "P1"}],
            "wells": [{"index": 0, "sampleName": "Oligo", "targetAssignments": [{"targetName": "P1"}]}],
        }))
        zf.writestr("setup/run_method.json", json.dumps({
            "stages": [{"type": "HOLD", "steps": [{"temperature": 25.0, "collectionProfile": {"processing": "QUANT"}}]}],
        }))
        zf.writestr("primary/multicomponent_data.json", json.dumps({
            "wellData": [{"wellIndex": 0, "temperatures": [25.0], "dyeData": [
                {"dyeName": "FAM", "fluorescences": [100.0]},
                {"dyeName": "ROX", "fluorescences": [50.0]},
            ]}],
        }))
    meta, _ = parse_oligo_fluor_eds(eds)
    prov = build_provenance(
        pipeline_info={"name": "qpcr-analysis-pipeline", "version": "0.0.0", "git_commit": "abc", "source_sha256": "0" * 64},
        environment_info={"python": "3.15"},
        argv=["qpcr-analyze", str(eds)],
        resolved_args={},
        stage="report",
        operator="Tester",
        operator_source="cli",
        inputs={},
        warnings=[],
        stale_files=[],
        out_root=tmp_path,
        written_files=[],
        run_file_metadata_sources=meta["_sources"],
    )
    assert "reporter_inference" in prov["assumptions"]
    assert "read_order" in prov["assumptions"]
    assert prov["inputs"]["run_file_metadata_sources"]["reporter_inference"] == "assumed:single_non_passive_dye"
    assert prov["inputs"]["run_file_metadata_sources"]["read_order"] == "assumed:run_method_quant_array_order"


def test_cli_cq_source_vendor_not_bypassed_by_auto_and_rejected_in_oligo_mode(tmp_path, monkeypatch, capsys):
    import sys
    from qpcr_pipeline.cli import main

    eds = tmp_path / "14-12-2026 - V1VendorGuard.eds"
    exp_xml = '<?xml version="1.0" encoding="UTF-8"?><Experiment><Name>V1VG</Name></Experiment>'
    plate_xml = (
        '<?xml version="1.0" encoding="UTF-8"?><Plate><Rows>8</Rows><Columns>12</Columns>'
        '<FeatureMap><Feature><Id>sample</Id></Feature>'
        '<FeatureValue><Index>0</Index><FeatureItem><Sample><Name>Oligo</Name></Sample></FeatureItem></FeatureValue>'
        '</FeatureMap></Plate>'
    )
    mc_xml = (
        '<?xml version="1.0" encoding="UTF-8"?><MulticomponentData><TCStageFlags>[3]</TCStageFlags>'
        '<DyeData WellIndex="0"><DyeList>[FAM]</DyeList></DyeData>'
        '<SignalData WellIndex="0"><ChannelData>[100.0]</ChannelData></SignalData>'
        '</MulticomponentData>'
    )
    with zipfile.ZipFile(eds, "w") as zf:
        zf.writestr("apldbio/sds/experiment.xml", exp_xml)
        zf.writestr("apldbio/sds/plate_setup.xml", plate_xml)
        zf.writestr("apldbio/sds/multicomponentdata.xml", mc_xml)

    # --mode auto --cq-source vendor must stay in qPCR mode and fail on missing vendor results
    auto_dir = tmp_path / "auto_case"
    auto_dir.mkdir()
    eds_auto = auto_dir / eds.name
    eds_auto.write_bytes(eds.read_bytes())
    monkeypatch.setattr(sys, "argv", ["qpcr-analyze", str(eds_auto), "--stage", "analyze", "--cq-source", "vendor"])
    with pytest.raises(SystemExit) as exc_auto:
        main()
    assert exc_auto.value.code == 2
    assert "analysis_result.txt is missing" in capsys.readouterr().err

    # --mode oligo-fluorescence --cq-source vendor must be explicitly rejected
    oligo_dir = tmp_path / "oligo_case"
    oligo_dir.mkdir()
    eds_oligo = oligo_dir / eds.name
    eds_oligo.write_bytes(eds.read_bytes())
    monkeypatch.setattr(sys, "argv", ["qpcr-analyze", str(eds_oligo), "--stage", "analyze", "--mode", "oligo-fluorescence", "--cq-source", "vendor"])
    with pytest.raises(SystemExit) as exc_oligo:
        main()
    assert exc_oligo.value.code == 2
    assert "Unsupported option(s) in oligo-fluorescence mode: --cq-source vendor" in capsys.readouterr().err
