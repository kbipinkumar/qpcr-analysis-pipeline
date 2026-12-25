"""Tests for section-scoped markdown table parsing and target-to-primer mapping."""

import json
import zipfile

import pandas as pd

from qpcr_pipeline import cli
from qpcr_pipeline.design_parser import parse_md_design


SAMPLE_DESIGN_MD = """# AssayA oligo vs quencher Check

- Experiment Date: 06-12-2026
- Experiment Name: AssayA oligo vs quencher Check
- Instrument: Applied Biosystems QuantStudio 5
- Operator: Analyst

## Objective

- Test specificity of AssayA oligos on different template type at 60 °C.

## Experimental Design

### Oligos Combinations Tested

Oligo combinations (6 in total) and their corresponding target designations are as per table below:

| S. No | Target | Primer 1 | Primer 2 | Remarks (if any) |
|-------|--------|----------|----------|---------|
| 1     | Target 1 | PrimerA-Q1     | PrimerB-F1| -         |
| 2     | Target 2 | PrimerB-Q2  | PrimerA    | -         |
| 3     | Target 3 | PrimerB-Q2 (3x)  | PrimerA    | PrimerB-Q2 stock diluted 3x         |
| 4     | Target 4 | PrimerB-Q1  | PrimerA    | -         |
| 5     | Target 5 | PrimerB-F1  | PrimerA    | -         |
| 6     | Target 6 | PrimerB-F1  | PrimerA    | -         |

### PCR Master Mix

- Kapa Hotstart Polymerase with 1.75 mm MgCl<sub>2</sub>
- reaction volume: 10 µl

    | Component (µl)    | Target 1   | Target 2   | Target 3   | Target 4   | Target 5   | Target 6   |
    | ----------------- | ---------- | ---------- | ---------- | ---------- | ---------- | ---------- |
    | PrimerA-Q1 (ID 101)       | 0.4  |      |      |      |      |      |
    | 50X ROX           | 0.1  | 0.1  | 0.1  | 0.1  | 0.1  | 0.1  |
    | Water             | 5.16 | 5.16 | 5.16 | 5.16 | 5.16 | 5.16 |
    | Total Reaction Volume | 10.0 | 10.0 | 10.0 | 10.0 | 10.0 | 10.0 |

### Annealing Temperatures Tested

1. 62 °C (Combined annealing and extension)
"""


def test_parse_md_design_sections_and_collision_disambiguation(tmp_path):
    md_path = tmp_path / "06-12-2026 - AssayA oligo vs quencher Check.md"
    md_path.write_text(SAMPLE_DESIGN_MD, encoding="utf-8")

    info = parse_md_design(md_path)

    assert info["operator"] == "Analyst"
    assert info["temps_mentioned"] == [62]
    assert info["target_primer_map"] == {
        "Target 1": "PrimerA-Q1-PrimerB-F1",
        "Target 2": "PrimerB-Q2-PrimerA",
        "Target 3": "PrimerB-Q2 (3x)-PrimerA",
        "Target 4": "PrimerB-Q1-PrimerA",
        "Target 5": "PrimerB-F1-PrimerA (T5)",
        "Target 6": "PrimerB-F1-PrimerA (T6)",
    }

    # Recipe table must come strictly from PCR Master Mix (not Oligos Combinations Tested)
    assert info["md_recipe_cols"] == [
        "Component (µl)", "Target 1", "Target 2", "Target 3", "Target 4", "Target 5", "Target 6"
    ]
    assert len(info["md_recipe_rows"]) == 4
    assert info["md_recipe_rows"][0][0] == "PrimerA-Q1 (ID 101)"
    assert info["md_total_vol"] == "10.0"


def test_cli_applies_target_primer_map_to_outputs(tmp_path, monkeypatch):
    md_path = tmp_path / "06-12-2026 - MappedRun.md"
    md_path.write_text(SAMPLE_DESIGN_MD, encoding="utf-8")

    eds = tmp_path / "06-12-2026 - MappedRun.eds"
    with zipfile.ZipFile(eds, "w") as zf:
        zf.writestr("summary.json", json.dumps({"name": "R", "blockType": "BLOCK_96W"}))
        zf.writestr("setup/plate_setup.json", json.dumps({
            "blockType": "BLOCK_96W",
            "samples": [{"name": "AssayA-STD", "type": "POSITIVE_CONTROL"}],
            "wells": [
                {"index": 0, "sampleName": "AssayA-STD"},
                {"index": 1, "sampleName": "AssayA-STD"},
                {"index": 2, "sampleName": "AssayA-STD"},
            ],
        }))
        zf.writestr("primary/analysis_result.json", json.dumps({
            "wellResults": [
                {"wellIndex": 0, "reactionResults": [{"targetName": "Target 1", "amplificationResult": {"cq": 18.0, "deltaRn": [0.1] * 10}, "meltResult": {}}]},
                {"wellIndex": 1, "reactionResults": [{"targetName": "Target 5", "amplificationResult": {"cq": 19.0, "deltaRn": [0.1] * 10}, "meltResult": {}}]},
                {"wellIndex": 2, "reactionResults": [{"targetName": "Target 6", "amplificationResult": {"cq": 20.0, "deltaRn": [0.1] * 10}, "meltResult": {}}]},
            ]
        }))

    monkeypatch.setattr("sys.argv", ["qpcr-analyze", str(eds), "--stage", "reports"])
    cli.main()

    out_dir = cli.output_dir_for(eds)
    df_wells = pd.read_csv(out_dir / "csv" / "06-12-2026 - MappedRun.csv", keep_default_na=False)
    df_sum = pd.read_csv(out_dir / "csv" / "06-12-2026 - MappedRun_summary.csv", keep_default_na=False)
    md_text = (out_dir / "markdown" / "06-12-2026 - MappedRun.md").read_text(encoding="utf-8")

    expected = ["PrimerA-Q1-PrimerB-F1", "PrimerB-F1-PrimerA (T5)", "PrimerB-F1-PrimerA (T6)"]
    assert list(df_wells["Oligo_Combination"]) == expected
    assert list(df_sum["Oligo_Combination"]) == expected
    for name in expected:
        assert name in md_text


def test_pptx_and_amp_charts_use_oligo_combinations_and_preserve_custom_names(tmp_path, monkeypatch):
    from pptx import Presentation

    md_path = tmp_path / "06-12-2026 - AliasMap.md"
    md_path.write_text(SAMPLE_DESIGN_MD, encoding="utf-8")

    eds = tmp_path / "06-12-2026 - AliasMap.eds"
    with zipfile.ZipFile(eds, "w") as zf:
        zf.writestr("summary.json", json.dumps({"name": "R", "blockType": "BLOCK_96W"}))
        zf.writestr("setup/plate_setup.json", json.dumps({
            "blockType": "BLOCK_96W",
            "samples": [{"name": "AssayA-STD", "type": "POSITIVE_CONTROL"}],
            "wells": [
                {"index": 0, "sampleName": "AssayA-STD"},
                {"index": 1, "sampleName": "AssayA-STD"},
                {"index": 2, "sampleName": "AssayA-STD"},
            ],
        }))
        zf.writestr("primary/analysis_result.json", json.dumps({
            "wellResults": [
                {"wellIndex": 0, "reactionResults": [{"targetName": "T1", "amplificationResult": {"cq": 18.0, "deltaRn": [0.1] * 10}, "meltResult": {"derivativeRnTemperatures": [60.0, 80.0, 95.0], "derivativeRn": [0.0, 4.0, 0.0]}}]},
                {"wellIndex": 1, "reactionResults": [{"targetName": "T 5", "amplificationResult": {"cq": 19.0, "deltaRn": [0.1] * 10}, "meltResult": {"derivativeRnTemperatures": [60.0, 80.0, 95.0], "derivativeRn": [0.0, 4.0, 0.0]}}]},
                {"wellIndex": 2, "reactionResults": [{"targetName": "AssayA_Custom_Oligo", "amplificationResult": {"cq": 20.0, "deltaRn": [0.1] * 10}, "meltResult": {"derivativeRnTemperatures": [60.0, 80.0, 95.0], "derivativeRn": [0.0, 4.0, 0.0]}}]},
            ]
        }))

    monkeypatch.setattr("sys.argv", ["qpcr-analyze", str(eds), "--stage", "all"])
    cli.main()

    out_dir = cli.output_dir_for(eds)
    png_names = {p.name for p in (out_dir / "png").glob("*_amp.png")}
    assert any("PrimerA-Q1-PrimerB-F1" in n for n in png_names)
    assert any("PrimerB-F1-PrimerA (T5)" in n for n in png_names)
    assert any("AssayA_Custom_Oligo" in n for n in png_names)

    prs = Presentation(str(out_dir / "pptx" / "06-12-2026 - AliasMap.pptx"))
    all_text = "\n".join(
        sh.text for sl in prs.slides for sh in sl.shapes if sh.has_text_frame
    )
    assert "PrimerA-Q1-PrimerB-F1" in all_text
    assert "PrimerB-F1-PrimerA (T5)" in all_text
    assert "AssayA_Custom_Oligo" in all_text
    # Recipe table headers should also reflect mapped oligo combinations
    recipe_tbl = next(
        sh.table for sl in prs.slides for sh in sl.shapes
        if sh.has_table and sh.table.cell(0, 0).text == "Component (µl)"
    )
    recipe_headers = [recipe_tbl.cell(0, j).text for j in range(len(recipe_tbl.columns))]
    assert "PrimerA-Q1-PrimerB-F1" in recipe_headers
    assert "PrimerB-F1-PrimerA (T5)" in recipe_headers


def test_eds_v2_metadata_and_slide2_numbered_oligos_no_overlap(tmp_path, monkeypatch):
    from pptx import Presentation

    md_path = tmp_path / "06-12-2026 - Slide2Check.md"
    md_path.write_text(SAMPLE_DESIGN_MD, encoding="utf-8")

    eds = tmp_path / "06-12-2026 - Slide2Check.eds"
    with zipfile.ZipFile(eds, "w") as zf:
        zf.writestr("summary.json", json.dumps({
            "name": "Slide2Check",
            "blockType": "BLOCK_384W",
            "analysis": {
                "primary": {
                    "id": "algo.primary",
                    "version": "1.8.1",
                    "algorithms": [{"name": "cq", "version": "5.1.0"}, {"name": "melt", "version": "4.1.0"}],
                }
            },
        }))
        zf.writestr("run/run_summary.json", json.dumps({"firmwareVersion": "1.6.1"}))
        zf.writestr("setup/run_method.json", json.dumps({
            "coverTemperature": 105.0,
            "sampleVolume": 10.0,
            "stages": [{
                "repeat": 40,
                "steps": [{
                    "segments": [{
                        "ramp": {"targetTemperature": 60.0},
                        "hold": {"duration": 60, "collectionProfile": {"processing": "QUANT"}},
                    }]
                }],
            }],
        }))
        zf.writestr("setup/plate_setup.json", json.dumps({
            "blockType": "BLOCK_384W",
            "samples": [{"name": "AssayA-STD", "type": "POSITIVE_CONTROL"}],
            "wells": [{"index": i, "sampleName": "AssayA-STD"} for i in range(6)],
        }))
        zf.writestr("primary/analysis_result.json", json.dumps({
            "wellResults": [
                {
                    "wellIndex": i,
                    "reactionResults": [{
                        "targetName": f"Target {i + 1}",
                        "amplificationResult": {
                            "cq": 18.0 + i,
                            "ctBaselineStart": 3 + i,
                            "ctBaselineEnd": 12 + i,
                            "deltaRn": [0.1] * 10,
                        },
                        "meltResult": {"derivativeRnTemperatures": [60.0, 80.0, 95.0], "derivativeRn": [0.0, 4.0, 0.0]},
                    }],
                }
                for i in range(6)
            ]
        }))

    monkeypatch.setattr("sys.argv", ["qpcr-analyze", str(eds), "--stage", "pptx"])
    cli.main()

    out_dir = cli.output_dir_for(eds)
    meta_json = json.loads((out_dir / "csv" / "06-12-2026 - Slide2Check_metadata.json").read_text(encoding="utf-8"))
    assert "algo.primary 1.8.1" in meta_json["software"]
    assert "FW 1.6.1" in meta_json["software"]
    assert meta_json["bg_method"] == "Auto/Per-well baseline (cycles 3–17)"

    prs = Presentation(str(out_dir / "pptx" / "06-12-2026 - Slide2Check.pptx"))
    s2 = prs.slides[1]
    s3 = prs.slides[2]
    s3_texts = "\n".join(sh.text for sh in s3.shapes if sh.has_text_frame)
    assert "Thermal & Detection Settings" in s3_texts

    # Find oligo table on Slide 2 and verify it stays above the Run Summary banner
    oligo_shape = next(sh for sh in s2.shapes if sh.has_table and "Oligo Combinations" in sh.table.cell(0, 0).text)
    banner = next(sh for sh in s2.shapes if sh.has_text_frame and "Run Summary:" in sh.text)
    assert oligo_shape.top + oligo_shape.height <= banner.top

    oligo_cell_text = oligo_shape.table.cell(1, 0).text
    assert "1. PrimerA-Q1-PrimerB-F1" in oligo_cell_text
    assert "5. PrimerB-F1-PrimerA (T5)" in oligo_cell_text
    assert "6. PrimerB-F1-PrimerA (T6)" in oligo_cell_text
    assert "62 °C" in oligo_shape.table.cell(1, 1).text


def test_gradient_label_only_when_multiple_annealing_temps(tmp_path, monkeypatch):
    from pptx import Presentation
    from tests.conftest import write_minimal_rdml

    # 1) Single-temperature run -> omits "Gradient"
    eds = tmp_path / "06-12-2026 - SingleTemp.eds"
    with zipfile.ZipFile(eds, "w") as zf:
        zf.writestr("summary.json", json.dumps({"name": "SingleTemp", "blockType": "BLOCK_96W"}))
        zf.writestr("setup/plate_setup.json", json.dumps({
            "blockType": "BLOCK_96W",
            "samples": [{"name": "S1", "type": "POSITIVE_CONTROL"}],
            "wells": [{"index": 0, "sampleName": "S1"}],
        }))
        zf.writestr("setup/run_method.json", json.dumps({
            "stages": [{"repeat": 40, "steps": [{"ramp": {"temperature": 60.0}, "hold": {"duration": 60, "collectionProfile": {"processing": "QUANT"}}}]}]
        }))
        zf.writestr("primary/analysis_result.json", json.dumps({
            "wellResults": [{"wellIndex": 0, "reactionResults": [{"targetName": "T1", "amplificationResult": {"cq": 20.0, "deltaRn": [0.1] * 10}, "meltResult": {}}]}]
        }))

    monkeypatch.setattr("sys.argv", ["qpcr-analyze", str(eds), "--stage", "all"])
    cli.main()
    out1 = cli.output_dir_for(eds)
    svg1 = (out1 / "svg" / "06-12-2026 - SingleTemp - Cq_Comparison.svg").read_text(encoding="utf-8")
    tex1 = (out1 / "latex" / "06-12-2026 - SingleTemp.tex").read_text(encoding="utf-8")
    prs1 = Presentation(str(out1 / "pptx" / "06-12-2026 - SingleTemp.pptx"))
    s1_text = "\n".join(sh.text for sh in prs1.slides[0].shapes if sh.has_text_frame)
    assert "Gradient qPCR" not in svg1 and "qPCR Cq Comparison" in svg1
    assert "Gradient qPCR Analysis Summary" not in tex1 and "qPCR Analysis Summary" in tex1
    assert "Gradient qPCR Analysis" not in s1_text and "qPCR Analysis" in s1_text

    # 2) Multi-temperature gradient RDML -> retains "Gradient qPCR"
    rdml = write_minimal_rdml(tmp_path / "15-01-2026 - MultiTemp.rdml", wells=[
        (1, "S1", "T1", 20.0),
        (25, "S1", "T1", 21.0),
    ])
    monkeypatch.setattr("sys.argv", ["qpcr-analyze", str(rdml), "--stage", "all"])
    cli.main()
    out2 = cli.output_dir_for(rdml)
    svg2 = (out2 / "svg" / "15-01-2026 - MultiTemp - Cq_Comparison.svg").read_text(encoding="utf-8")
    tex2 = (out2 / "latex" / "15-01-2026 - MultiTemp.tex").read_text(encoding="utf-8")
    prs2 = Presentation(str(out2 / "pptx" / "15-01-2026 - MultiTemp.pptx"))
    s2_text = "\n".join(sh.text for sh in prs2.slides[0].shapes if sh.has_text_frame)
    assert "Gradient qPCR Cq Comparison" in svg2
    assert "Gradient qPCR Analysis Summary" in tex2
    assert "Gradient qPCR Analysis" in s2_text


def test_parse_xlsx_recipe_stops_at_total_and_filters_extra_columns(tmp_path):
    import openpyxl
    from qpcr_pipeline.design_parser import parse_xlsx_recipe

    xlsx_path = tmp_path / "setup.xlsx"
    wb = openpyxl.Workbook()
    ws = wb.active
    # Header row + 5 component rows + Total row + trailing extra table + extra numeric-only column without header or matching Total
    rows = [
        ["Component", "Mix A", "Mix B", None],
        ["Buffer", 2.0, 2.0, 99.0],
        ["Primer F", 0.4, 0.4, 98.0],
        ["Primer R", 0.4, 0.4, 97.0],
        ["Polymerase", 0.2, 0.2, 96.0],
        ["Water", 7.0, 7.0, 95.0],
        ["Total Volume", 10.0, 10.0, 500.0],
        ["Trailing Note Row", 1.0, 2.0, 3.0],
    ]
    for r in rows:
        ws.append(r)
    wb.save(xlsx_path)

    headers, recipe_rows, total_vol = parse_xlsx_recipe(xlsx_path)
    assert headers == ["Component", "1: Mix A (µL)", "2: Mix B (µL)"]
    assert total_vol == "10"
    assert isinstance(total_vol, str)
    assert recipe_rows[-1][0] == "Total Volume"
    assert all(r[0] != "Trailing Note Row" for r in recipe_rows)


def test_parse_xlsx_recipe_unrelated_earlier_headerless_col_does_not_hijack_mixes(tmp_path):
    import openpyxl
    from qpcr_pipeline.design_parser import parse_xlsx_recipe

    xlsx_path = tmp_path / "setup_earlier_noise.xlsx"
    wb = openpyxl.Workbook()
    ws = wb.active
    rows = [
        ["Component", None, "Mix A", "Mix B"],
        ["Buffer", 99.0, 2.0, 2.0],
        ["Primer F", 98.0, 0.4, 0.4],
        ["Primer R", 97.0, 0.4, 0.4],
        ["Polymerase", 96.0, 0.2, 0.2],
        ["Water", 95.0, 7.0, 7.0],
        ["Total Volume", 500.0, 10.0, 10.0],
    ]
    for r in rows:
        ws.append(r)
    wb.save(xlsx_path)

    headers, recipe_rows, total_vol = parse_xlsx_recipe(xlsx_path)
    assert headers == ["Component", "1: Mix A (µL)", "2: Mix B (µL)"]
    assert total_vol == "10"
    assert recipe_rows[-1] == ["Total Volume", "10", "10"]


def test_parse_xlsx_recipe_total_rna_input_does_not_stop_collection(tmp_path):
    import openpyxl
    from qpcr_pipeline.design_parser import parse_xlsx_recipe

    xlsx_path = tmp_path / "setup_total_rna.xlsx"
    wb = openpyxl.Workbook()
    ws = wb.active
    rows = [
        ["Component", "Mix A", "Mix B"],
        ["Buffer", 2.0, 2.0],
        ["Primer F", 0.4, 0.4],
        ["Primer R", 0.4, 0.4],
        ["Total RNA input", 1.0, 1.0],
        ["Water", 6.2, 6.2],
        ["Total Volume", 10.0, 10.0],
    ]
    for r in rows:
        ws.append(r)
    wb.save(xlsx_path)

    headers, recipe_rows, total_vol = parse_xlsx_recipe(xlsx_path)
    assert headers == ["Component", "1: Mix A (µL)", "2: Mix B (µL)"]
    assert total_vol == "10"
    assert [r[0] for r in recipe_rows] == ["Buffer", "Primer F", "Primer R", "Total RNA input", "Water", "Total Volume"]


def test_parse_xlsx_recipe_accepts_bracketed_unit_total_label(tmp_path):
    import openpyxl
    from qpcr_pipeline.design_parser import parse_xlsx_recipe

    xlsx_path = tmp_path / "setup_bracket_total.xlsx"
    wb = openpyxl.Workbook()
    ws = wb.active
    rows = [
        ["Component", "Mix A", "Mix B"],
        ["Buffer", 2.0, 2.0],
        ["Primer F", 0.4, 0.4],
        ["Primer R", 0.4, 0.4],
        ["Total RNA input", 1.0, 1.0],
        ["Water", 6.2, 6.2],
        ["Total Volume [µL]", 10.0, 10.0],
        ["Trailing Note", 99.0, 99.0],
    ]
    for r in rows:
        ws.append(r)
    wb.save(xlsx_path)

    headers, recipe_rows, total_vol = parse_xlsx_recipe(xlsx_path)
    assert headers == ["Component", "1: Mix A (µL)", "2: Mix B (µL)"]
    assert total_vol == "10"
    assert [r[0] for r in recipe_rows] == ["Buffer", "Primer F", "Primer R", "Total RNA input", "Water", "Total Volume [µL]"]


def test_parse_md_sample_concentrations_and_rdml_quantity(tmp_path):
    import pytest
    import zipfile
    from qpcr_pipeline.design_parser import parse_md_design
    from qpcr_pipeline.errors import InputError
    from qpcr_pipeline.rdml_parser import parse_rdml

    md = tmp_path / "notes.md"
    md.write_text(
        "Operator: Jane Doe\n\n## Sample Concentrations\n"
        "| Sample | Concentration (copies/uL) | Curve_ID | Colour |\n"
        "| --- | --- | --- | --- |\n"
        "| STD-W-1 | 1e7 | Water | #1a2b3c |\n"
        "| UNK-1 | | Buffer_X | <Hex code 1> |\n\n"
        "- [NTC_1] - [Color: #f00]\n",
        encoding="utf-8",
    )
    info = parse_md_design(md)
    assert info["sample_concentrations"] == [
        {"sample": "STD-W-1", "target": None, "concentration": 1e7, "unit": "copies/uL", "curve_id": "Water", "color": "#1A2B3C"},
        {"sample": "UNK-1", "target": None, "concentration": None, "unit": None, "curve_id": "Buffer_X", "color": None},
    ]
    assert info["sample_colors"] == {"STD-W-1": "#1A2B3C", "NTC_1": "#FF0000"}

    bad_hex_md = tmp_path / "bad_hex.md"
    bad_hex_md.write_text("- [STD1] - [Color: not-a-hex]\n", encoding="utf-8")
    with pytest.raises(InputError, match="Invalid hex color"):
        parse_md_design(bad_hex_md)

    bad_md = tmp_path / "bad.md"
    bad_md.write_text("## Sample Concentrations\n| Sample | Curve_ID |\n| --- | --- |\n| S1 | |\n", encoding="utf-8")
    with pytest.raises(InputError, match="must specify Concentration or Curve_ID"):
        parse_md_design(bad_md)

    for bad_conc in ("nan", "inf", "-inf", "0", "-5"):
        nf_md = tmp_path / f"bad_conc_{bad_conc}.md"
        nf_md.write_text(
            f"## Sample Concentrations\n| Sample | Concentration (copies/uL) |\n| --- | --- |\n| S1 | {bad_conc} |\n",
            encoding="utf-8",
        )
        with pytest.raises(InputError, match="finite and > 0"):
            parse_md_design(nf_md)

    rdml = tmp_path / "14-12-2026 - RdmlQty.rdml"
    rdml_xml = (
        '<?xml version="1.0" encoding="UTF-8"?>'
        '<rdml xmlns="http://www.rdml.org">'
        '<dye id="SYBR"/>'
        '<sample id="STD1"><type>std</type><quantity><value>1e4</value><unit>copies/uL</unit></quantity></sample>'
        '<target id="T1"><dyeId>SYBR</dyeId></target>'
        '<thermalCyclingConditions id="TC1"><lidTemperature>105</lidTemperature>'
        '<step><nr>1</nr><temperature><temperature>60</temperature><measure>real time</measure></temperature></step>'
        '</thermalCyclingConditions>'
        '<experiment id="E1"><run id="R1"><pcrFormat><rows>8</rows><columns>12</columns></pcrFormat>'
        '<thermalCyclingConditions>TC1</thermalCyclingConditions>'
        '<react id="1"><sample id="STD1"/><data><tar id="T1"/><cq>21.5</cq><adp><cyc>1</cyc><fluor>100</fluor></adp></data></react>'
        '</run></experiment></rdml>'
    )
    with zipfile.ZipFile(rdml, "w") as zf:
        zf.writestr("rdml_data.xml", rdml_xml)
    _, wells = parse_rdml(rdml)
    assert wells[0]["Concentration"] == pytest.approx(1e4)
    assert wells[0]["Conc_Unit"] == "copies/uL"
    assert wells[0]["Conc_Source"] == "file:rdml_sample_quantity"
    assert wells[0]["Control_Role"] == "standard"


def test_parse_md_table_stops_after_first_table():
    from qpcr_pipeline.design_parser import _parse_md_table

    sec = (
        "| Component | Vol |\n"
        "| --- | --- |\n"
        "| Water | 5 |\n"
        "\n"
        "### Plate Samples\n"
        "| Sample | Type |\n"
        "| --- | --- |\n"
        "| S1 | Unknown |\n"
    )
    cols, rows = _parse_md_table(sec)
    assert cols == ["Component", "Vol"]
    assert rows == [["Water", "5"]]


def test_sample_concentrations_allows_h4_subheading_and_stops_at_h3(tmp_path):
    from qpcr_pipeline.design_parser import parse_md_design

    md = tmp_path / "design.md"
    md.write_text(
        "## Sample Concentrations\n"
        "#### Dilution Series\n"
        "| Sample | Conc | Unit |\n"
        "| --- | --- | --- |\n"
        "| Std1 | 1000 | copies/ul |\n"
        "\n"
        "### Unrelated Child\n"
        "| Sample | Conc | Unit |\n"
        "| --- | --- | --- |\n"
        "| Bad | 1 | copies/ul |\n",
        encoding="utf-8",
    )
    info = parse_md_design(md)
    assert [e["sample"] for e in info["sample_concentrations"]] == ["Std1"]
