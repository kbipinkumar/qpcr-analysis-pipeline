"""Tests for section-scoped markdown table parsing and target-to-primer mapping."""

import json
import zipfile

import pandas as pd

from qpcr_pipeline import cli
from qpcr_pipeline.design_parser import parse_md_design


SAMPLE_DESIGN_MD = """# HBV oligo vs quencher Check

- Experiment Date: 06-12-2026
- Experiment Name: HBV oligo vs quencher Check
- Instrument: Applied Biosystems QuantStudio 5
- Operator: Bipin

## Objective

- Test specificity of HBV oligos on different template type at 60 °C.

## Experimental Design

### Oligos Combinations Tested

Oligo combinations (6 in total) and their corresponding target designations are as per table below:

| S. No | Target | Primer 1 | Primer 2 | Remarks (if any) |
|-------|--------|----------|----------|---------|
| 1     | Target 1 | FRP2BHQ1-6     | FP3FAMdT| -         |
| 2     | Target 2 | FP3BHQ1-9  | FRP2    | -         |
| 3     | Target 3 | FP3BHQ1-9 (3x)  | FRP2    | FP3BHQ1-9 stock diluted 3x         |
| 4     | Target 4 | FP3BHQ1-4  | FRP2    | -         |
| 5     | Target 5 | FP3FAMdT  | FRP2    | -         |
| 6     | Target 6 | FP3FAMdT  | FRP2    | -         |

### PCR Master Mix

- Kapa Hotstart Polymerase with 1.75 mm MgCl<sub>2</sub>
- reaction volume: 10 µl

    | Component (µl)    | Target 1   | Target 2   | Target 3   | Target 4   | Target 5   | Target 6   |
    | ----------------- | ---------- | ---------- | ---------- | ---------- | ---------- | ---------- |
    | FRP2BHQ1-6 (ID 395)       | 0.4  |      |      |      |      |      |
    | 50X ROX           | 0.1  | 0.1  | 0.1  | 0.1  | 0.1  | 0.1  |
    | Water             | 5.16 | 5.16 | 5.16 | 5.16 | 5.16 | 5.16 |
    | Total Reaction Volume | 10.0 | 10.0 | 10.0 | 10.0 | 10.0 | 10.0 |

### Annealing Temperatures Tested

1. 62 °C (Combined annealing and extension)
"""


def test_parse_md_design_sections_and_collision_disambiguation(tmp_path):
    md_path = tmp_path / "06-12-2026 - HBV oligo vs quencher Check.md"
    md_path.write_text(SAMPLE_DESIGN_MD, encoding="utf-8")

    info = parse_md_design(md_path)

    assert info["operator"] == "Bipin"
    assert info["target_primer_map"] == {
        "Target 1": "FRP2BHQ1-6-FP3FAMdT",
        "Target 2": "FP3BHQ1-9-FRP2",
        "Target 3": "FP3BHQ1-9 (3x)-FRP2",
        "Target 4": "FP3BHQ1-4-FRP2",
        "Target 5": "FP3FAMdT-FRP2 (T5)",
        "Target 6": "FP3FAMdT-FRP2 (T6)",
    }

    # Recipe table must come strictly from PCR Master Mix (not Oligos Combinations Tested)
    assert info["md_recipe_cols"] == [
        "Component (µl)", "Target 1", "Target 2", "Target 3", "Target 4", "Target 5", "Target 6"
    ]
    assert len(info["md_recipe_rows"]) == 4
    assert info["md_recipe_rows"][0][0] == "FRP2BHQ1-6 (ID 395)"
    assert info["md_total_vol"] == "10.0"


def test_cli_applies_target_primer_map_to_outputs(tmp_path, monkeypatch):
    md_path = tmp_path / "06-12-2026 - MappedRun.md"
    md_path.write_text(SAMPLE_DESIGN_MD, encoding="utf-8")

    eds = tmp_path / "06-12-2026 - MappedRun.eds"
    with zipfile.ZipFile(eds, "w") as zf:
        zf.writestr("summary.json", json.dumps({"name": "R", "blockType": "BLOCK_96W"}))
        zf.writestr("setup/plate_setup.json", json.dumps({
            "blockType": "BLOCK_96W",
            "samples": [{"name": "HBV-STD", "type": "POSITIVE_CONTROL"}],
            "wells": [
                {"index": 0, "sampleName": "HBV-STD"},
                {"index": 1, "sampleName": "HBV-STD"},
                {"index": 2, "sampleName": "HBV-STD"},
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

    expected = ["FRP2BHQ1-6-FP3FAMdT", "FP3FAMdT-FRP2 (T5)", "FP3FAMdT-FRP2 (T6)"]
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
            "samples": [{"name": "HBV-STD", "type": "POSITIVE_CONTROL"}],
            "wells": [
                {"index": 0, "sampleName": "HBV-STD"},
                {"index": 1, "sampleName": "HBV-STD"},
                {"index": 2, "sampleName": "HBV-STD"},
            ],
        }))
        zf.writestr("primary/analysis_result.json", json.dumps({
            "wellResults": [
                {"wellIndex": 0, "reactionResults": [{"targetName": "T1", "amplificationResult": {"cq": 18.0, "deltaRn": [0.1] * 10}, "meltResult": {"derivativeRnTemperatures": [60.0, 80.0, 95.0], "derivativeRn": [0.0, 4.0, 0.0]}}]},
                {"wellIndex": 1, "reactionResults": [{"targetName": "T 5", "amplificationResult": {"cq": 19.0, "deltaRn": [0.1] * 10}, "meltResult": {"derivativeRnTemperatures": [60.0, 80.0, 95.0], "derivativeRn": [0.0, 4.0, 0.0]}}]},
                {"wellIndex": 2, "reactionResults": [{"targetName": "HBV_Custom_Oligo", "amplificationResult": {"cq": 20.0, "deltaRn": [0.1] * 10}, "meltResult": {"derivativeRnTemperatures": [60.0, 80.0, 95.0], "derivativeRn": [0.0, 4.0, 0.0]}}]},
            ]
        }))

    monkeypatch.setattr("sys.argv", ["qpcr-analyze", str(eds), "--stage", "all"])
    cli.main()

    out_dir = cli.output_dir_for(eds)
    png_names = {p.name for p in (out_dir / "png").glob("*_amp.png")}
    assert any("FRP2BHQ1-6-FP3FAMdT" in n for n in png_names)
    assert any("FP3FAMdT-FRP2 (T5)" in n for n in png_names)
    assert any("HBV_Custom_Oligo" in n for n in png_names)

    prs = Presentation(str(out_dir / "pptx" / "06-12-2026 - AliasMap.pptx"))
    all_text = "\n".join(
        sh.text for sl in prs.slides for sh in sl.shapes if sh.has_text_frame
    )
    assert "FRP2BHQ1-6-FP3FAMdT" in all_text
    assert "FP3FAMdT-FRP2 (T5)" in all_text
    assert "HBV_Custom_Oligo" in all_text
    # Recipe table headers should also reflect mapped oligo combinations
    recipe_tbl = next(
        sh.table for sl in prs.slides for sh in sl.shapes
        if sh.has_table and sh.table.cell(0, 0).text == "Component (µl)"
    )
    recipe_headers = [recipe_tbl.cell(0, j).text for j in range(len(recipe_tbl.columns))]
    assert "FRP2BHQ1-6-FP3FAMdT" in recipe_headers
    assert "FP3FAMdT-FRP2 (T5)" in recipe_headers
