"""Tests for positive-vs-negative-control summary chart (--control-chart)."""

import json
import logging
import zipfile

import numpy as np
import pytest
from pptx import Presentation

from qpcr_pipeline import cli
from qpcr_pipeline.control_chart import plot_control_summary
from qpcr_pipeline.layout_params import LayoutParams
from tests.conftest import make_wells_df, write_minimal_rdml


def _make_df_with_roles(rows):
    df = make_wells_df(rows)
    df["Control_Role"] = [r["Control_Role"] for r in rows]
    return df


def test_control_chart_both_only_pc_only_ntc_and_neither(tmp_path, caplog):
    png_dir = tmp_path / "png"
    svg_dir = tmp_path / "svg"
    png_dir.mkdir()
    svg_dir.mkdir()

    # 1) Both PC and NTC
    df_both = _make_df_with_roles([
        {"Well": "A1", "Column": 1, "Oligo_Combination": "O1", "Template": "PC", "Control_Role": "positive", "Cq": 18.0},
        {"Well": "A2", "Column": 2, "Oligo_Combination": "O1", "Template": "NTC", "Control_Role": "ntc", "Cq": np.nan},
    ])
    paths = plot_control_summary(df_both, png_dir, svg_dir, "both")
    assert len(paths) == 1
    assert paths[0].name == "both - Control_Summary.png"
    assert (svg_dir / "both - Control_Summary.svg").is_file()

    # 2) Only PC -> SVG notes no NTC wells
    df_pc = _make_df_with_roles([
        {"Well": "A1", "Column": 1, "Oligo_Combination": "O1", "Template": "PC", "Control_Role": "positive", "Cq": np.nan},
    ])
    paths_pc = plot_control_summary(df_pc, png_dir, svg_dir, "pc_only")
    assert len(paths_pc) == 1
    assert "No NTC wells present" in (svg_dir / "pc_only - Control_Summary.svg").read_text(encoding="utf-8")

    # 3) Only NTC -> SVG notes no PC wells
    df_ntc = _make_df_with_roles([
        {"Well": "A1", "Column": 1, "Oligo_Combination": "O1", "Template": "NTC", "Control_Role": "ntc", "Cq": 35.0},
    ])
    paths_ntc = plot_control_summary(df_ntc, png_dir, svg_dir, "ntc_only")
    assert len(paths_ntc) == 1
    assert "No positive control wells present" in (svg_dir / "ntc_only - Control_Summary.svg").read_text(encoding="utf-8")

    # 4) Neither -> WARNING, empty list
    df_none = _make_df_with_roles([
        {"Well": "A1", "Column": 1, "Oligo_Combination": "O1", "Template": "S1", "Control_Role": "sample", "Cq": 22.0},
    ])
    with caplog.at_level(logging.WARNING, logger="qpcr_pipeline"):
        paths_none = plot_control_summary(df_none, png_dir, svg_dir, "none")
    assert paths_none == []
    assert any("No positive control or NTC wells found" in m for m in caplog.messages)


def test_control_chart_pagination_and_pptx_slide_order(tmp_path, monkeypatch):
    png_dir = tmp_path / "p_png"
    svg_dir = tmp_path / "p_svg"
    png_dir.mkdir()
    svg_dir.mkdir()
    df = _make_df_with_roles([
        {"Well": "A1", "Column": 1, "Oligo_Combination": "O1", "Template": "PC", "Control_Role": "positive", "Cq": 18.0},
        {"Well": "A2", "Column": 2, "Oligo_Combination": "O2", "Template": "PC", "Control_Role": "positive", "Cq": 19.0},
        {"Well": "A3", "Column": 3, "Oligo_Combination": "O3", "Template": "NTC", "Control_Role": "ntc", "Cq": np.nan},
    ])
    pages = plot_control_summary(df, png_dir, svg_dir, "pag", layout=LayoutParams(max_categories_per_chart=2))
    assert [p.name for p in pages] == ["pag - Control_Summary_1.png", "pag - Control_Summary_2.png"]

    # End-to-end CLI slide order: Control Summary slide directly after Cq overview slide
    xml = (
        '<?xml version="1.0" encoding="UTF-8"?>'
        '<rdml xmlns="http://www.rdml.org" version="1.2">'
        '<sample id="PC"><type>pos</type></sample>'
        '<sample id="NTC"><type>ntc</type></sample>'
        '<thermalCyclingConditions id="P1"><step><temperature><temperature>60</temperature><duration>30</duration><measure>real time</measure></temperature></step></thermalCyclingConditions>'
        '<experiment id="E"><run id="R"><pcrFormat><rows>8</rows><columns>12</columns></pcrFormat>'
        '<react id="1"><sample id="PC"/><data><tar id="T1"/><cq>18.0</cq><adp><cyc>1</cyc><fluor>100</fluor></adp><adp><cyc>2</cyc><fluor>200</fluor></adp><mdp><tmp>80</tmp><fluor>500</fluor></mdp><mdp><tmp>82</tmp><fluor>100</fluor></mdp></data></react>'
        '<react id="2"><sample id="NTC"/><data><tar id="T1"/><adp><cyc>1</cyc><fluor>10</fluor></adp><adp><cyc>2</cyc><fluor>10</fluor></adp><mdp><tmp>80</tmp><fluor>100</fluor></mdp><mdp><tmp>82</tmp><fluor>100</fluor></mdp></data></react>'
        '</run></experiment></rdml>'
    )
    rdml = tmp_path / "15-01-2026 - CtrlSlide.rdml"
    with zipfile.ZipFile(rdml, "w") as zf:
        zf.writestr("rdml_data.xml", xml)

    monkeypatch.setattr("sys.argv", ["qpcr-analyze", str(rdml), "--stage", "reports", "--control-chart"])
    cli.main()
    out_dir = cli.output_dir_for(rdml)
    prs = Presentation(str(out_dir / "pptx" / "15-01-2026 - CtrlSlide.pptx"))
    titles = []
    for slide in prs.slides:
        texts = [sh.text_frame.text.splitlines()[0] for sh in slide.shapes if sh.has_text_frame and sh.text_frame.text.strip()]
        titles.append(texts[0] if texts else "")

    ov_idx = next(i for i, t in enumerate(titles) if "Cq Comparison" in t)
    assert "Positive vs. Negative Control Summary" in titles[ov_idx + 1]
    md_text = (out_dir / "markdown" / "15-01-2026 - CtrlSlide.md").read_text(encoding="utf-8")
    assert "Control_Summary.png" in md_text
    prov = json.loads((out_dir / "provenance.json").read_text(encoding="utf-8"))
    assert prov["run"]["args"]["control_chart"] is True
    assert prov["layout_params"]["max_categories_per_chart"] == 12
