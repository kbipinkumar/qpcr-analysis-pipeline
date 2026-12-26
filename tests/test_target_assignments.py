"""Unit tests for Target Assignments parsing, naming, pivots, report escaping, and PPTX layout helpers."""

from pathlib import Path

import pandas as pd
import pytest
from pptx import Presentation
from pptx.util import Inches

from qpcr_pipeline.design_parser import parse_md_design
from qpcr_pipeline.errors import InputError
from qpcr_pipeline.pptx_pivot_helpers import (
    add_high_rep_continuation_slides,
    build_component_summary_slides,
    build_reaction_setup_slides,
    choose_grid_layout,
    paginate_sample_columns,
)
from qpcr_pipeline.pptx_target_helpers import compute_dynamic_pill_width
from qpcr_pipeline.standard_curve import merge_concentrations
from qpcr_pipeline.target_assignments import (
    build_component_pivot_df,
    enrich_summary_with_assignments,
    parse_target_assignments_table,
    resolve_assignment_target,
    split_recipe_common_and_variable,
)
from qpcr_pipeline.target_report_sections import format_target_assignments_md, md_escape_cell


def _sample_24_matrix():
    cols = ["Component (µl/10 µl Reaction)"] + [f"Target {i}" for i in range(1, 25)]
    rows = [
        ["Primer 1 (5 µM)"] + ["0.4"] * 6 + ["0"] * 18,
        ["Primer 2 (5 µM)"] + ["0.4", "0.6", "0.3", "0.4", "0.6", "0.3"] + ["0"] * 18,
        ["Primer 3 (5 µM)"] + ["0"] * 6 + ["0.4"] * 6 + ["0"] * 12,
        ["Primer 4 (5 µM)"] + ["0"] * 6 + ["0.4", "0.6", "0.3", "0.4", "0.6", "0.3"] + ["0"] * 12,
        ["Primer 5 (5 µM)"] + ["0"] * 12 + ["0.4"] * 12,
        ["Primer 6 (5 µM)"] + ["0"] * 12 + ["0.4"] * 12,
        ["Probe 1 (5 µM)"] + ["0"] * 12 + ["0.2", "0.25", "0.3", "0.2", "0.25", "0.3"] + ["0"] * 6,
        ["Probe 2 (5 µM)"] + ["0"] * 18 + ["0.2", "0.25", "0.3", "0.2", "0.25", "0.3"],
        ["MgCl2 (25 mM)"] + ["0.7", "0.7", "0.7", "0.8", "0.8", "0.8"] * 4,
    ]
    return cols, rows


def test_parse_24_target_matrix_and_derived_concentrations():
    cols, rows = _sample_24_matrix()
    ta = parse_target_assignments_table(cols, rows)
    assert ta is not None
    assert len(ta["targets"]) == 24
    assert ta["rxn_vol"] == 10.0
    assert ta["final_concs"]["Target 1"]["Primer 1 (5 µM)"] == pytest.approx(0.2)
    assert ta["final_concs"]["Target 2"]["Primer 2 (5 µM)"] == pytest.approx(0.3)
    assert ta["final_concs"]["Target 1"]["MgCl2 (25 mM)"] == pytest.approx(1.75)
    assert ta["final_concs"]["Target 4"]["MgCl2 (25 mM)"] == pytest.approx(2.0)
    assert ta["final_concs"]["Target 14"]["Probe 1 (5 µM)"] == pytest.approx(0.125)
    # 4 unique oligo sets (MgCl2 excluded from Oligo_Set)
    assert len(set(ta["oligo_sets"].values())) == 4
    # Full primer names used, never raw '|' in display_names
    for dname in ta["display_names"].values():
        assert "|" not in dname
        assert "Primer " in dname
    assert "Primer 5" in ta["conc_subtitles"]["Target 14"]
    assert "0.125 µM" in ta["conc_subtitles"]["Target 14"]


def test_custom_target_names_and_matching():
    cols = ["Component (µl/10 µl)", " GAPDH ", "OSTN1_Mut", "Target 1"]
    rows = [
        ["OSTN1F8 (5 µM)", "0.4", "0.4", "0.4"],
        ["Tn1R1 (5 µM)", "0.4", "0.4", "0.4"],
    ]
    ta = parse_target_assignments_table(cols, rows)
    assert ta is not None
    assert ta["targets"] == ["GAPDH", "OSTN1_Mut", "Target 1"]
    assert resolve_assignment_target("gapdh", ta["display_names"]) == "GAPDH"
    assert resolve_assignment_target("T1", ta["display_names"]) == "Target 1"
    assert resolve_assignment_target("UnknownAssay", ta["display_names"]) is None
    # Identical recipes get collision guard using exact raw matrix header
    assert "(GAPDH)" in ta["display_names"]["GAPDH"]
    assert "(OSTN1_Mut)" in ta["display_names"]["OSTN1_Mut"]
    assert "(Target 1)" in ta["display_names"]["Target 1"]


def test_h4_target_assignments_and_indented_pcr_setup_quirks(tmp_path: Path):
    md_text = """# Rice Oligo Check
- Operator: Bipin

### Oligos Combinations Tested
1. Tn1R1-OsTN1F8
2. Tn1R2-Tn1F8C

#### Target Assignments
| Component (µl/10 µl) | Target 1 | Target   |
| --- | --- | --- |
| OSTN1F8 (5 µM) | 0.4 | 0 |
| OSTN1F8C (5 µM) | 0 | 0.4 |
| Tn1R1 (5 µM) | 0.4 | 0 |
| TN1R2 (5 µM) | 0 | 0.4 |
| Template | 1 | 1 |
| 2X SYBR | 5 | 0 |
| 5X Kapa HS buffer | 0 | 2 |
| MgCl2 (25 mM) | 0 | 0.7 |
| dNTP (10 mM) | 0 | 0.2 |
| ROX (50X ) | 0 | 0.1 |
| Polymerase (5 U/µl) | 0 | 0.04 |
| Water | 3.2 | 5.16 |
| Total | 10 | 10 |

### PCR Reaction Setup
    | Component (µl/10 µl) | Target 1 | Target 2 |
    | --- | --- | --- |
    | OSTN1F8 (5 µM) | 0.4 | 0 |
    | Total | 10 | 10 |
"""
    md_path = tmp_path / "notes.md"
    md_path.write_text(md_text, encoding="utf-8")
    info = parse_md_design(md_path)
    ta = info["target_assignments"]
    assert ta is not None
    assert ta["targets"] == ["Target 1", "Target 2"]
    assert any("missing numeral" in w for w in ta["warnings"])
    assert any("Tn1F8C" in w for w in ta["warnings"])
    assert any("Template" in msg for msg in ta["infos"])
    # Leading & trailing stock formats derived cleanly
    assert ta["final_concs"]["Target 1"]["2X SYBR"] == pytest.approx(1.0)
    assert ta["final_concs"]["Target 2"]["5X Kapa HS buffer"] == pytest.approx(1.0)
    assert ta["final_concs"]["Target 2"]["ROX (50X )"] == pytest.approx(0.5)
    assert ta["final_concs"]["Target 2"]["Polymerase (5 U/µl)"] == pytest.approx(0.02)
    # Backbone excluded from subtitle & Oligo_Set
    assert "SYBR" not in ta["conc_subtitles"]["Target 1"]
    assert "Kapa" not in ta["conc_subtitles"]["Target 2"]
    assert "dNTP" not in ta["conc_subtitles"]["Target 2"]
    assert "ROX" not in ta["conc_subtitles"]["Target 2"]
    assert "MgCl2 1.75 mM" in ta["conc_subtitles"]["Target 2"]
    common, variable = split_recipe_common_and_variable(ta)
    assert len(common) == 1 and common[0]["component"] == "Template"
    assert len(variable) == 2


def test_total_volume_mismatch_warning_and_invalid_cell():
    cols = ["Component (µl/10 µl)", "Target 1"]
    bad_total_rows = [
        ["OSTN1F8 (5 µM)", "0.4"],
        ["Water", "5.0"],
        ["Total", "10"],
    ]
    ta = parse_target_assignments_table(cols, bad_total_rows)
    assert ta is not None
    assert any("sum to 5.4" in w for w in ta["warnings"])

    with pytest.raises(InputError):
        parse_target_assignments_table(cols, [["OSTN1F8 (5 µM)", "abc"]])


def test_standard_curve_matches_raw_target_and_pivot_separates_curves():
    wells = [
        {"Well": "A1", "Template": "Std1", "Oligo_Combination": "Primer 1 + Primer 2, MgCl2 0.7 µl", "Raw_Target": "Target 1"},
    ]
    design_info = {
        "sample_concentrations": [
            {"sample": "Std1", "target": "Target 1", "concentration": 1000.0, "unit": "copies/ul", "curve_id": "MatrixA"},
        ]
    }
    merge_concentrations(wells, design_info, validate_curves=False)
    assert wells[0]["Concentration"] == pytest.approx(1000.0)
    assert wells[0]["Curve_ID"] == "MatrixA"

    cols, rows = _sample_24_matrix()
    ta = parse_target_assignments_table(cols, rows)
    summary_df = pd.DataFrame([
        {"Oligo_Combination": ta["display_names"]["Target 1"], "Annealing_Temp_C": 60.0, "Template": "Std1", "Curve_ID": "MatrixA", "Replicates_Amplified": "3/3", "Amp_Pct": 100.0, "Mean_Cq": 20.1, "SD_Cq": 0.1, "Mean_Tm_C": 82.4, "SD_Tm_C": 0.1, "Delta_Cq": float("nan")},
        {"Oligo_Combination": ta["display_names"]["Target 1"], "Annealing_Temp_C": 60.0, "Template": "Std1", "Curve_ID": "MatrixB", "Replicates_Amplified": "3/3", "Amp_Pct": 100.0, "Mean_Cq": 21.4, "SD_Cq": 0.1, "Mean_Tm_C": 82.5, "SD_Tm_C": 0.1, "Delta_Cq": float("nan")},
    ])
    enriched = enrich_summary_with_assignments(summary_df, ta)
    piv = build_component_pivot_df(enriched)
    assert "Curve_ID" in piv.columns
    assert len(piv) == 2
    assert "Std1__Mean_Cq" in piv.columns


def test_markdown_pipe_escape_and_table_alignment():
    assert md_escape_cell("A | B") == r"A \| B"
    cols, rows = _sample_24_matrix()
    ta = parse_target_assignments_table(cols, rows)
    md = format_target_assignments_md(ta)
    expected_cols = None
    for ln in md.splitlines():
        if ln.startswith("|"):
            n_cols = len(ln.strip("|").split("|"))
            if expected_cols is None:
                expected_cols = n_cols
            else:
                assert n_cols == expected_cols, f"Misaligned row ({n_cols} != {expected_cols}): {ln}"
        else:
            expected_cols = None


def test_grid_layout_pagination_and_dynamic_pill_width():
    assert choose_grid_layout([("A", ["T1", "T2"])], 3) == "1x1"
    assert choose_grid_layout([("A", ["T1"]), ("B", ["T2"])], 3) == "1x2"
    assert choose_grid_layout([("A", ["T1"]), ("B", ["T2"])], 6) == "2x1"
    assert choose_grid_layout([("A", ["T1"]), ("B", ["T2"]), ("C", ["T3"])], 3) == "2+1"
    assert choose_grid_layout([("A", ["T1"]), ("B", ["T2"]), ("C", ["T3"]), ("D", ["T4"])], 3) == "2x2"
    assert choose_grid_layout([("A", [f"T{i}" for i in range(9)])] * 4, 3) == "flat"
    assert choose_grid_layout([("A", ["T1"])] * 5, 3) == "flat"
    assert choose_grid_layout([("A", ["T1"]), ("B", ["T2"])], 6, quant_active=True) == "quant_per_set"

    chunks = paginate_sample_columns([f"Std{i}" for i in range(1, 9)], 4)
    assert len(chunks) == 2 and len(chunks[0]) == 4 and len(chunks[1]) == 4

    w_short = compute_dynamic_pill_width(["NTC", "A"])
    w_long = compute_dynamic_pill_width(["VeryLongSampleName"])
    assert w_short < w_long


def test_pptx_helpers_build_recipe_grid_and_high_rep_slides():
    cols, rows = _sample_24_matrix()
    ta = parse_target_assignments_table(cols, rows)
    prs = Presentation()
    prs.slide_width, prs.slide_height = Inches(13.333333), Inches(7.5)
    layout = prs.slide_layouts[6]

    s_num = build_reaction_setup_slides(prs, layout, 2, "23-12-2026", {}, "Bipin", ta)
    assert s_num == 7  # 2 Table B slides (24 rows / 14 per slide) + 3 chunked raw matrix slides (24 / 8)

    enriched = enrich_summary_with_assignments(
        pd.DataFrame([
            {"Oligo_Combination": ta["display_names"]["Target 1"], "Annealing_Temp_C": 60.0, "Template": "S1", "Replicates_Amplified": "3/3", "Amp_Pct": 100.0, "Mean_Cq": 21.0, "SD_Cq": 0.1, "Mean_Tm_C": 82.4, "SD_Tm_C": 0.1},
            {"Oligo_Combination": ta["display_names"]["Target 1"], "Annealing_Temp_C": 60.0, "Template": "NTC", "Replicates_Amplified": "1/3", "Amp_Pct": 33.3, "Mean_Cq": 37.8, "SD_Cq": float("nan"), "Mean_Tm_C": 78.6, "SD_Tm_C": float("nan")},
        ]),
        ta,
    )
    s_num2 = build_component_summary_slides(prs, layout, s_num, "23-12-2026", {}, "Bipin", ta, enriched)
    assert s_num2 == s_num + 1  # single 2x2 summary slide for all 24 targets

    # High-replicate continuation: n=24 -> 1 continuation slide; n=50 -> 2 continuation slides
    rep24 = pd.DataFrame([{"Well": f"A{i}", "Amplified": i % 5 != 0, "Cq": 35.0 if i % 5 != 0 else float("nan"), "Tm_C": 84.0, "Melt_Peak_dFdT": 900.0} for i in range(24)])
    assert add_high_rep_continuation_slides(prs, layout, s_num2, "23-12-2026", {}, "Bipin", "Title", "Sub", rep24) == s_num2 + 1
    rep50 = pd.DataFrame([{"Well": f"B{i}", "Amplified": True, "Cq": 36.0, "Tm_C": 84.0, "Melt_Peak_dFdT": 900.0} for i in range(50)])
    assert add_high_rep_continuation_slides(prs, layout, s_num2, "23-12-2026", {}, "Bipin", "Title", "Sub", rep50) == s_num2 + 2


def test_review_fixes_target_assignments_parsing_and_reports():
    from qpcr_pipeline.target_assignments import parse_target_assignments_from_md
    from qpcr_pipeline.design_parser import _extract_section_body, _parse_md_table
    from qpcr_pipeline.target_report_sections import format_target_assignments_tex, format_target_assignments_typst

    # 1) Total RNA input preserved (not treated as total row); single-target matrix (2 cols) accepted
    md = (
        "### Target Assignments\n"
        "| Component (µl / 10 µl rxn) | Target 1 |\n"
        "| --- | --- |\n"
        "| Primer (5 µM) | 0.4 |\n"
        "| Primer (10 µM) | 0.2 |\n"
        "| Total RNA input | 1.0 |\n"
        "| Total | 10 |\n"
    )
    ta = parse_target_assignments_from_md(_extract_section_body, _parse_md_table, md)
    assert ta is not None
    assert ta["targets"] == ["Target 1"]
    assert any(c["raw_label"] == "Total RNA input" for c in ta["components"])

    # 2) Colliding base names produce distinct final-concentration columns
    sdf = pd.DataFrame([{
        "Oligo_Combination": ta["display_names"]["Target 1"],
        "Annealing_Temp_C": 60.0,
        "Template": "S1",
        "Replicates_Amplified": "3/3",
        "Amp_Pct": 100.0,
        "Mean_Cq": 20.0,
        "SD_Cq": 0.1,
        "Mean_Tm_C": 82.0,
        "SD_Tm_C": 0.1,
        "Specificity_Assessment": "Specific",
    }])
    enriched = enrich_summary_with_assignments(sdf, ta)
    assert "Primer (5 µM) [final µM]" in enriched.columns
    assert "Primer (10 µM) [final µM]" in enriched.columns
    assert enriched["Primer (5 µM) [final µM]"].iloc[0] == pytest.approx(0.2)
    assert enriched["Primer (10 µM) [final µM]"].iloc[0] == pytest.approx(0.2)

    # 3) LaTeX and Typst reports include Derived Final Concentrations
    tex = format_target_assignments_tex(ta, enriched, lambda s: s)
    assert "Derived Final Concentrations" in tex
    typ = format_target_assignments_typst(ta, enriched, lambda h, r, **kw: "\n".join([" | ".join(h)] + [" | ".join(x) for x in r]))
    assert "Derived Final Concentrations" in typ


def test_review_fixes_pptx_pivot_and_crossval(tmp_path):
    import zipfile
    from qpcr_pipeline.crossvalidation import crossvalidate_eds_with_rdml
    from qpcr_pipeline.pptx_pivot_helpers import _build_flat_summary_slide, _build_quant_per_set_slides

    cols, rows = _sample_24_matrix()
    ta = parse_target_assignments_table(cols, rows)
    prs = Presentation()
    prs.slide_width, prs.slide_height = Inches(13.333333), Inches(7.5)
    layout = prs.slide_layouts[6]

    # 1) 32-target flat summary chunks vertically (2 slides) and keeps per-sample specificity
    rows_32 = []
    for i in range(1, 33):
        rows_32.append({
            "Raw_Target": f"Target {i}", "Oligo_Combination": f"Combo {i}",
            "Annealing_Temp_C": 60.0, "Template": "S1", "Replicates_Amplified": "3/3",
            "Amp_Pct": 100.0, "Mean_Cq": 20.0, "SD_Cq": 0.1, "Mean_Tm_C": 82.0, "SD_Tm_C": 0.1,
            "Specificity_Assessment": "Specific",
        })
        rows_32.append({
            "Raw_Target": f"Target {i}", "Oligo_Combination": f"Combo {i}",
            "Annealing_Temp_C": 60.0, "Template": "NTC", "Replicates_Amplified": "1/3",
            "Amp_Pct": 33.3, "Mean_Cq": 37.0, "SD_Cq": 0.2, "Mean_Tm_C": 78.0, "SD_Tm_C": 0.1,
            "Specificity_Assessment": "NTC hit",
        })
    df32 = pd.DataFrame(rows_32)
    s_end = _build_flat_summary_slide(prs, layout, 2, "23-12-2026", {}, "Bipin", df32, ["S1", "NTC"], include_specificity=True)
    assert s_end == 4  # 32 / 18 -> 2 slides
    tbl_texts = "\n".join(c.text for sh in prs.slides[0].shapes if sh.has_table for row in sh.table.rows for c in row.cells)
    assert "NTC: NTC hit" in tbl_texts

    # 2) quant_per_set renders R_Squared (not R2) and includes Specificity when requested
    prs2 = Presentation()
    prs2.slide_width, prs2.slide_height = Inches(13.333333), Inches(7.5)
    t1_disp = ta["display_names"]["Target 1"]
    q_df = pd.DataFrame([{
        "Raw_Target": "Target 1", "Oligo_Combination": t1_disp, "Annealing_Temp_C": 60.0,
        "Template": "Std1", "Replicates_Amplified": "3/3", "Amp_Pct": 100.0,
        "Mean_Cq": 18.0, "SD_Cq": 0.1, "Mean_Tm_C": 82.0, "SD_Tm_C": 0.1,
        "Specificity_Assessment": "Specific",
    }])
    curve_df = pd.DataFrame([{"Oligo_Combination": t1_disp, "R_Squared": 0.997, "Efficiency_Pct": 98.4}])
    _build_quant_per_set_slides(
        prs2, prs2.slide_layouts[6], 2, "23-12-2026", {}, "Bipin", ta,
        [(ta["oligo_sets"]["Target 1"], ["Target 1"])], q_df, ["Std1"], curve_df,
        include_specificity=True,
    )
    q_data_txt = "\n".join(
        c.text
        for sh in prs2.slides[0].shapes
        if sh.has_table
        for r_idx, row in enumerate(sh.table.rows)
        if r_idx > 0
        for c in row.cells
    )
    assert "0.997" in q_data_txt and "98.4%" in q_data_txt and "Specific" in q_data_txt

    # 3) Unmatched run target retained in enriched_df appears in grouped summary slides
    prs3 = Presentation()
    prs3.slide_width, prs3.slide_height = Inches(13.333333), Inches(7.5)
    e_unmatched = pd.DataFrame([
        {
            "Raw_Target": "Target 1", "Oligo_Combination": t1_disp, "Annealing_Temp_C": 60.0,
            "Template": "S1", "Replicates_Amplified": "3/3", "Amp_Pct": 100.0,
            "Mean_Cq": 20.0, "SD_Cq": 0.1, "Mean_Tm_C": 82.0, "SD_Tm_C": 0.1,
        },
        {
            "Raw_Target": "EXTRA_UNMATCHED", "Oligo_Combination": "EXTRA_UNMATCHED", "Annealing_Temp_C": 60.0,
            "Template": "S1", "Replicates_Amplified": "3/3", "Amp_Pct": 100.0,
            "Mean_Cq": 22.0, "SD_Cq": 0.1, "Mean_Tm_C": 81.0, "SD_Tm_C": 0.1,
        },
    ])
    build_component_summary_slides(prs3, prs3.slide_layouts[6], 2, "23-12-2026", {}, "Bipin", ta, e_unmatched)
    all_s3 = "\n".join(
        (sh.text_frame.text if sh.has_text_frame else "") +
        ("\n".join(c.text for row in sh.table.rows for c in row.cells) if sh.has_table else "")
        for s in prs3.slides for sh in s.shapes
    )
    assert "EXTRA_UNMATCHED" in all_s3

    # 4) crossvalidate_eds_with_rdml matches Raw_Target against RDML target
    rdml = tmp_path / "15-01-2026 - CV.rdml"
    xml = (
        '<?xml version="1.0" encoding="UTF-8"?>'
        '<rdml xmlns="http://www.rdml.org" version="1.1">'
        '<experiment id="E"><run id="R"><pcrFormat><rows>8</rows><columns>12</columns></pcrFormat>'
        '<react id="1"><sample id="S1"/><data><tar id="Target 1"/><cq>20.0</cq>'
        '<adp><cyc>1</cyc><fluor>100</fluor></adp><adp><cyc>2</cyc><fluor>200</fluor></adp>'
        '</data></react></run></experiment></rdml>'
    )
    with zipfile.ZipFile(rdml, "w") as zf:
        zf.writestr("rdml_data.xml", xml)
    eds_wells = [{"Well": "A1", "Template": "S1", "Oligo_Combination": "Renamed Display", "Raw_Target": "Target 1", "Cq": 20.1, "Tm_C": float("nan")}]
    cv_df, _ = crossvalidate_eds_with_rdml({}, eds_wells, rdml, tol=0.5)
    assert bool(cv_df["Label_Match"].iloc[0]) is True
    assert cv_df["EDS_Target"].iloc[0] == "Target 1"


def test_1x2_unmatched_target_and_disambiguated_alias_identity():
    from qpcr_pipeline.target_report_sections import format_target_assignments_md
    from qpcr_pipeline.pptx_pivot_helpers import _build_quant_per_set_slides

    cols = ["Component (µl / 10 µl rxn)", "Target 1"]
    rows = [
        ["Primer 1 (10 µM)", "0.4"],
        ["Primer 2 (10 µM)", "0.4"],
        ["Water", "9.2"],
        ["Total", "10"],
    ]
    ta = parse_target_assignments_table(cols, rows)

    # 1) 1 matrix target with primer + 1 unmatched run target -> 1x2 layout without KeyError
    e_1x2 = pd.DataFrame([
        {
            "Raw_Target": "Target 1", "Assignment_Key": "Target 1",
            "Oligo_Combination": ta["display_names"]["Target 1"],
            "Annealing_Temp_C": 60.0, "Template": "S1", "Replicates_Amplified": "3/3",
            "Amp_Pct": 100.0, "Mean_Cq": 20.0, "SD_Cq": 0.1, "Mean_Tm_C": 82.0, "SD_Tm_C": 0.1,
        },
        {
            "Raw_Target": "ORPHAN_TGT", "Assignment_Key": "ORPHAN_TGT",
            "Oligo_Combination": "ORPHAN_TGT",
            "Annealing_Temp_C": 60.0, "Template": "S1", "Replicates_Amplified": "3/3",
            "Amp_Pct": 100.0, "Mean_Cq": 24.0, "SD_Cq": 0.1, "Mean_Tm_C": 80.5, "SD_Tm_C": 0.1,
        },
    ])
    prs = Presentation()
    prs.slide_width, prs.slide_height = Inches(13.333333), Inches(7.5)
    s_next = build_component_summary_slides(prs, prs.slide_layouts[6], 2, "25-12-2026", {}, "Bipin", ta, e_1x2)
    assert s_next == 3  # single 1x2 slide
    txt = "\n".join(
        (sh.text_frame.text if sh.has_text_frame else "") +
        ("\n".join(c.text for r in sh.table.rows for c in r.cells) if sh.has_table else "")
        for sh in prs.slides[0].shapes
    )
    assert "ORPHAN_TGT" in txt and "Primer 1" in txt

    # 2) Distinct run targets (T1 and Target 1) stay separate through enrichment, MD pivot, and quant_per_set curve lookup
    wells_df = pd.DataFrame([
        {"Oligo_Combination": "Primer 1 + Primer 2 (T1)", "Raw_Target": "T1"},
        {"Oligo_Combination": "Primer 1 + Primer 2 (Target 1)", "Raw_Target": "Target 1"},
    ])
    sdf = pd.DataFrame([
        {
            "Oligo_Combination": "Primer 1 + Primer 2 (T1)", "Annealing_Temp_C": 60.0, "Template": "Std1",
            "Replicates_Amplified": "3/3", "Amp_Pct": 100.0, "Mean_Cq": 18.0, "SD_Cq": 0.1, "Mean_Tm_C": 82.0, "SD_Tm_C": 0.1,
        },
        {
            "Oligo_Combination": "Primer 1 + Primer 2 (Target 1)", "Annealing_Temp_C": 60.0, "Template": "Std1",
            "Replicates_Amplified": "3/3", "Amp_Pct": 100.0, "Mean_Cq": 21.0, "SD_Cq": 0.1, "Mean_Tm_C": 83.0, "SD_Tm_C": 0.1,
        },
    ])
    enriched = enrich_summary_with_assignments(sdf, ta, wells_df=wells_df)
    assert list(enriched["Raw_Target"]) == ["T1", "Target 1"]
    assert list(enriched["Assignment_Key"]) == ["Target 1", "Target 1"]
    md = format_target_assignments_md(ta, enriched)
    assert "| T1 |" in md and "| Target 1 |" in md

    curve_df = pd.DataFrame([
        {"Oligo_Combination": "Primer 1 + Primer 2 (T1)", "R_Squared": 0.991, "Efficiency_Pct": 95.1},
        {"Oligo_Combination": "Primer 1 + Primer 2 (Target 1)", "R_Squared": 0.998, "Efficiency_Pct": 99.8},
    ])
    prs2 = Presentation()
    prs2.slide_width, prs2.slide_height = Inches(13.333333), Inches(7.5)
    _build_quant_per_set_slides(
        prs2, prs2.slide_layouts[6], 2, "25-12-2026", {}, "Bipin", ta,
        [(ta["oligo_sets"]["Target 1"], ["T1", "Target 1"])], enriched, ["Std1"], curve_df,
    )
    q_txt = "\n".join(c.text for sh in prs2.slides[0].shapes if sh.has_table for r in sh.table.rows for c in r.cells)
    assert "0.991" in q_txt and "95.1%" in q_txt
    assert "0.998" in q_txt and "99.8%" in q_txt


def test_triage_fixes_edge_cases():
    from qpcr_pipeline.standard_curve import _match_md_entry
    from qpcr_pipeline.target_report_sections import format_target_assignments_tex, format_target_assignments_typst
    from qpcr_pipeline.pptx_pivot_helpers import _build_flat_summary_slide, _summarize_target_specificity

    # 1) Duplicate target headers raise InputError
    with pytest.raises(Exception, match="duplicate"):
        parse_target_assignments_table(
            ["Component (µl / 10 µl rxn)", "Target 1", "Target 1"],
            [["Primer 1 (10 µM)", "0.4", "0.5"]],
        )

    # 2) Header volume vs Total disagreement emits warning
    ta_mismatch = parse_target_assignments_table(
        ["Component (µl / 20 µl rxn)", "Target 1"],
        [["Primer 1 (10 µM)", "0.4"], ["Water", "9.6"], ["Total", "10"]],
    )
    assert any("disagrees with header" in w for w in ta_mismatch["warnings"])

    # 3) PDF headers disambiguate distinct stocks & LaTeX uses \resizebox
    ta_dup_stock = parse_target_assignments_table(
        ["Component (µl / 10 µl rxn)", "Target 1"],
        [["Primer (5 µM)", "0.4"], ["Primer (10 µM)", "0.2"], ["Water", "9.4"], ["Total", "10"]],
    )
    tex = format_target_assignments_tex(ta_dup_stock, None, lambda s: s)
    assert r"\resizebox{\textwidth}{!}" in tex
    assert "Primer (5 µM)" in tex and "Primer (10 µM)" in tex
    typ = format_target_assignments_typst(ta_dup_stock, None, lambda h, r, **kw: " | ".join(h))
    assert "Primer (5 µM)" in typ and "Primer (10 µM)" in typ

    # 4) _match_md_entry prefers Oligo_Combination over Raw_Target
    entries = [
        {"sample": "S1", "target": "Target 1", "conc": 10.0},
        {"sample": "S1", "target": "Display A", "conc": 99.0},
    ]
    assert _match_md_entry({"Template": "S1", "Oligo_Combination": "Display A", "Raw_Target": "Target 1"}, entries)["conc"] == 99.0

    # 5) _summarize_target_specificity and flat summary preserve multiple temperatures
    mt_df = pd.DataFrame([
        {
            "Raw_Target": "Target 1", "Oligo_Combination": "Combo 1", "Annealing_Temp_C": 58.0,
            "Template": "S1", "Replicates_Amplified": "3/3", "Amp_Pct": 100.0,
            "Mean_Cq": 20.0, "SD_Cq": 0.1, "Mean_Tm_C": 82.0, "SD_Tm_C": 0.1,
            "Specificity_Assessment": "Specific",
        },
        {
            "Raw_Target": "Target 1", "Oligo_Combination": "Combo 1", "Annealing_Temp_C": 60.0,
            "Template": "S1", "Replicates_Amplified": "3/3", "Amp_Pct": 100.0,
            "Mean_Cq": 19.2, "SD_Cq": 0.1, "Mean_Tm_C": 82.1, "SD_Tm_C": 0.1,
            "Specificity_Assessment": "Non-specific",
        },
    ])
    spec = _summarize_target_specificity(mt_df, ["S1"])
    assert "58°C=Specific" in spec and "60°C=Non-specific" in spec
    prs = Presentation()
    prs.slide_width, prs.slide_height = Inches(13.333333), Inches(7.5)
    _build_flat_summary_slide(prs, prs.slide_layouts[6], 2, "25-12-2026", {}, "Bipin", mt_df, ["S1"], include_specificity=True)
    ftxt = "\n".join(c.text for sh in prs.slides[0].shapes if sh.has_table for r in sh.table.rows for c in r.cells)
    assert "58°C:" in ftxt and "60°C:" in ftxt


def test_raw_matrix_paginates_component_rows():
    cols = ["Component (µl / 20 µl rxn)", "Target 1"]
    rows = [[f"Oligo_{i} (10 µM)", "0.2"] for i in range(1, 31)] + [["Total", "6.0"]]
    ta = parse_target_assignments_table(cols, rows)
    prs = Presentation()
    prs.slide_width, prs.slide_height = Inches(13.333333), Inches(7.5)
    s_next = build_reaction_setup_slides(prs, prs.slide_layouts[6], 2, "25-12-2026", {}, "Bipin", ta)
    # 1 Table A+B slide + 2 raw matrix row-chunk slides (20 + 10+Total)
    assert s_next == 5
    for s in list(prs.slides)[1:]:
        for sh in s.shapes:
            if sh.has_table:
                assert (sh.top + sh.height) <= Inches(7.5)


def test_duplicate_component_and_total_rows_rejected():
    with pytest.raises(Exception, match="duplicate component"):
        parse_target_assignments_table(
            ["Component (µl / 10 µl rxn)", "Target 1"],
            [["Primer (5 µM)", "0.4"], ["Primer  (5 µM)", "0.6"]],
        )
    with pytest.raises(Exception, match="duplicate Total"):
        parse_target_assignments_table(
            ["Component (µl / 10 µl rxn)", "Target 1"],
            [["Primer (5 µM)", "0.4"], ["Total", "10"], ["Total rxn", "10"]],
        )


def test_component_nl_unit_preserved_and_missing_unit_warns():
    ta_nl = parse_target_assignments_table(
        ["Component (nl)", "Target 1"],
        [["Primer 1 (10 µM)", "400"], ["Water", "9600"], ["Total", "10000"]],
    )
    assert ta_nl["vol_unit"] == "nl"
    assert ta_nl["rxn_vol"] == pytest.approx(10000.0)
    sdf = pd.DataFrame([{
        "Oligo_Combination": ta_nl["display_names"]["Target 1"], "Annealing_Temp_C": 60.0,
        "Template": "S1", "Replicates_Amplified": "3/3", "Amp_Pct": 100.0,
        "Mean_Cq": 20.0, "SD_Cq": 0.1, "Mean_Tm_C": 82.0, "SD_Tm_C": 0.1,
    }])
    enr = enrich_summary_with_assignments(sdf, ta_nl)
    assert "Primer 1 (10 µM) [nl]" in enr.columns
    assert enr["Primer 1 [final µM]"].iloc[0] == pytest.approx(0.4)

    ta_none = parse_target_assignments_table(
        ["Component", "Target 1"],
        [["Primer 1 (10 µM)", "0.4"], ["Total", "10"]],
    )
    assert ta_none["vol_unit"] is None
    assert any("volume unit not recorded" in w for w in ta_none["warnings"])


def test_report_pivots_preserve_multiple_annealing_temperatures():
    from qpcr_pipeline.target_report_sections import (
        format_target_assignments_md,
        format_target_assignments_tex,
        format_target_assignments_typst,
    )

    ta = parse_target_assignments_table(
        ["Component (µl / 10 µl rxn)", "Target 1"],
        [["Primer 1 (10 µM)", "0.4"], ["Water", "9.6"], ["Total", "10"]],
    )
    enr = pd.DataFrame([
        {
            "Raw_Target": "Target 1", "Assignment_Key": "Target 1", "Oligo_Combination": "Primer 1",
            "Annealing_Temp_C": 58.0, "Template": "S1", "Replicates_Amplified": "3/3",
            "Amp_Pct": 100.0, "Mean_Cq": 21.0, "SD_Cq": 0.1, "Mean_Tm_C": 82.0, "SD_Tm_C": 0.1,
        },
        {
            "Raw_Target": "Target 1", "Assignment_Key": "Target 1", "Oligo_Combination": "Primer 1",
            "Annealing_Temp_C": 62.0, "Template": "S1", "Replicates_Amplified": "3/3",
            "Amp_Pct": 100.0, "Mean_Cq": 19.5, "SD_Cq": 0.1, "Mean_Tm_C": 82.1, "SD_Tm_C": 0.1,
        },
    ])
    md = format_target_assignments_md(ta, enr)
    assert "Target 1 (58 °C)" in md and "Target 1 (62 °C)" in md
    tex = format_target_assignments_tex(ta, enr, lambda s: s)
    assert "Target 1 (58 °C)" in tex and "Target 1 (62 °C)" in tex
    typ = format_target_assignments_typst(ta, enr, lambda h, r, **kw: "\n".join(" | ".join(x) for x in r))
    assert "Target 1 (58 °C)" in typ and "Target 1 (62 °C)" in typ


def test_typst_oligo_set_headings_are_escaped():
    from qpcr_pipeline.target_report_sections import format_target_assignments_typst

    ta = parse_target_assignments_table(
        ["Component (µl / 10 µl rxn)", "Target 1"],
        [["Primer#A (10 µM)", "0.4"], ["Water", "9.6"], ["Total", "10"]],
    )
    enr = pd.DataFrame([{
        "Raw_Target": "Target 1", "Assignment_Key": "Target 1", "Oligo_Combination": "Primer#A",
        "Annealing_Temp_C": 60.0, "Template": "S1", "Replicates_Amplified": "3/3",
        "Amp_Pct": 100.0, "Mean_Cq": 20.0, "SD_Cq": 0.1, "Mean_Tm_C": 82.0, "SD_Tm_C": 0.1,
    }])
    typ = format_target_assignments_typst(ta, enr, lambda h, r, **kw: "TBL")
    assert "== Primer\\#A" in typ


def test_rxn_vol_normalized_to_component_vol_unit():
    ta = parse_target_assignments_table(
        ["Component (µl / 0.01 ml rxn)", "Target 1"],
        [["Primer 1 (10 µM)", "0.4"], ["Water", "9.6"], ["Total", "10"]],
    )
    assert ta["vol_unit"] == "µl"
    assert ta["rxn_vol"] == pytest.approx(10.0)
    assert ta["final_concs"]["Target 1"]["Primer 1 (10 µM)"] == pytest.approx(0.4)


def test_arch_review_fixes(tmp_path):
    from qpcr_pipeline.plotting import plot_oligo_combined
    from qpcr_pipeline.standard_curve import _match_md_entry
    from qpcr_pipeline.target_assignments import sanitize_csv_dataframe
    from qpcr_pipeline.target_report_sections import format_target_assignments_md

    # 1) Unknown vol_unit preserved as unit n/r (never silently µl)
    ta_none = parse_target_assignments_table(
        ["Component", "Target 1"],
        [["Primer 1 (10 µM)", "0.4"], ["Total", "10"]],
    )
    assert ta_none["vol_unit"] is None
    enr = enrich_summary_with_assignments(
        pd.DataFrame([{
            "Oligo_Combination": ta_none["display_names"]["Target 1"], "Annealing_Temp_C": 60.0,
            "Template": "S1", "Replicates_Amplified": "3/3", "Amp_Pct": 100.0,
            "Mean_Cq": 20.0, "SD_Cq": 0.1, "Mean_Tm_C": 82.0, "SD_Tm_C": 0.1,
        }]),
        ta_none,
    )
    assert "Primer 1 (10 µM) [unit n/r]" in enr.columns
    assert "µl" not in format_target_assignments_md(ta_none, enr)

    # 2) _match_md_entry prevents a renamed target from stealing another target's raw concentration row
    entries = [
        {"sample": "S1", "target": "T_B", "conc": 50.0},
    ]
    w_renamed = {"Template": "S1", "Oligo_Combination": "T_B", "Raw_Target": "T_A"}
    w_owner = {"Template": "S1", "Oligo_Combination": "Disp B", "Raw_Target": "T_B"}
    assert _match_md_entry(w_renamed, entries, reserved_raw_targets={"T_A", "T_B"}) is None
    assert _match_md_entry(w_owner, entries, reserved_raw_targets={"T_A", "T_B"})["conc"] == 50.0

    # 3) sanitize_csv_dataframe neutralizes formula prefixes while preserving numeric strings
    san = sanitize_csv_dataframe(pd.DataFrame({"label": ["=SUM(A1)", "+CMD", "-1.5", "@foo", "ok"]}))
    assert list(san["label"]) == ["'=SUM(A1)", "'+CMD", "-1.5", "'@foo", "ok"]

    # 4) plot_oligo_combined allocates distinct stems across PCR_Cycle and Target_PCR_Cycle
    png_d = tmp_path / "png"; svg_d = tmp_path / "svg"
    png_d.mkdir(); svg_d.mkdir()
    reserved = {"PCR_Cycle"}
    wells1 = [{"Well": "A1", "Oligo_Combination": "PCR_Cycle", "Annealing_Temp_C": 60.0, "Template": "S1", "cycs": [1, 2], "fls": [1.0, 2.0], "tmps": [], "dflt": []}]
    wells2 = [{"Well": "A2", "Oligo_Combination": "Target_PCR_Cycle", "Annealing_Temp_C": 60.0, "Template": "S1", "cycs": [1, 2], "fls": [1.0, 2.0], "tmps": [], "dflt": []}]
    out_p1 = plot_oligo_combined("PCR_Cycle", wells1, png_d, svg_d, "run", {"S1": "#00897B"}, reserved_stems=reserved)
    out_p2 = plot_oligo_combined("Target_PCR_Cycle", wells2, png_d, svg_d, "run", {"S1": "#00897B"}, reserved_stems=reserved)
    assert out_p1.stem == "run - Target_PCR_Cycle"
    assert out_p2.stem != out_p1.stem

    # 5) Legacy merge_concentrations (use_reserved_raw=False) preserves mapped-name match
    from qpcr_pipeline.standard_curve import merge_concentrations
    leg_wells = [
        {"Well": "A1", "Template": "S1", "Oligo_Combination": "T_B", "Raw_Target": "T_A"},
        {"Well": "A2", "Template": "S1", "Oligo_Combination": "Disp B", "Raw_Target": "T_B"},
    ]
    leg_out = merge_concentrations(
        leg_wells, {"sample_concentrations": [{"sample": "S1", "target": "T_B", "concentration": 50.0, "unit": "copies/ul"}]},
        validate_curves=False, use_reserved_raw=False,
    )
    assert leg_out[0]["Concentration"] == pytest.approx(50.0)

    # 6) Per-sample reserved_raw allows S1's display match even when S2 uses that name as a raw target
    ps_wells = [
        {"Well": "A1", "Template": "S1", "Oligo_Combination": "T_X", "Raw_Target": "T_A"},
        {"Well": "A2", "Template": "S2", "Oligo_Combination": "Disp X", "Raw_Target": "T_X"},
    ]
    ps_out = merge_concentrations(
        ps_wells, {"sample_concentrations": [{"sample": "S1", "target": "T_X", "concentration": 25.0, "unit": "copies/ul"}]},
        validate_curves=False, use_reserved_raw=True,
    )
    assert ps_out[0]["Concentration"] == pytest.approx(25.0)
