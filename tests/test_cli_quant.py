"""End-to-end CLI integration tests for quantitative standard-curve and LoB/LoD/LoQ workflows."""

import builtins
import json
import sys
import zipfile

import numpy as np
import pandas as pd
import pytest
from pptx import Presentation

from qpcr_pipeline import cli


def _write_quant_eds(path, *, include_third_level=True):
    slope = -3.321928094887362
    intercept = 40.0
    wells_setup = []
    wells_res = []
    idx = 0
    # 2 NTC blanks
    for b in range(2):
        wells_setup.append({"index": idx, "sampleName": f"NTC_{b}", "targetAssignments": [{"targetName": "T1", "task": "NTC"}]})
        wells_res.append({"wellIndex": idx, "reactionResults": [{"targetName": "T1", "task": "NTC", "amplificationResult": {"cq": -1.0, "deltaRn": [0.01] * 10}, "meltResult": {"derivativeRnTemperatures": [60.0, 80.0, 95.0], "derivativeRn": [0.0, 0.2, 0.0]}}]})
        idx += 1

    levels = [1e5, 1e4, 1e3] if include_third_level else [1e5, 1e4]
    for cid_prefix, offset in (("W", 0.0), ("B", 0.5)):
        for conc in levels:
            cq = intercept + offset + slope * np.log10(conc)
            sname = f"STD-{cid_prefix}-{int(conc)}"
            wells_setup.append({"index": idx, "sampleName": sname, "targetAssignments": [{"targetName": "T1", "task": "STANDARD", "quantity": conc}]})
            wells_res.append({"wellIndex": idx, "reactionResults": [{"targetName": "T1", "task": "STANDARD", "amplificationResult": {"cq": float(cq), "deltaRn": [0.1] * 10}, "meltResult": {"derivativeRnTemperatures": [60.0, 80.0, 95.0], "derivativeRn": [0.0, 5.0, 0.0]}}]})
            idx += 1

    # 1 unknown in Water
    wells_setup.append({"index": idx, "sampleName": "UNK_W", "targetAssignments": [{"targetName": "T1", "task": "UNKNOWN"}]})
    wells_res.append({"wellIndex": idx, "reactionResults": [{"targetName": "T1", "task": "UNKNOWN", "amplificationResult": {"cq": float(intercept + slope * np.log10(5e3)), "deltaRn": [0.1] * 10}, "meltResult": {"derivativeRnTemperatures": [60.0, 80.0, 95.0], "derivativeRn": [0.0, 5.0, 0.0]}}]})

    with zipfile.ZipFile(path, "w") as zf:
        zf.writestr("summary.json", json.dumps({"name": "QuantTest", "blockType": "BLOCK_96W"}))
        zf.writestr("setup/plate_setup.json", json.dumps({"blockType": "BLOCK_96W", "wells": wells_setup}))
        zf.writestr("primary/analysis_result.json", json.dumps({"wellResults": wells_res}))
        zf.writestr("primary/multicomponent_data.json", json.dumps({"wellData": []}))


def _write_curve_md(path, *, include_third_level=True):
    levels = [1e5, 1e4, 1e3] if include_third_level else [1e5, 1e4]
    lines = ["Operator: Jane Doe", "", "## Sample Concentrations", "| Sample | Curve_ID |", "| --- | --- |"]
    for cid_prefix, cname in (("W", "Water"), ("B", "Buffer_X")):
        for conc in levels:
            lines.append(f"| STD-{cid_prefix}-{int(conc)} | {cname} |")
    lines.append("| UNK_W | Water |")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def test_cli_quant_auto_activates_with_multi_matrix_and_reports(tmp_path, monkeypatch):
    eds = tmp_path / "14-12-2026 - QuantMatrix.eds"
    md = tmp_path / "14-12-2026 - QuantMatrix.md"
    _write_quant_eds(eds)
    _write_curve_md(md)

    monkeypatch.setattr(sys, "argv", ["qpcr-analyze", str(eds), "--stage", "all"])
    cli.main()
    out = cli.output_dir_for(eds)

    sc_csv = out / "csv" / "14-12-2026 - QuantMatrix_standard_curve.csv"
    lod_csv = out / "csv" / "14-12-2026 - QuantMatrix_lod_loq.csv"
    assert sc_csv.is_file()
    assert lod_csv.is_file()
    sc_df = pd.read_csv(sc_csv)
    assert set(sc_df["Curve_ID"]) == {"Water", "Buffer_X"}
    assert (sc_df["Status"] == "OK").all()

    assert (out / "png" / "14-12-2026 - QuantMatrix - Cq_Comparison_By_Matrix.png").is_file()
    assert (out / "png" / "14-12-2026 - QuantMatrix - Standard_Curve_Water.png").is_file()
    assert (out / "svg" / "14-12-2026 - QuantMatrix - Standard_Curve_Buffer_X.svg").is_file()
    assert (out / "png" / "14-12-2026 - QuantMatrix - LoD_Probit_Water.png").is_file()

    md_txt = (out / "markdown" / "14-12-2026 - QuantMatrix.md").read_text(encoding="utf-8")
    assert "## Quantitative Standard Curve & Sensitivity Analysis" in md_txt
    assert md_txt.index("## Quantitative Standard Curve") < md_txt.index("## 6. QC & Diagnostics")

    prs = Presentation(str(out / "pptx" / "14-12-2026 - QuantMatrix.pptx"))
    last_title = next(sh.text for sh in prs.slides[-1].shapes if sh.has_text_frame and sh.text.strip())
    assert "QC & Diagnostics" in last_title

    prov = json.loads((out / "provenance.json").read_text(encoding="utf-8"))
    assert prov["status"] == "complete"
    assert "scipy" in prov["environment"]["packages"]
    assert "curve_id_sources" in prov["derived"]


def test_cli_lod_method_none_and_no_standard_curve_and_insufficient_levels(tmp_path, monkeypatch):
    # --lod-method none keeps standard_curve.csv but skips lod_loq.csv
    d1 = tmp_path / "case1"
    d1.mkdir()
    eds1 = d1 / "14-12-2026 - LodNone.eds"
    _write_quant_eds(eds1)
    _write_curve_md(d1 / "14-12-2026 - LodNone.md")
    monkeypatch.setattr(sys, "argv", ["qpcr-analyze", str(eds1), "--stage", "analyze", "--lod-method", "none"])
    cli.main()
    out1 = cli.output_dir_for(eds1)
    assert (out1 / "csv" / "14-12-2026 - LodNone_standard_curve.csv").is_file()
    assert not (out1 / "csv" / "14-12-2026 - LodNone_lod_loq.csv").exists()

    # --no-standard-curve skips both
    d2 = tmp_path / "case2"
    d2.mkdir()
    eds2 = d2 / "14-12-2026 - NoSC.eds"
    _write_quant_eds(eds2)
    _write_curve_md(d2 / "14-12-2026 - NoSC.md")
    monkeypatch.setattr(sys, "argv", ["qpcr-analyze", str(eds2), "--stage", "analyze", "--no-standard-curve"])
    cli.main()
    out2 = cli.output_dir_for(eds2)
    assert not (out2 / "csv" / "14-12-2026 - NoSC_standard_curve.csv").exists()

    # < 3 standard levels stays qualitative with warning
    d3 = tmp_path / "case3"
    d3.mkdir()
    eds3 = d3 / "14-12-2026 - TwoLvl.eds"
    _write_quant_eds(eds3, include_third_level=False)
    _write_curve_md(d3 / "14-12-2026 - TwoLvl.md", include_third_level=False)
    monkeypatch.setattr(sys, "argv", ["qpcr-analyze", str(eds3), "--stage", "analyze"])
    cli.main()
    out3 = cli.output_dir_for(eds3)
    assert not (out3 / "csv" / "14-12-2026 - TwoLvl_standard_curve.csv").exists()
    prov3 = json.loads((out3 / "provenance.json").read_text(encoding="utf-8"))
    assert any("without >= 3 valid concentration levels" in w for w in prov3["warnings"])


def test_cli_oligo_fluor_rejects_quant_flags_and_probit_preflight(tmp_path, monkeypatch, capsys):
    eds = tmp_path / "14-12-2026 - OligoGuard.eds"
    with zipfile.ZipFile(eds, "w") as zf:
        zf.writestr("summary.json", json.dumps({"name": "OG", "blockType": "BLOCK_96W"}))
        zf.writestr("setup/plate_setup.json", json.dumps({"blockType": "BLOCK_96W", "targets": [{"name": "P1", "reporter": "FAM"}], "wells": [{"index": 0, "sampleName": "Oligo", "targetAssignments": [{"targetName": "P1"}]}]}))
        zf.writestr("primary/multicomponent_data.json", json.dumps({"wellData": [{"wellIndex": 0, "temperatures": [25.0], "dyeData": [{"dyeName": "FAM", "fluorescences": [100.0]}]}]}))

    monkeypatch.setattr(sys, "argv", ["qpcr-analyze", str(eds), "--mode", "oligo-fluorescence", "--lod-method", "none"])
    with pytest.raises(SystemExit) as exc:
        cli.main()
    assert exc.value.code == 2
    assert "--lod-method" in capsys.readouterr().err

    # Preflight statsmodels missing -> fails fast before creating standard_curve.csv
    d4 = tmp_path / "case_probit"
    d4.mkdir()
    eds4 = d4 / "14-12-2026 - ProbitMissing.eds"
    _write_quant_eds(eds4)
    import importlib.util
    orig_find_spec = importlib.util.find_spec
    monkeypatch.setattr(importlib.util, "find_spec", lambda name, *a, **kw: None if name == "statsmodels" else orig_find_spec(name, *a, **kw))
    monkeypatch.setattr(sys, "argv", ["qpcr-analyze", str(eds4), "--stage", "analyze", "--lod-method", "probit"])
    with pytest.raises(SystemExit) as exc2:
        cli.main()
    assert exc2.value.code == 2
    assert "[probit]" in capsys.readouterr().err


def test_sample_color_map_distinct_for_many_samples_red_ntc_and_custom_override():
    from qpcr_pipeline.plotting import NTC_PALETTE, get_sample_color_map

    samples = [f"S{i}" for i in range(18)] + ["Dilution Buffer", "MilliQ"]
    cmap = get_sample_color_map(samples, ntc_samples=["Dilution Buffer", "MilliQ"], custom_colors={"S0": "#123456"})
    assert cmap["S0"] == "#123456"
    assert cmap["Dilution Buffer"] in NTC_PALETTE
    assert cmap["MilliQ"] in NTC_PALETTE
    assert cmap["Dilution Buffer"] != cmap["MilliQ"]
    assert len(set(cmap.values())) == len(samples)


def test_plot_cq_comparison_groups_by_role_and_places_legend_below(tmp_path, monkeypatch):
    import pandas as pd
    import qpcr_pipeline.plotting as plotting

    df_summary = pd.DataFrame([
        {"Oligo_Combination": "T1", "Annealing_Temp_C": 60.0, "Template": "NTC", "Mean_Cq": 38.0, "Mean_Cq_Adj": 38.0, "SD_Cq": 0.2},
        {"Oligo_Combination": "T1", "Annealing_Temp_C": 60.0, "Template": "SampleA", "Mean_Cq": 25.0, "Mean_Cq_Adj": 25.0, "SD_Cq": 0.1},
        {"Oligo_Combination": "T1", "Annealing_Temp_C": 60.0, "Template": "STD-1", "Mean_Cq": 15.0, "Mean_Cq_Adj": 15.0, "SD_Cq": 0.1},
        {"Oligo_Combination": "T1", "Annealing_Temp_C": 60.0, "Template": "POS", "Mean_Cq": 20.0, "Mean_Cq_Adj": 20.0, "SD_Cq": 0.1},
    ])
    role_map = {"NTC": "ntc", "SampleA": "sample", "STD-1": "standard", "POS": "positive"}
    cmap = plotting.get_sample_color_map(["NTC", "SampleA", "STD-1", "POS"], ntc_samples=["NTC"])

    captured = {}

    def _capture_save_dual(fig, png_dir, svg_dir, base_name, suffix, **kwargs):
        fig.canvas.draw()
        captured["patches"] = [(p.get_x() + p.get_width() / 2.0, p.get_height(), p.get_width()) for p in fig.axes[0].patches]
        captured["legends"] = [leg.get_texts()[i].get_text() for leg in fig.legends for i in range(len(leg.get_texts()))]
        captured["fig_legend_y"] = [leg.get_window_extent().y0 for leg in fig.legends] if fig.legends else []
        captured["ax_y0"] = fig.axes[0].get_window_extent().y0
        return png_dir / f"{base_name} - {suffix}.png"

    monkeypatch.setattr(plotting, "save_dual", _capture_save_dual)
    plotting.plot_cq_comparison(df_summary, tmp_path, tmp_path, "test_run", cmap, role_map=role_map)

    assert captured["legends"] == ["STD-1", "POS", "SampleA", "NTC"]
    xs = [x for x, _, _ in captured["patches"]]
    assert xs == sorted(xs)
    # Gap between adjacent different role groups > gap within same group (here each group has 1 bar, all > width)
    w = captured["patches"][0][2]
    assert all((xs[i + 1] - xs[i]) > w * 1.1 for i in range(len(xs) - 1))
    # Legend placed below the horizontal axis
    assert len(captured["legends"]) == 4
    assert captured["fig_legend_y"][0] < captured["ax_y0"]


def test_plot_single_panel_and_oligo_combined_place_legends_below(tmp_path, monkeypatch):
    import numpy as np
    import pandas as pd
    import qpcr_pipeline.plotting as plotting

    sub_df = pd.DataFrame([
        {"Well": "A1", "Template": "STD1", "Min_RFU": 0.0, "Max_RFU": 1.0},
        {"Well": "A2", "Template": "NTC", "Min_RFU": 0.0, "Max_RFU": 0.1},
    ])
    wells = [
        {"Well": "A1", "Oligo_Combination": "T1", "Annealing_Temp_C": 60.0, "Template": "STD1", "cycs": np.array([1, 2, 3]), "fls": np.array([0.1, 0.5, 1.0]), "tmps": np.array([70.0, 80.0]), "dflt": np.array([10.0, 100.0])},
        {"Well": "A2", "Oligo_Combination": "T1", "Annealing_Temp_C": 60.0, "Template": "NTC", "cycs": np.array([1, 2, 3]), "fls": np.array([0.0, 0.0, 0.0]), "tmps": np.array([70.0, 80.0]), "dflt": np.array([5.0, 6.0])},
    ]
    wells_lookup = {w["Well"]: w for w in wells}
    cmap = plotting.get_sample_color_map(["STD1", "NTC"], ntc_samples=["NTC"])

    recorded = []

    def _capture(fig, png_dir, svg_dir, base_name, suffix, **kwargs):
        fig.canvas.draw()
        if fig.legends:
            leg_y1 = fig.legends[0].get_window_extent().y1
            ax_y0 = min(ax.get_window_extent().y0 for ax in fig.axes)
            recorded.append((suffix, leg_y1, ax_y0))
        else:
            leg = fig.axes[0].get_legend()
            recorded.append((suffix, leg.get_window_extent().y1, fig.axes[0].get_window_extent().y0))
        return png_dir / f"{base_name} - {suffix}.png"

    monkeypatch.setattr(plotting, "save_dual", _capture)
    plotting.plot_single_panel("T1", 60.0, "A", sub_df, wells_lookup, tmp_path, tmp_path, "run", cmap)
    plotting.plot_oligo_combined("T1", wells, tmp_path, tmp_path, "run", cmap)

    assert len(recorded) == 3
    for suffix, leg_y1, ax_y0 in recorded:
        assert leg_y1 < ax_y0, f"Legend for {suffix} overlapped or sat above x-axis ({leg_y1} >= {ax_y0})"


def test_plot_standard_curves_distinct_colors_per_standard_and_legend_below(tmp_path, monkeypatch):
    import pandas as pd
    import qpcr_pipeline.plotting as plotting
    import qpcr_pipeline.quant_plotting as quant_plotting

    wells_df = pd.DataFrame([
        {"Oligo_Combination": "A1", "Annealing_Temp_C": 60.0, "Curve_ID": "default", "Control_Role": "standard", "Template": "STD1", "Concentration": 1e6, "Amplified": True, "Cq": 16.0},
        {"Oligo_Combination": "A1", "Annealing_Temp_C": 60.0, "Curve_ID": "default", "Control_Role": "standard", "Template": "STD2", "Concentration": 1e4, "Amplified": True, "Cq": 22.6},
        {"Oligo_Combination": "A1", "Annealing_Temp_C": 60.0, "Curve_ID": "default", "Control_Role": "standard", "Template": "STD3", "Concentration": 1e2, "Amplified": True, "Cq": 29.2},
    ])
    curve_df = pd.DataFrame([
        {"Oligo_Combination": "A1", "Annealing_Temp_C": 60.0, "Curve_ID": "default", "Conc_Unit": "copies", "Status": "OK", "Slope": -3.3, "Intercept": 35.8, "R_Squared": 0.9999, "Efficiency_Pct": 100.9},
    ])
    cmap = {"STD1": "#111111", "STD2": "#222222", "STD3": "#333333"}

    captured = {}

    def _capture(fig, png_dir, svg_dir, base_name, suffix, **kwargs):
        fig.canvas.draw()
        ax = fig.axes[0]
        leg = ax.get_legend()
        captured["labels"] = [t.get_text() for t in leg.get_texts()]
        captured["xlabel"] = ax.get_xlabel()
        captured["leg_y1"] = leg.get_window_extent().y1
        captured["ax_y0"] = ax.get_window_extent().y0
        captured["scatter_colors"] = [tuple(c.get_facecolor()[0]) for c in ax.collections]
        return png_dir / f"{base_name} - {suffix}.png"

    monkeypatch.setattr(quant_plotting, "save_dual", _capture)
    quant_plotting.plot_standard_curves(wells_df, curve_df, tmp_path, tmp_path, "run", color_map=cmap)

    assert captured["labels"][:3] == ["STD1", "STD2", "STD3"]
    assert any(lbl.startswith("Slope=") for lbl in captured["labels"])
    assert captured["xlabel"] == "log10(Concentration [copies])"
    assert len(set(captured["scatter_colors"])) == 3
    assert captured["leg_y1"] < captured["ax_y0"]

    curve_df["Conc_Unit"] = None
    quant_plotting.plot_standard_curves(wells_df, curve_df, tmp_path, tmp_path, "run", color_map=cmap)
    assert captured["xlabel"] == "log10(Concentration)"

    curve_df["Conc_Unit"] = float("nan")
    quant_plotting.plot_standard_curves(wells_df, curve_df, tmp_path, tmp_path, "run", color_map=cmap)
    assert captured["xlabel"] == "log10(Concentration)"


def test_all_standard_two_levels_qualitative_fallback_schema_qc_and_stage_all(tmp_path, monkeypatch):
    eds = tmp_path / "14-12-2026 - TwoLevelsOnly.eds"
    wells = [
        {"index": 0, "sampleName": "STD1", "targetAssignments": [{"targetName": "T1", "task": "STANDARD", "quantity": 1000.0}]},
        {"index": 1, "sampleName": "STD1", "targetAssignments": [{"targetName": "T1", "task": "STANDARD", "quantity": 1000.0}]},
        {"index": 2, "sampleName": "STD2", "targetAssignments": [{"targetName": "T1", "task": "STANDARD", "quantity": 100.0}]},
    ]
    cqs = {0: 20.0, 1: 23.0, 2: 24.0}
    with zipfile.ZipFile(eds, "w") as zf:
        zf.writestr("summary.json", json.dumps({"name": "TwoLevelsOnly", "blockType": "BLOCK_96W"}))
        zf.writestr("setup/plate_setup.json", json.dumps({"blockType": "BLOCK_96W", "wells": wells}))
        zf.writestr("primary/analysis_result.json", json.dumps({"wellResults": [
            {"wellIndex": i, "reactionResults": [{"targetName": "T1", "task": "STANDARD", "amplificationResult": {"cq": cqs[i], "deltaRn": [0.1] * 10}, "meltResult": {"derivativeRnTemperatures": [70.0, 82.5, 90.0], "derivativeRn": [10.0, 100.0, 5.0]}}]}
            for i in range(3)
        ]}))
        zf.writestr("primary/multicomponent_data.json", json.dumps({"wellData": []}))

    monkeypatch.setattr(sys, "argv", ["qpcr-analyze", str(eds), "--stage", "all"])
    cli.main()

    out_dir = tmp_path / "14-12-2026 - TwoLevelsOnly_eds"
    assert (out_dir / "png" / "14-12-2026 - TwoLevelsOnly - Cq_Comparison.png").exists()
    assert (out_dir / "pptx" / "14-12-2026 - TwoLevelsOnly.pptx").exists()
    assert (out_dir / "markdown" / "14-12-2026 - TwoLevelsOnly.md").exists()
    prov = json.loads((out_dir / "provenance.json").read_text(encoding="utf-8"))
    assert prov["status"] == "complete"
    md_text = (out_dir / "markdown" / "14-12-2026 - TwoLevelsOnly.md").read_text(encoding="utf-8")
    assert "Wide Cq spread" in md_text


def test_multi_temp_same_oligo_and_curve_retains_distinct_plots_and_slide_rows(tmp_path):
    from qpcr_pipeline.quant_plotting import plot_lod_probit, plot_standard_curves
    from qpcr_pipeline.quant_sections import build_quant_slides

    wells_df = pd.DataFrame([
        {"Oligo_Combination": "T1", "Annealing_Temp_C": t, "Curve_ID": "Water", "Control_Role": "standard", "Template": f"S{i}", "Concentration": c, "Amplified": True, "Cq": 15.0 + i * 3.3}
        for t in (60.0, 65.0)
        for i, c in enumerate((1e5, 1e4, 1e3))
    ])
    curve_df = pd.DataFrame([
        {"Oligo_Combination": "T1", "Annealing_Temp_C": t, "Curve_ID": "Water", "Conc_Unit": "copies", "Status": "OK", "Slope": -3.3, "Intercept": 35.0, "R_Squared": 0.999, "Efficiency_Pct": 100.9}
        for t in (60.0, 65.0)
    ])
    lod_df = pd.DataFrame([
        {"Oligo_Combination": "T1", "Annealing_Temp_C": 60.0, "Curve_ID": "Water", "Conc_Unit": "copies", "LoB": 0.0, "LoD_EP17": 100.0, "LoD_EP17_Method": "parametric", "LoD_Probit": np.nan, "Probit_Status": "SKIPPED", "LoQ": 100.0},
        {"Oligo_Combination": "T1", "Annealing_Temp_C": 65.0, "Curve_ID": "Water", "Conc_Unit": "copies", "LoB": 0.0, "LoD_EP17": 500.0, "LoD_EP17_Method": "parametric", "LoD_Probit": np.nan, "Probit_Status": "SKIPPED", "LoQ": 500.0},
    ])
    png_dir, svg_dir = tmp_path / "png", tmp_path / "svg"
    png_dir.mkdir(); svg_dir.mkdir()
    sc_paths = plot_standard_curves(wells_df, curve_df, png_dir, svg_dir, "mt")
    lod_paths = plot_lod_probit(wells_df, lod_df, png_dir, svg_dir, "mt")
    assert len(sc_paths) == 2 and len({p.name for p in sc_paths}) == 2
    assert len(lod_paths) == 2 and len({p.name for p in lod_paths}) == 2

    prs = Presentation()
    prs.slide_width, prs.slide_height = 12192000, 6858000
    build_quant_slides(prs, prs.slide_layouts[6], 1, "18-12-2026", {}, "Tester", curve_df, lod_df, [])
    tbl = [sh.table for sh in prs.slides[0].shapes if sh.has_table][0]
    assert [tbl.cell(1, 1).text, tbl.cell(2, 1).text] == ["60 °C", "65 °C"]
    assert tbl.cell(1, 8).text != tbl.cell(2, 8).text  # distinct LoD_EP17 per temp


def _make_synthetic_pptx_inputs(templates_spec):
    import numpy as np
    import pandas as pd

    wells_rows, wells_raw, summary_rows = [], [], []
    col_idx = 1
    for tmpl, role, n_rep, cq_base, conc in templates_spec:
        cqs = []
        for r in range(n_rep):
            row_ch = "A" if col_idx <= 24 else "B"
            col_num = ((col_idx - 1) % 24) + 1
            well_id = f"{row_ch}{col_num:02d}"
            col_idx += 1
            amp = cq_base is not None
            cq = (cq_base + 0.1 * r) if amp else np.nan
            tm = (83.0 + 0.1 * r) if amp else np.nan
            if amp:
                cqs.append(cq)
            wells_rows.append({
                "Well": well_id, "Row": row_ch, "Column": col_num,
                "Oligo_Combination": "TargetX", "Annealing_Temp_C": 60.0,
                "Template": tmpl, "Control_Role": role, "Task": role.upper(),
                "Sample_Type": role, "Fluor": "SYBR",
                "Concentration": conc, "Conc_Unit": "copies",
                "Amplified": amp, "Cq": cq, "Cq_Adj": cq if amp else 45.0,
                "Tm_C": tm, "Melt_Peak_dFdT": 1000.0 if amp else 10.0,
                "Min_RFU": 0.0, "Max_RFU": 1.0 if amp else 0.02,
            })
            wells_raw.append({
                "Well": well_id, "Oligo_Combination": "TargetX",
                "Annealing_Temp_C": 60.0, "Template": tmpl,
                "cycs": np.array([1, 20, 40]),
                "fls": np.array([0.0, 0.5, 1.0]) if amp else np.array([0.0, 0.0, 0.01]),
                "tmps": np.array([70.0, 83.0, 90.0]),
                "dflt": np.array([10.0, 1000.0, 10.0]) if amp else np.array([5.0, 10.0, 5.0]),
            })
        n_amp = len(cqs)
        mean_cq = float(np.mean(cqs)) if n_amp else np.nan
        sd_cq = float(np.std(cqs, ddof=1)) if n_amp > 1 else np.nan
        cv = (100.0 * sd_cq / mean_cq) if (n_amp > 1 and mean_cq > 0) else np.nan
        summary_rows.append({
            "Oligo_Combination": "TargetX", "Annealing_Temp_C": 60.0, "Template": tmpl,
            "Replicates_Amplified": f"{n_amp}/{n_rep}", "Amp_Pct": 100.0 * n_amp / n_rep,
            "Mean_Cq": mean_cq, "SD_Cq": sd_cq,
            "Mean_Cq_Adj": mean_cq if n_amp else 45.0,
            "Mean_Tm_C": 83.1 if n_amp else np.nan, "SD_Tm_C": 0.1 if n_amp > 1 else np.nan,
            "Melt_Curve_Analysis": "Peak" if n_amp else "No peak",
        })
    return pd.DataFrame(wells_rows), wells_raw, pd.DataFrame(summary_rows)


def test_pptx_classic_layout_for_max_optimization_15_replicates(tmp_path):
    from pptx import Presentation
    from qpcr_pipeline.plotting import get_sample_color_map, plot_cq_comparison, plot_oligo_combined
    from qpcr_pipeline.pptx_builder import build_pptx

    spec = [
        ("Hi", "positive", 3, 18.0, None),
        ("Med", "positive", 3, 24.0, None),
        ("Lo", "positive", 3, 30.0, None),
        ("NTC", "ntc", 6, None, None),
    ]
    wells_df, wells_raw, summary_df = _make_synthetic_pptx_inputs(spec)
    cmap = get_sample_color_map(["Hi", "Med", "Lo", "NTC"], ntc_samples=["NTC"])
    png_dir, svg_dir, pptx_dir = tmp_path / "png", tmp_path / "svg", tmp_path / "pptx"
    png_dir.mkdir(); svg_dir.mkdir(); pptx_dir.mkdir()
    plot_cq_comparison(summary_df, png_dir, svg_dir, "opt", cmap)
    plot_oligo_combined("TargetX", wells_raw, png_dir, svg_dir, "opt", cmap)

    out = build_pptx(
        "opt", "17-12-2026", "Max Opt", "Tester", {"plate_format": "96-well"}, {},
        [], [], "10 uL", summary_df, wells_df, wells_raw, [], False, cmap,
        png_dir, svg_dir, pptx_dir, quant_active=False,
    )
    prs = Presentation(str(out))
    sum_slide = [s for s in prs.slides if any(sh.has_text_frame and "Summary of qPCR Results" in sh.text for sh in s.shapes)][0]
    sum_tbl = [sh.table for sh in sum_slide.shapes if sh.has_table][0]
    assert [sum_tbl.cell(0, j).text for j in range(len(sum_tbl.columns))] == [
        "Oligo", "Temp", "Template", "Amp %", "Cq (Mean ± SD)", "Melt Curve Analysis"
    ]
    target_slides = [s for s in prs.slides if any(sh.has_text_frame and "TargetX - 60.0 °C" in sh.text for sh in s.shapes)]
    assert len(target_slides) == 1
    tbl = [sh.table for sh in target_slides[0].shapes if sh.has_table][0]
    assert len(tbl.rows) == 16  # 1 header + 15 replicates


def test_pptx_quant_30well_split_layout_concise_overview_and_per_sample_slides(tmp_path):
    from pptx import Presentation
    from pptx.enum.shapes import MSO_SHAPE_TYPE
    from qpcr_pipeline.plotting import get_sample_color_map, plot_cq_comparison, plot_oligo_combined
    from qpcr_pipeline.pptx_builder import build_pptx

    spec = [
        ("Cal1", "standard", 3, 16.0, 1e7),
        ("Cal2", "standard", 3, 19.3, 1e6),
        ("Cal3", "standard", 3, 22.6, 1e5),
        ("Cal4", "standard", 3, 26.0, 1e4),
        ("Cal5", "standard", 3, 29.3, 1e3),
        ("SpecA", "sample", 3, 21.0, None),
        ("Blank1", "ntc", 6, None, None),
        ("Blank2", "ntc", 6, None, None),
    ]
    wells_df, wells_raw, summary_df = _make_synthetic_pptx_inputs(spec)
    wells_df.loc[(wells_df["Template"] == "Cal2") & (wells_df["Column"] == 4), "Conc_Unit"] = "ng"
    cmap = get_sample_color_map([t[0] for t in spec], ntc_samples=["Blank1", "Blank2"])
    png_dir, svg_dir, pptx_dir = tmp_path / "png", tmp_path / "svg", tmp_path / "pptx"
    png_dir.mkdir(); svg_dir.mkdir(); pptx_dir.mkdir()
    plot_cq_comparison(summary_df, png_dir, svg_dir, "qrun", cmap)
    plot_oligo_combined("TargetX", wells_raw, png_dir, svg_dir, "qrun", cmap)

    out = build_pptx(
        "qrun", "17-12-2026", "Quant 30W", "Tester", {"plate_format": "96-well"}, {},
        [], [], "10 uL", summary_df, wells_df, wells_raw, [], False, cmap,
        png_dir, svg_dir, pptx_dir, quant_active=True,
    )
    prs = Presentation(str(out))
    sum_slide = [s for s in prs.slides if any(sh.has_text_frame and "Summary of qPCR Results" in sh.text for sh in s.shapes)][0]
    sum_tbl = [sh.table for sh in sum_slide.shapes if sh.has_table][0]
    assert [sum_tbl.cell(0, j).text for j in range(len(sum_tbl.columns))] == [
        "Oligo", "Temp", "Template", "Concentration", "Amp %", "Cq (Mean ± SD)", "Melt Curve Analysis"
    ]
    assert sum_tbl.cell(1, 3).text == "1e+07 copies"
    assert sum_tbl.cell(2, 3).text == "Mixed"
    assert sum_tbl.cell(6, 3).text == "—"
    overview = [
        s for s in prs.slides
        if any(sh.has_text_frame and sh.text.strip() == "TargetX - 60.0 °C" for sh in s.shapes)
    ]
    assert len(overview) == 1
    ov = overview[0]
    ov_tbl = [sh.table for sh in ov.shapes if sh.has_table][0]
    assert len(ov_tbl.rows) == 9  # 1 header + 8 templates
    assert [ov_tbl.cell(0, j).text for j in range(6)] == [
        "Sample", "Role", "Amp (n/N)", "Mean Cq ± SD", "%CV", "Melt Peak (Tm °C)"
    ]
    pills = [sh for sh in ov.shapes if sh.shape_type == MSO_SHAPE_TYPE.AUTO_SHAPE]
    assert len(pills) == 8
    assert max((sh.top + sh.height) / 914400.0 for sh in pills) <= 4.15

    detail_slides = [s for s in prs.slides if any(sh.has_text_frame and "TargetX - 60.0 °C — " in sh.text for sh in s.shapes)]
    assert len(detail_slides) == 8
    detail_text = next(sh.text for sh in detail_slides[1].shapes if sh.has_text_frame and "— Cal2" in sh.text)
    assert detail_text.splitlines()[-1] == "Standard | 3 replicates"
    # First 5 are standards (3 reps each -> 4 rows), last 2 are NTCs (6 reps each -> 7 rows)
    assert len([sh.table for sh in detail_slides[0].shapes if sh.has_table][0].rows) == 4
    assert len([sh.table for sh in detail_slides[-1].shapes if sh.has_table][0].rows) == 7


def test_ntc_color_generation_handles_many_distinct_names_without_hanging():
    from qpcr_pipeline.plotting import get_sample_color_map

    ntcs = [f"NTC_{i}" for i in range(384)]
    cmap = get_sample_color_map(ntcs, ntc_samples=ntcs)
    assert len(cmap) == 384
    assert len(set(cmap.values())) == 384


def test_plot_single_panel_distinguishes_colliding_sample_tags(tmp_path):
    from qpcr_pipeline.plotting import get_sample_color_map, plot_single_panel

    sub_df = pd.DataFrame([{"Well": "A1", "Template": "S/A", "Min_RFU": 0.0, "Max_RFU": 1.0}])
    wells_lookup = {
        "A1": {"cycs": np.array([1, 2, 3]), "fls": np.array([0.0, 0.5, 1.0]), "tmps": np.array([70.0, 83.0]), "dflt": np.array([10.0, 100.0])}
    }
    cmap = get_sample_color_map(["S/A", "S:A"])
    amp1, melt1 = plot_single_panel("T1", 60.0, "A", sub_df, wells_lookup, tmp_path, tmp_path, "run", cmap, sample_tag="S/A")
    sub_df2 = sub_df.assign(Template="S:A")
    amp2, melt2 = plot_single_panel("T1", 60.0, "A", sub_df2, wells_lookup, tmp_path, tmp_path, "run", cmap, sample_tag="S:A")
    assert amp1 != amp2 and melt1 != melt2
    assert amp1.exists() and amp2.exists() and melt1.exists() and melt2.exists()


def test_plot_oligo_combined_legend_collects_all_panels(tmp_path, monkeypatch):
    import qpcr_pipeline.plotting as plotting

    wells = [
        {"Well": "A1", "Oligo_Combination": "T1", "Annealing_Temp_C": 60.0, "Template": "S1", "cycs": np.array([1, 2]), "fls": np.array([0.1, 0.5]), "tmps": np.array([70.0, 80.0]), "dflt": np.array([1.0, 2.0])},
        {"Well": "B1", "Oligo_Combination": "T1", "Annealing_Temp_C": 65.0, "Template": "S2_ONLY_65", "cycs": np.array([1, 2]), "fls": np.array([0.2, 0.6]), "tmps": np.array([70.0, 80.0]), "dflt": np.array([1.0, 3.0])},
    ]
    cmap = plotting.get_sample_color_map(["S1", "S2_ONLY_65"])
    captured = {}

    def _capture(fig, png_dir, svg_dir, base_name, suffix, **kwargs):
        captured["labels"] = [t.get_text() for t in fig.legends[0].get_texts()]
        return png_dir / f"{base_name} - {suffix}.png"

    monkeypatch.setattr(plotting, "save_dual", _capture)
    plotting.plot_oligo_combined("T1", wells, tmp_path, tmp_path, "run", cmap)
    assert captured["labels"] == ["S1", "S2_ONLY_65"]


def test_quant_plotting_disambiguates_colliding_curve_ids(tmp_path):
    from qpcr_pipeline.quant_plotting import plot_lod_probit, plot_standard_curves

    cids = ["A/B", "A:B", "A_B"]
    wells_df = pd.DataFrame([
        {"Oligo_Combination": "T1", "Annealing_Temp_C": 60.0, "Curve_ID": cid, "Control_Role": "standard", "Template": f"S{i}", "Concentration": c, "Amplified": True, "Cq": 15.0 + i * 3.3}
        for cid in cids
        for i, c in enumerate((1e5, 1e4, 1e3))
    ])
    curve_df = pd.DataFrame([
        {"Oligo_Combination": "T1", "Annealing_Temp_C": 60.0, "Curve_ID": cid, "Conc_Unit": "copies", "Status": "OK", "Slope": -3.3, "Intercept": 35.0, "R_Squared": 0.999, "Efficiency_Pct": 100.9}
        for cid in cids
    ])
    lod_df = pd.DataFrame([
        {"Oligo_Combination": "T1", "Annealing_Temp_C": 60.0, "Curve_ID": cid, "Conc_Unit": "copies", "LoB": 0.0, "LoD_EP17": 100.0, "LoD_EP17_Method": "parametric", "LoD_Probit": np.nan, "Probit_Status": "SKIPPED", "LoQ": 100.0}
        for cid in cids
    ])
    png_dir, svg_dir = tmp_path / "png", tmp_path / "svg"
    png_dir.mkdir(); svg_dir.mkdir()
    sc = plot_standard_curves(wells_df, curve_df, png_dir, svg_dir, "col")
    ld = plot_lod_probit(wells_df, lod_df, png_dir, svg_dir, "col")
    assert len({p.name for p in sc}) == 3
    assert len({p.name for p in ld}) == 3
    # Same Curve_ID suffix across both plot types
    sc_suffixes = {p.stem.split("Standard_Curve_", 1)[1] for p in sc}
    ld_suffixes = {p.stem.split("LoD_Probit_", 1)[1] for p in ld}
    assert sc_suffixes == ld_suffixes


def test_quant_sections_md_image_links_encode_spaces():
    from pathlib import Path
    from qpcr_pipeline.quant_sections import format_quant_md

    curve_df = pd.DataFrame([
        {"Oligo_Combination": "T1", "Annealing_Temp_C": 60.0, "Curve_ID": "Water", "Conc_Unit": "copies", "Status": "OK", "Slope": -3.3, "Intercept": 35.0, "R_Squared": 0.999, "Efficiency_Pct": 100.9, "N_Levels": 3, "N_Wells_Fit": 3}
    ])
    lines = format_quant_md(curve_df, pd.DataFrame(), [Path("14-12-2026 - Run Name - Standard_Curve_Water.png")])
    assert "![14-12-2026 - Run Name - Standard_Curve_Water](../png/14-12-2026%20-%20Run%20Name%20-%20Standard_Curve_Water.png)" in lines


def test_quant_sections_tex_sensitivity_includes_temp_column():
    from qpcr_pipeline.quant_sections import format_quant_tex

    lod_df = pd.DataFrame([
        {"Oligo_Combination": "T1", "Annealing_Temp_C": 60.0, "Curve_ID": "Water", "Conc_Unit": "copies", "LoB": 0.0, "LoD_EP17": 100.0, "LoD_EP17_Method": "parametric", "LoD_Probit": np.nan, "Probit_Status": "SKIPPED", "LoQ": 100.0},
        {"Oligo_Combination": "T1", "Annealing_Temp_C": np.nan, "Curve_ID": "Buffer", "Conc_Unit": "copies", "LoB": 0.0, "LoD_EP17": 200.0, "LoD_EP17_Method": "parametric", "LoD_Probit": np.nan, "Probit_Status": "SKIPPED", "LoQ": 200.0},
    ])
    tex = format_quant_tex(pd.DataFrame(), lod_df, [])
    from qpcr_pipeline.report_sections import tex_escape
    assert "\\textbf{Oligo} & \\textbf{Temp} & \\textbf{Curve\\_ID}" in tex
    assert f"T1 & {tex_escape('60 °C')} & Water" in tex
    assert "T1 & n/a & Buffer" in tex


def test_build_quant_slides_paginates_over_12_rows():
    from qpcr_pipeline.quant_sections import build_quant_slides

    curve_df = pd.DataFrame([
        {"Oligo_Combination": f"T{i}", "Annealing_Temp_C": 60.0, "Curve_ID": "Water", "Conc_Unit": "copies", "Status": "OK", "Slope": -3.3, "Intercept": 35.0, "R_Squared": 0.999, "Efficiency_Pct": 100.9}
        for i in range(14)
    ])
    lod_df = pd.DataFrame([
        {"Oligo_Combination": f"T{i}", "Annealing_Temp_C": 60.0, "Curve_ID": "Water", "Conc_Unit": "copies", "LoB": 0.0, "LoD_EP17": 100.0, "LoD_EP17_Method": "parametric", "LoD_Probit": np.nan, "Probit_Status": "SKIPPED", "LoQ": 100.0}
        for i in range(14)
    ])
    prs = Presentation()
    prs.slide_width, prs.slide_height = 12192000, 6858000
    next_num = build_quant_slides(prs, prs.slide_layouts[6], 5, "18-12-2026", {}, "Tester", curve_df, lod_df, [])
    assert next_num == 7
    assert len(prs.slides) == 2
    assert len([sh.table for sh in prs.slides[0].shapes if sh.has_table][0].rows) == 13
    assert len([sh.table for sh in prs.slides[1].shapes if sh.has_table][0].rows) == 3


def test_pptx_role_map_scoped_per_target_and_detects_conflicts(tmp_path):
    from qpcr_pipeline.plotting import get_sample_color_map, plot_cq_comparison, plot_oligo_combined
    from qpcr_pipeline.pptx_builder import build_pptx

    w1, r1, s1 = _make_synthetic_pptx_inputs([("Shared", "standard", 2, 20.0, 1e4)])
    w2, r2, s2 = _make_synthetic_pptx_inputs([("Shared", "sample", 2, 22.0, None)])
    w2["Oligo_Combination"] = "TargetY"
    s2["Oligo_Combination"] = "TargetY"
    for r in r2:
        r["Oligo_Combination"] = "TargetY"
    wells_df = pd.concat([w1, w2], ignore_index=True)
    summary_df = pd.concat([s1, s2], ignore_index=True)
    wells_raw = r1 + r2
    cmap = get_sample_color_map(["Shared"])
    png_dir, svg_dir, pptx_dir = tmp_path / "png", tmp_path / "svg", tmp_path / "pptx"
    png_dir.mkdir(); svg_dir.mkdir(); pptx_dir.mkdir()
    plot_cq_comparison(summary_df, png_dir, svg_dir, "rm", cmap)
    plot_oligo_combined("TargetX", wells_raw, png_dir, svg_dir, "rm", cmap)
    plot_oligo_combined("TargetY", wells_raw, png_dir, svg_dir, "rm", cmap)

    out = build_pptx(
        "rm", "18-12-2026", "RoleScope", "Tester", {"plate_format": "96-well"}, {},
        [], [], "10 uL", summary_df, wells_df, wells_raw, [], False, cmap,
        png_dir, svg_dir, pptx_dir, quant_active=True,
    )
    prs = Presentation(str(out))
    tx_detail = [s for s in prs.slides if any(sh.has_text_frame and "TargetX - 60.0 °C — Shared" in sh.text for sh in s.shapes)][0]
    ty_detail = [s for s in prs.slides if any(sh.has_text_frame and "TargetY - 60.0 °C — Shared" in sh.text for sh in s.shapes)][0]
    tx_txt = "\n".join(sh.text for sh in tx_detail.shapes if sh.has_text_frame)
    ty_txt = "\n".join(sh.text for sh in ty_detail.shapes if sh.has_text_frame)
    assert "Standard |" in tx_txt
    assert "Sample |" in ty_txt


def test_build_conc_lookup_flags_mixed_values_and_units():
    from qpcr_pipeline.pptx_helpers import _build_conc_lookup

    df = pd.DataFrame([
        {"Oligo_Combination": "T1", "Annealing_Temp_C": 60.0, "Template": "Same", "Concentration": 100.0, "Conc_Unit": "copies", "Vendor_Omitted": False},
        {"Oligo_Combination": "T1", "Annealing_Temp_C": 60.0, "Template": "Same", "Concentration": 100.0, "Conc_Unit": "copies", "Vendor_Omitted": None},
        {"Oligo_Combination": "T1", "Annealing_Temp_C": 60.0, "Template": "Same", "Concentration": 999.0, "Conc_Unit": "copies", "Vendor_Omitted": True},
        {"Oligo_Combination": "T1", "Annealing_Temp_C": 60.0, "Template": "OmittedOnly", "Concentration": 50.0, "Conc_Unit": "copies", "Vendor_Omitted": True},
        {"Oligo_Combination": "T1", "Annealing_Temp_C": 60.0, "Template": "DiffVal", "Concentration": 100.0, "Conc_Unit": "copies", "Vendor_Omitted": False},
        {"Oligo_Combination": "T1", "Annealing_Temp_C": 60.0, "Template": "DiffVal", "Concentration": 100.1, "Conc_Unit": "copies", "Vendor_Omitted": False},
        {"Oligo_Combination": "T1", "Annealing_Temp_C": 60.0, "Template": "DiffUnit", "Concentration": 100.0, "Conc_Unit": "copies", "Vendor_Omitted": False},
        {"Oligo_Combination": "T1", "Annealing_Temp_C": 60.0, "Template": "DiffUnit", "Concentration": 100.0, "Conc_Unit": "ng", "Vendor_Omitted": False},
    ])
    lk = _build_conc_lookup(df)
    assert lk[("T1", 60.0, "Same")] == "100 copies"
    assert ("T1", 60.0, "OmittedOnly") not in lk
    assert lk[("T1", 60.0, "DiffVal")] == "Mixed"
    assert lk[("T1", 60.0, "DiffUnit")] == "Mixed"


def test_build_summary_slides_hides_concentration_when_quant_inactive():
    from qpcr_pipeline.pptx_helpers import build_summary_slides

    summary_df = pd.DataFrame([{
        "Oligo_Combination": "T1", "Annealing_Temp_C": 60.0, "Template": "S1",
        "Amp_Pct": 100.0, "Mean_Cq": 20.0, "SD_Cq": 0.1, "Melt_Curve_Analysis": "Peak",
    }])
    wells_df = pd.DataFrame([{
        "Oligo_Combination": "T1", "Annealing_Temp_C": 60.0, "Template": "S1",
        "Concentration": 100.0, "Conc_Unit": "copies",
    }])
    prs = Presentation()
    prs.slide_width, prs.slide_height = 12192000, 6858000
    build_summary_slides(prs, prs.slide_layouts[6], 3, "18-12-2026", {}, "Tester", summary_df, False, wells_df=wells_df, quant_active=False)
    tbl = [sh.table for sh in prs.slides[0].shapes if sh.has_table][0]
    assert len(tbl.columns) == 6
    assert "Concentration" not in [tbl.cell(0, j).text for j in range(6)]
