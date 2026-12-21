"""Tests for Typst report helpers, compilation, and CLI integration."""

import json
import logging
from pathlib import Path
import shutil
import subprocess

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
import pytest

from qpcr_pipeline import cli
from qpcr_pipeline.qc_metrics import build_summary_and_qc
from qpcr_pipeline.typst_helpers import (
    build_typst_recipe_section,
    compile_typst_to_pdf,
    resolve_pdf_engine,
    typst_escape,
    typst_image_path,
    typst_str,
)
from qpcr_pipeline.typst_reports import build_oligo_typst_and_pdf, build_qpcr_typst_and_pdf
from tests.conftest import make_wells_df, write_minimal_rdml

HAS_TYPST = shutil.which("typst") is not None


def _make_dummy_png(path: Path, title: str = "Plot") -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    fig, ax = plt.subplots(figsize=(4, 2.5))
    ax.plot([1, 2, 3], [1, 4, 2])
    ax.set_title(title)
    fig.savefig(path, dpi=100)
    plt.close(fig)
    return path


def test_typst_str_and_escape():
    assert typst_str('a"b\\c\r\nd') == '"a\\"b\\\\c\nd"'
    raw = r"#$@*_<>[]\` / // /* ° ± µ Δ → — R²"
    esc = typst_escape(raw)
    for tok in (r"\#", r"\$", r"\@", r"\*", r"\_", r"\<", r"\>", r"\[", r"\]", r"\\", r"\`", r"\/"):
        assert tok in esc
    assert r"\/\/" in esc
    assert r"\/\*" in esc
    for sym in ("°", "±", "µ", "Δ", "→", "—", "R²"):
        assert sym in esc


def test_typst_image_path_relative_and_escaped(tmp_path):
    img = tmp_path / "png" / "Run 100% #A.png"
    img.parent.mkdir(parents=True)
    img.write_bytes(b"png")
    lit = typst_image_path(img, tmp_path)
    assert lit == '"../png/Run 100% #A.png"'


def test_resolve_pdf_engine(monkeypatch, caplog):
    assert resolve_pdf_engine("pdflatex") == "pdflatex"
    assert resolve_pdf_engine("typst") == "typst"

    monkeypatch.setattr(shutil, "which", lambda cmd: "/usr/bin/typst" if cmd == "typst" else None)
    assert resolve_pdf_engine("auto") == "typst"

    monkeypatch.setattr(shutil, "which", lambda cmd: None)
    with caplog.at_level(logging.WARNING, logger="qpcr_pipeline"):
        assert resolve_pdf_engine("auto") == "pdflatex"
    assert any("falling back to pdflatex" in r.message for r in caplog.records)

    with pytest.raises(ValueError, match="Unsupported PDF engine"):
        resolve_pdf_engine("weasyprint")


def test_compile_typst_missing_and_nonzero_exit(tmp_path, monkeypatch, caplog):
    typst_dir = tmp_path / "typst"
    pdf_dir = tmp_path / "pdf"

    def raise_missing(*args, **kwargs):
        raise FileNotFoundError("typst")

    monkeypatch.setattr(subprocess, "run", raise_missing)
    with caplog.at_level(logging.WARNING, logger="qpcr_pipeline"):
        out = compile_typst_to_pdf("missing", "= Hello\n", typst_dir, pdf_dir, tmp_path)
    assert out is None
    assert (typst_dir / "missing.typ").exists()
    assert any("typst not found" in r.message for r in caplog.records)

    caplog.clear()
    monkeypatch.setattr(
        subprocess,
        "run",
        lambda *a, **kw: subprocess.CompletedProcess(a[0], 1, stdout="", stderr="error: unknown variable foo\n"),
    )
    with caplog.at_level(logging.WARNING, logger="qpcr_pipeline"):
        out2 = compile_typst_to_pdf("fail", "= Bad\n", typst_dir, pdf_dir, tmp_path)
    assert out2 is None
    assert any("unknown variable foo" in r.message for r in caplog.records)


@pytest.mark.skipif(not HAS_TYPST, reason="typst CLI not installed")
def test_qpcr_typst_real_compile_with_quant(tmp_path):
    import pypdfium2 as pdfium

    wells_df = make_wells_df([
        {"Well": "A1", "Column": 1, "Template": "Std1", "Cq": 20.0, "Amplified": True, "Tm_C": 82.0, "Melt_Peak_dFdT": 30.0},
        {"Well": "A2", "Column": 2, "Template": "Std1", "Cq": 21.8, "Amplified": True, "Tm_C": 82.1, "Melt_Peak_dFdT": 28.0},
    ])
    summary_df, qc_flags = build_summary_and_qc(wells_df, n_cycles=40)
    png_dir = tmp_path / "png"
    typst_dir = tmp_path / "typst"
    pdf_dir = tmp_path / "pdf"
    base_name = "15-01-2026 - Typst qPCR"
    _make_dummy_png(png_dir / f"{base_name} - Cq_Comparison.png", "Cq Comparison")
    oligo = wells_df["Oligo_Combination"].iloc[0]
    row_ch = wells_df["Row"].iloc[0]
    temp = wells_df["Annealing_Temp_C"].iloc[0]
    t_str = f"{int(temp)}" if float(temp).is_integer() else f"{temp}"
    _make_dummy_png(png_dir / f"{base_name} - {oligo}_{t_str}C_Row{row_ch}_amp.png", "Amp")
    _make_dummy_png(png_dir / f"{base_name} - {oligo}_{t_str}C_Row{row_ch}_melt.png", "Melt")
    quant_png = _make_dummy_png(png_dir / f"{base_name} - StdCurve.png", "Standard Curve")

    curve_df = pd.DataFrame([{
        "Oligo_Combination": oligo,
        "Annealing_Temp_C": temp,
        "Curve_ID": "Water #1",
        "Conc_Unit": "copies/µL",
        "Slope": -3.32,
        "R_Squared": 0.9985,
        "Efficiency_Pct": 100.1,
        "N_Levels": 5,
        "N_Wells_Fit": 15,
        "Status": "valid",
    }])
    lod_df = pd.DataFrame([{
        "Oligo_Combination": oligo,
        "Annealing_Temp_C": temp,
        "Curve_ID": "Water #1",
        "Conc_Unit": "copies/µL",
        "LoB": 1.2,
        "LoD_EP17": 5.4,
        "LoD_EP17_Method": "parametric",
        "LoD_Probit": 6.1,
        "Probit_Status": "ok",
        "LoQ": 10.0,
    }])

    meta = {
        "experiment_id": "TypstExp",
        "run_id": "R1",
        "date_made": "2026-01-15T10:00:00",
        "date_updated": "2026-01-15T11:00:00",
        "instrument": "QuantStudio",
        "plate_format": "96-well",
        "software": "Design & Analysis",
        "thermal_protocol": "40 cycles",
        "lid_temp_c": "105",
        "bg_method": "Auto",
        "cq_method": "Single Threshold",
    }
    written = []
    pdf_path = build_qpcr_typst_and_pdf(
        base_name, "15-01-2026", "Typst qPCR", "Tester", meta, {},
        ["Component", "Volume (µL)"], [["MasterMix", "5.0"], ["Total", "10.0"]], "10.0",
        summary_df, wells_df, qc_flags, False, png_dir, typst_dir, pdf_dir, tmp_path,
        provenance_footer="Generated by qpcr-analysis-pipeline v0.0.0 — see provenance.json",
        written_files=written,
        curve_df=curve_df,
        lod_df=lod_df,
        quant_pngs=[quant_png],
    )
    assert pdf_path is not None and pdf_path.exists()
    assert not (pdf_dir / f"{base_name}.aux").exists()
    doc = pdfium.PdfDocument(str(pdf_path))
    assert len(doc) >= 3
    full_text = "\n".join(doc[i].get_textpage().get_text_range() for i in range(len(doc)))
    assert "Typst qPCR" in full_text
    assert "copies/µL" in full_text
    assert "see provenance.json" in full_text


@pytest.mark.skipif(not HAS_TYPST, reason="typst CLI not installed")
def test_oligo_typst_real_compile(tmp_path):
    base_name = "15-01-2026 - Oligo Typst"
    png_dir = tmp_path / "png"
    typst_dir = tmp_path / "typst"
    pdf_dir = tmp_path / "pdf"
    p_comb = _make_dummy_png(png_dir / f"{base_name} - Combined.png", "Combined")
    p_hm = _make_dummy_png(png_dir / f"{base_name} - Heatmap.png", "Heatmap")

    df_wells = pd.DataFrame([
        {"Well": "A1", "Assigned": True},
        {"Well": "A2", "Assigned": True},
    ])
    summary_primary = pd.DataFrame([
        {
            "Read_Index": 0, "Read_Label": "25 °C Hold #1",
            "Dye": "FAM", "Target": "Probe_A", "Sample_Name": "S1", "Condition": "Oligo only",
            "N": 3, "Mean": 12000.0, "SD": 350.0, "CV_Pct": 2.9, "Ratio_vs_Oligo": 1.0,
            "Delta_vs_Oligo": 0.0, "Quenching_Eff_Pct": float("nan"),
        },
        {
            "Read_Index": 1, "Read_Label": "50 °C Hold #2",
            "Dye": "FAM", "Target": "Probe_A", "Sample_Name": "S2", "Condition": "Oligo + Quencher",
            "N": 3, "Mean": 2400.0, "SD": 120.0, "CV_Pct": 5.0, "Ratio_vs_Oligo": 0.2,
            "Delta_vs_Oligo": -9600.0, "Quenching_Eff_Pct": 80.0,
        },
    ])
    meta = {
        "instrument": "QuantStudio",
        "instrument_serial": "SN123",
        "firmware": "FW1.0",
        "plate_format": "96-well",
        "active_dyes": ["FAM"],
        "passive_reference": "ROX",
        "reads": [{"label": "25 °C Hold #1"}, {"label": "50 °C Hold #2"}],
    }
    pdf_path = build_oligo_typst_and_pdf(
        base_name, "15-01-2026", "Oligo Typst", "Tester", meta,
        ["Reagent", "Vol (µL)"], [["Probe", "1.0"], ["Total", "10.0"]], "10.0",
        df_wells, summary_primary, typst_dir, pdf_dir, tmp_path,
        has_quencher=True,
        plot_paths={"combined_primary": p_comb, "heatmap": p_hm},
        provenance_footer="Generated by qpcr-analysis-pipeline v0.0.0 — see provenance.json",
    )
    assert pdf_path is not None and pdf_path.exists()
    assert (typst_dir / f"{base_name}.typ").exists()


def test_wide_recipe_table_scales_font_and_adds_break_hints():
    cols = ["Component (µL)"] + [f"PB4BPO4-FP4BHQ1-2(3x)-RP{i}" for i in range(1, 11)]
    rows = [["Water"] + ["4.5"] * 10, ["Total"] + ["10.0"] * 10]
    sec = build_typst_recipe_section(cols, rows, "10.0")
    assert "size: 5.8pt" in sec
    assert "inset: (x: 2pt, y: 3pt)" in sec
    assert "-\u200b" in sec
    assert "\u200b(" in sec


@pytest.mark.skipif(not HAS_TYPST, reason="typst CLI not installed")
def test_qpcr_typst_row_selection_matches_pptx_sort(tmp_path):
    """Ensure Typst picks the same row_ch as pptx_builder when templates span multiple rows."""
    wells_df = make_wells_df([
        {"Well": "A1", "Row": "A", "Column": 1, "Template": "Z_Sample", "Cq": 20.0, "Amplified": True, "Tm_C": 82.0, "Melt_Peak_dFdT": 30.0},
        {"Well": "P2", "Row": "P", "Column": 2, "Template": "A_Blank", "Cq": float("nan"), "Amplified": False, "Tm_C": float("nan"), "Melt_Peak_dFdT": float("nan")},
    ])
    summary_df, qc_flags = build_summary_and_qc(wells_df, n_cycles=40)
    png_dir, typst_dir, pdf_dir = tmp_path / "png", tmp_path / "typst", tmp_path / "pdf"
    base_name = "15-01-2026 - RowSort"
    oligo = wells_df["Oligo_Combination"].iloc[0]
    temp = wells_df["Annealing_Temp_C"].iloc[0]
    t_str = f"{int(temp)}" if float(temp).is_integer() else f"{temp}"
    _make_dummy_png(png_dir / f"{base_name} - Cq_Comparison.png", "Cq")
    _make_dummy_png(png_dir / f"{base_name} - {oligo}_{t_str}C_RowP_amp.png", "Amp")
    _make_dummy_png(png_dir / f"{base_name} - {oligo}_{t_str}C_RowP_melt.png", "Melt")

    pdf_path = build_qpcr_typst_and_pdf(
        base_name, "15-01-2026", "RowSort", "Tester", {}, {}, [], [], "",
        summary_df, wells_df, qc_flags, False, png_dir, typst_dir, pdf_dir, tmp_path,
    )
    assert pdf_path is not None and pdf_path.exists()
    typ_src = (typst_dir / f"{base_name}.typ").read_text(encoding="utf-8")
    assert f"RowP_amp.png" in typ_src
    assert f"RowA_amp.png" not in typ_src


def test_preflight_output_dirs_skips_inactive_pdf_engine(tmp_path, monkeypatch):
    from qpcr_pipeline.errors import InputError
    from qpcr_pipeline.io_utils import preflight_output_dirs

    latex_dir = tmp_path / "latex"
    typst_dir = tmp_path / "typst"
    latex_dir.mkdir()
    typst_dir.mkdir()
    locked_latex = latex_dir / "old.pdf"
    locked_typst = typst_dir / "old.typ"
    locked_latex.write_bytes(b"pdf")
    locked_typst.write_text("typ", encoding="utf-8")

    import builtins
    orig_open = builtins.open

    locked = {locked_latex, locked_typst}

    def fake_open(file, mode="r", *args, **kwargs):
        if mode == "ab" and Path(file) in locked:
            raise PermissionError("locked")
        return orig_open(file, mode, *args, **kwargs)

    monkeypatch.setattr(builtins, "open", fake_open)
    dirs = {"latex": latex_dir, "typst": typst_dir}

    with pytest.raises(InputError, match="old.typ") as exc_typst:
        preflight_output_dirs(dirs, "reports", pdf_engine="typst")
    assert "old.pdf" not in str(exc_typst.value)
    with pytest.raises(InputError, match="old.pdf") as exc_latex:
        preflight_output_dirs(dirs, "reports", pdf_engine="pdflatex")
    assert "old.typ" not in str(exc_latex.value)
    with pytest.raises(InputError, match="old.pdf") as exc:
        preflight_output_dirs(dirs, "reports")
    assert "old.typ" in str(exc.value)

    locked = {locked_latex}
    preflight_output_dirs(dirs, "reports", pdf_engine="typst")
    locked = {locked_typst}
    preflight_output_dirs(dirs, "reports", pdf_engine="pdflatex")


@pytest.mark.skipif(not HAS_TYPST, reason="typst CLI not installed")
def test_cli_reports_with_typst_engine(tmp_path, monkeypatch):
    rdml = write_minimal_rdml(tmp_path / "15-01-2026 - CLI Typst.rdml")
    out_root = tmp_path / "15-01-2026 - CLI Typst_rdml"
    monkeypatch.setattr("sys.argv", ["qpcr-analyze", str(rdml), "--stage", "reports", "--pdf-engine", "typst"])
    cli.main()

    assert (out_root / "typst" / "15-01-2026 - CLI Typst.typ").exists()
    assert (out_root / "pdf" / "15-01-2026 - CLI Typst.pdf").exists()
    assert not (out_root / "latex").exists()

    prov = json.loads((out_root / "provenance.json").read_text(encoding="utf-8"))
    assert prov["schema_version"] == 8
    assert prov["run"]["args"]["pdf_engine"] == "typst"
    assert prov["run"]["args"]["effective_pdf_engine"] == "typst"
    assert prov["environment"]["typst"] and "typst" in prov["environment"]["typst"].lower()
