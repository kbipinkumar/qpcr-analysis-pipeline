"""Cross-platform compatibility tests (Windows/Linux filenames, discovery, Python 3.10+ syntax)."""

import ast
import json
from pathlib import Path
import zipfile

from qpcr_pipeline import cli
from qpcr_pipeline.io_utils import safe_filename_part


def test_safe_filename_part_sanitizes_reserved_chars():
    assert safe_filename_part("PrimerB/PrimerA:404*") == "PrimerB_PrimerA_404_"
    assert safe_filename_part('a<b>c"d|e?f.') == "a_b_c_d_e_f"
    assert safe_filename_part("...") == "unnamed"
    assert safe_filename_part("PrimerB-F1-PrimerA (T5)") == "PrimerB-F1-PrimerA (T5)"


def test_auto_discover_case_insensitive_extension(tmp_path):
    run_file = tmp_path / "10-01-2026 - CaseTest.eds"
    run_file.write_bytes(b"")
    md_upper = tmp_path / "10-01-2026 - CaseTest.MD"
    md_upper.write_text("# CaseTest\n", encoding="utf-8")

    found = cli.auto_discover(run_file, ".md")
    assert found is not None
    assert found.name.lower() == "10-01-2026 - casetest.md"


def test_cli_handles_slash_and_colon_in_oligo_name(tmp_path, monkeypatch):
    eds = tmp_path / "10-01-2026 - UnsafeOligo.eds"
    with zipfile.ZipFile(eds, "w") as zf:
        zf.writestr("summary.json", json.dumps({"name": "R", "blockType": "BLOCK_96W"}))
        zf.writestr("setup/plate_setup.json", json.dumps({
            "blockType": "BLOCK_96W",
            "samples": [{"name": "S1", "type": "POSITIVE_CONTROL"}],
            "wells": [{"index": 0, "sampleName": "S1"}],
        }))
        zf.writestr("primary/analysis_result.json", json.dumps({
            "wellResults": [{
                "wellIndex": 0,
                "reactionResults": [{
                    "targetName": "ID 404/D:mix",
                    "amplificationResult": {"cq": 20.0, "deltaRn": [0.1] * 10},
                    "meltResult": {"derivativeRnTemperatures": [60.0, 80.0, 95.0], "derivativeRn": [0.0, 4.0, 0.0]},
                }],
            }]
        }))

    monkeypatch.setattr("sys.argv", ["qpcr-analyze", str(eds), "--stage", "all"])
    cli.main()

    out_dir = cli.output_dir_for(eds)
    pngs = list((out_dir / "png").glob("*ID 404_D_mix*_amp.png"))
    assert len(pngs) == 1
    md_text = (out_dir / "markdown" / "10-01-2026 - UnsafeOligo.md").read_text(encoding="utf-8")
    assert "ID%20404_D_mix" in md_text


def test_no_backslashes_inside_fstring_expressions_for_py310_compat():
    for path in sorted(Path("qpcr_pipeline").glob("*.py")):
        src = path.read_text(encoding="utf-8")
        tree = ast.parse(src, filename=str(path))
        for node in ast.walk(tree):
            if isinstance(node, ast.JoinedStr):
                for val in node.values:
                    if isinstance(val, ast.FormattedValue):
                        seg = ast.get_source_segment(src, val.value) or ""
                        assert "\\" not in seg, (
                            f"{path}:{val.lineno}: backslash in f-string expression breaks Python 3.10/3.11: {seg!r}"
                        )


def test_cq_comparison_grid_scales_to_2d_for_many_oligos(tmp_path):
    import pandas as pd
    from PIL import Image
    from qpcr_pipeline.plotting import _cq_comparison_grid, get_sample_color_map, plot_cq_comparison

    assert _cq_comparison_grid(2, 1)[:2] == (1, 2)
    assert _cq_comparison_grid(6, 1)[:2] == (2, 3)
    assert _cq_comparison_grid(10, 1)[:2] == (2, 5)

    rows = []
    for i in range(10):
        for tmpl, cq in [("NTC", float("nan")), ("PC", 18.0 + i * 0.2)]:
            rows.append({
                "Oligo_Combination": f"Oligo_{i+1}",
                "Annealing_Temp_C": 60.0,
                "Template": tmpl,
                "Mean_Cq_Adj": 45.0 if tmpl == "NTC" else cq,
                "SD_Cq": 0.2,
                "Mean_Cq": cq,
            })
    summary_df = pd.DataFrame(rows)
    png_dir, svg_dir = tmp_path / "png", tmp_path / "svg"
    png_dir.mkdir(); svg_dir.mkdir()
    out_png = plot_cq_comparison(summary_df, png_dir, svg_dir, "Test", get_sample_color_map(["NTC", "PC"]))
    with Image.open(out_png) as im:
        w, h = im.size
    # 2x5 layout should have aspect ratio near ~2.0, not >5.0 (single-row squished)
    assert 1.4 <= (w / h) <= 2.6
