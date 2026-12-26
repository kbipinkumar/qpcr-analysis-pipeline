"""PPTX builders for Reaction Setup (Table A+B & raw matrix), dynamic pivot grids, and high-rep continuations."""

import math
from typing import Any, Dict, List, Optional, Sequence, Tuple

import pandas as pd
from pptx.dml.color import RGBColor
from pptx.enum.shapes import MSO_SHAPE
from pptx.enum.text import MSO_ANCHOR, PP_ALIGN
from pptx.util import Inches, Pt

from qpcr_pipeline.control_roles import ROLE_NTC
from qpcr_pipeline.pptx_helpers import (
    RED_BG,
    RGB_ALT_ROW,
    RGB_DARK,
    RGB_HDR,
    RGB_MUTED,
    RGB_NAVY,
    RGB_WHITE,
    add_footer,
    add_title,
)
from qpcr_pipeline.target_assignments import (
    _fmt_conc,
    _fmt_num,
    _short_tag,
    resolve_assignment_target,
    split_recipe_common_and_variable,
)

RGB_HDR_ALT = RGBColor(0x1B, 0x6B, 0x8A)
RGB_TOTAL_BG = RGBColor(0xE6, 0xF0, 0xF5)
RGB_RED_TXT = RGBColor(0xB9, 0x1C, 0x1C)
RGB_GOOD_BG = RGBColor(0xEC, 0xFD, 0xF5)
RGB_GOOD_TXT = RGBColor(0x04, 0x78, 0x57)
RGB_ND_BG = RGBColor(0xF3, 0xF4, 0xF6)

GRID_MAX_GROUPS = 4
GRID_MAX_TARGETS_PER_GROUP = 8
GRID_MAX_SAMPLES_PER_CARD = 4
RAW_MATRIX_COLS_PER_SLIDE = 8
RAW_MATRIX_ROWS_PER_SLIDE = 20
QUANT_MAX_ROWS_PER_SLIDE = 12
FLAT_MAX_ROWS_PER_SLIDE = 18
HIGH_REP_MAIN_SLIDE_MAX = 10
HIGH_REP_CONT_PANEL_MAX = 18


def _summarize_target_specificity(sub_rt: pd.DataFrame, samples: List[str]) -> str:
    """Summarize per-sample/temperature Specificity_Assessment without dropping divergent statuses."""
    if sub_rt.empty or "Specificity_Assessment" not in sub_rt.columns:
        return ""
    has_multi_temp = "Annealing_Temp_C" in sub_rt.columns and sub_rt["Annealing_Temp_C"].dropna().nunique() > 1
    pairs: List[Tuple[str, str]] = []
    for tmpl in samples:
        m = sub_rt[sub_rt["Template"].astype(str) == tmpl]
        if m.empty:
            continue
        uniq_rows: List[str] = []
        seen_vals = set()
        for _, row in m.iterrows():
            val = str(row.get("Specificity_Assessment") or "").strip()
            if not val:
                continue
            if has_multi_temp and pd.notna(row.get("Annealing_Temp_C")):
                entry = f"{float(row['Annealing_Temp_C']):g}°C={val}"
            else:
                entry = val
            if entry not in seen_vals:
                seen_vals.add(entry)
                uniq_rows.append(entry)
        if uniq_rows:
            pairs.append((tmpl, ", ".join(uniq_rows)))
    if not pairs:
        return ""
    uniq_vals = {v for _, v in pairs}
    if len(uniq_vals) == 1:
        return next(iter(uniq_vals))
    return "; ".join(f"{t}: {v}" for t, v in pairs)


def choose_grid_layout(
    oligo_groups: Sequence[Any],
    n_samples: int,
    *,
    quant_active: bool = False,
) -> str:
    """Choose PPTX component summary layout from group count, max targets/group, and sample count."""
    n_groups = len(oligo_groups)
    if n_groups == 0:
        return "flat"
    max_per_group = max((len(g[1]) if isinstance(g, tuple) else len(g)) for g in oligo_groups)
    if quant_active and n_samples > GRID_MAX_SAMPLES_PER_CARD:
        return "quant_per_set"
    if n_groups > GRID_MAX_GROUPS or max_per_group > GRID_MAX_TARGETS_PER_GROUP:
        return "flat"
    if n_groups == 1:
        return "1x1"
    if n_groups == 2:
        return "1x2" if n_samples <= GRID_MAX_SAMPLES_PER_CARD else "2x1"
    if n_groups == 3:
        return "2+1"
    return "2x2"


def paginate_sample_columns(samples: List[str], chunk_size: int = GRID_MAX_SAMPLES_PER_CARD) -> List[List[str]]:
    """Split sample names into balanced horizontal chunks for multi-slide grouped grids."""
    if not samples:
        return [[]]
    size = max(1, chunk_size)
    return [samples[i:i + size] for i in range(0, len(samples), size)]


def _style_cell(
    cell, text: str, font_pt: float = 8.0, bold: bool = False,
    color: RGBColor = RGB_DARK, bg: Optional[RGBColor] = None,
    align=PP_ALIGN.CENTER, lr_pt: float = 3.0, tb_pt: float = 1.0,
) -> None:
    if bg is not None:
        cell.fill.solid()
        cell.fill.fore_color.rgb = bg
    cell.vertical_anchor = MSO_ANCHOR.MIDDLE
    cell.margin_left = Pt(lr_pt)
    cell.margin_right = Pt(lr_pt)
    cell.margin_top = Pt(tb_pt)
    cell.margin_bottom = Pt(tb_pt)
    tf = cell.text_frame
    tf.word_wrap = True
    p = tf.paragraphs[0]
    p.alignment = align
    p.text = text
    p.font.size = Pt(font_pt)
    p.font.bold = bold
    p.font.color.rgb = color


def _style_two_line(
    cell, line1: str, line2: str = "", f1: float = 7.3, f2: float = 6.3,
    b1: bool = False, c1: RGBColor = RGB_DARK, c2: RGBColor = RGB_MUTED,
    bg: Optional[RGBColor] = None,
) -> None:
    _style_cell(cell, line1, font_pt=f1, bold=b1, color=c1, bg=bg, lr_pt=1.5, tb_pt=0.7)
    if line2:
        p2 = cell.text_frame.add_paragraph()
        p2.alignment = PP_ALIGN.CENTER
        p2.space_before = Pt(0.4)
        p2.text = line2
        p2.font.size = Pt(f2)
        p2.font.color.rgb = c2


def _add_banner(slide, x: float, y: float, w: float, h: float, line1: str, line2: str = "", f1: float = 8.6, f2: float = 6.9) -> None:
    sh = slide.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(x), Inches(y), Inches(w), Inches(h))
    sh.fill.solid()
    sh.fill.fore_color.rgb = RGB_HDR
    sh.line.fill.background()
    tf = sh.text_frame
    tf.vertical_anchor = MSO_ANCHOR.MIDDLE
    tf.word_wrap = True
    tf.margin_left = Pt(6)
    tf.margin_right = Pt(6)
    tf.margin_top = Pt(1)
    tf.margin_bottom = Pt(1)
    p = tf.paragraphs[0]
    p.text = line1
    p.font.size = Pt(f1)
    p.font.bold = True
    p.font.color.rgb = RGB_WHITE
    if line2:
        p2 = tf.add_paragraph()
        p2.space_before = Pt(0.4)
        p2.text = line2
        p2.font.size = Pt(f2)
        p2.font.color.rgb = RGBColor(0xE2, 0xE8, 0xF0)


def _format_cell_metrics(row: Optional[pd.Series]) -> Tuple[str, str, bool]:
    if row is None:
        return "—", "", False
    rep_str = str(row.get("Replicates_Amplified") or "")
    mean_cq = row.get("Mean_Cq")
    sd_cq = row.get("SD_Cq")
    mean_tm = row.get("Mean_Tm_C")
    sd_tm = row.get("SD_Tm_C")
    if mean_cq is None or pd.isna(mean_cq):
        return f"ND ({rep_str})" if rep_str else "ND", "", False
    cq_txt = f"{float(mean_cq):.1f}±{float(sd_cq):.2f}" if (sd_cq is not None and not pd.isna(sd_cq)) else f"{float(mean_cq):.1f}"
    l1 = f"{cq_txt} ({rep_str})" if rep_str else cq_txt
    l2 = ""
    if mean_tm is not None and not pd.isna(mean_tm):
        tm_txt = f"{float(mean_tm):.1f}±{float(sd_tm):.1f}" if (sd_tm is not None and not pd.isna(sd_tm)) else f"{float(mean_tm):.1f}"
        l2 = f"Tm {tm_txt}°C"
    return l1, l2, True


def _assignment_key_for_target(
    rt: str,
    assignments: Dict[str, Any],
    enriched_df: Optional[pd.DataFrame] = None,
) -> Optional[str]:
    """Return matching matrix key for a run target, or None if unmatched."""
    volumes = assignments.get("volumes") or {}
    if rt in volumes:
        return rt
    if enriched_df is not None and "Assignment_Key" in enriched_df.columns and "Raw_Target" in enriched_df.columns:
        m = enriched_df.loc[enriched_df["Raw_Target"].astype(str) == str(rt), "Assignment_Key"].dropna()
        if not m.empty:
            ak = str(m.iloc[0])
            if ak in volumes:
                return ak
    return resolve_assignment_target(str(rt), volumes)


def _fixed_and_varying_for_group(
    assignments: Dict[str, Any],
    members: List[str],
    enriched_df: Optional[pd.DataFrame] = None,
) -> Tuple[str, List[Dict[str, Any]]]:
    vol_unit = assignments.get("vol_unit") or "unit n/r"
    volumes = assignments["volumes"]
    final_concs = assignments["final_concs"]
    assigned_keys = [
        ak for t in members
        if (ak := _assignment_key_for_target(str(t), assignments, enriched_df)) is not None
    ]
    if not assigned_keys:
        return "", []
    fixed_parts: List[str] = []
    varying_comps: List[Dict[str, Any]] = []
    for c in assignments["components"]:
        if c["class"] == "backbone":
            continue
        lbl = c["raw_label"]
        vals = {round(volumes[ak].get(lbl, 0.0), 6) for ak in assigned_keys}
        if vals == {0.0}:
            continue
        if len(vals) == 1:
            v = next(iter(vals))
            if v > 0:
                fc = final_concs.get(assigned_keys[0], {}).get(lbl)
                if fc is not None and c["stock_unit"]:
                    fixed_parts.append(f"{c['base_name']} = {_fmt_num(v)} {vol_unit} ({_fmt_conc(fc, c['stock_unit'])})")
                else:
                    fixed_parts.append(f"{c['base_name']} = {_fmt_num(v)} {vol_unit}")
        else:
            varying_comps.append(c)
    fixed_str = f"Fixed: {' | '.join(fixed_parts)}" if fixed_parts else ""
    return fixed_str, varying_comps


def build_reaction_setup_slides(
    prs, layout, slide_num: int, run_date: str, meta: Dict, operator: str,
    assignments: Dict[str, Any],
) -> int:
    """Add Table A+B reaction setup slide and chunked raw Component x Target matrix slides."""
    common_rows, variable_rows = split_recipe_common_and_variable(assignments)
    vol_unit = assignments.get("vol_unit") or "unit n/r"
    rxn_vol = assignments.get("rxn_vol")
    vol_txt = f"{_fmt_num(rxn_vol)} {vol_unit}" if rxn_vol else "reaction"

    # Slide 1: Table A + Table B
    s = prs.slides.add_slide(layout)
    add_title(s, "Reaction Setup & Target Assignment Recipe", f"Basis: {vol_txt} | {len(assignments['targets'])} targets | Common Backbone (Table A) + Variable Components (Table B)")
    add_footer(s, slide_num, run_date, meta, operator)
    slide_num += 1

    cur_y = 1.04
    if common_rows:
        _add_banner(s, 0.42, cur_y, 12.49, 0.34, "Table A — Common Reaction Components (identical across all targets)")
        ta_h = min(1.85, 0.32 + 0.32 * len(common_rows))
        ta = s.shapes.add_table(len(common_rows) + 1, 3, Inches(0.42), Inches(cur_y + 0.34), Inches(12.49), Inches(ta_h)).table
        for j, cw in enumerate((4.50, 2.30, 5.69)):
            ta.columns[j].width = Inches(cw)
        ta.rows[0].height = Inches(0.30)
        for j, h in enumerate(("Component", f"Volume ({vol_unit})", "Notes")):
            _style_cell(ta.cell(0, j), h, 8.8, True, RGB_WHITE, RGB_HDR_ALT, PP_ALIGN.LEFT if j != 1 else PP_ALIGN.CENTER)
        row_h = min(0.32, (ta_h - 0.30) / max(1, len(common_rows)))
        for idx, cr in enumerate(common_rows, start=1):
            ta.rows[idx].height = Inches(row_h)
            bg = RGB_ALT_ROW if idx % 2 == 1 else RGB_WHITE
            note = "Volume fixed; concentration varies per sample" if cr["is_template"] else "Identical across all targets"
            _style_cell(ta.cell(idx, 0), cr["component"], 8.4, True, RGB_NAVY, bg, PP_ALIGN.LEFT)
            _style_cell(ta.cell(idx, 1), _fmt_num(cr["volume"]), 8.4, False, RGB_DARK, bg)
            _style_cell(ta.cell(idx, 2), note, 8.1, False, RGB_MUTED, bg, PP_ALIGN.LEFT)
        cur_y += 0.34 + ta_h + 0.22

    # Paginate Table B vertically at 14 rows/slide if huge
    chunks = [variable_rows[i:i + 14] for i in range(0, max(1, len(variable_rows)), 14)]
    for c_idx, v_chunk in enumerate(chunks):
        if c_idx > 0:
            s = prs.slides.add_slide(layout)
            add_title(s, f"Reaction Setup Recipe — Table B (Part {c_idx + 1}/{len(chunks)})", f"Basis: {vol_txt}")
            add_footer(s, slide_num, run_date, meta, operator)
            slide_num += 1
            cur_y = 1.08
        _add_banner(s, 0.42, cur_y, 12.49, 0.34, f"Table B — Variable & Target-Specific Components ({vol_unit})")
        avail_h = max(1.60, 6.72 - (cur_y + 0.34))
        row_h = min(0.40, (avail_h - 0.34) / max(1, len(v_chunk)))
        bt = s.shapes.add_table(len(v_chunk) + 1, 5, Inches(0.42), Inches(cur_y + 0.34), Inches(12.49), Inches(0.34 + row_h * len(v_chunk))).table
        for j, cw in enumerate((1.15, 3.30, 5.94, 1.05, 1.05)):
            bt.columns[j].width = Inches(cw)
        bt.rows[0].height = Inches(0.34)
        for j, h in enumerate(("Target", f"Active Oligos ({vol_unit})", f"Chemistry / Mix ({vol_unit})", f"Water ({vol_unit})", f"Total ({vol_unit})")):
            _style_cell(bt.cell(0, j), h, 8.6, True, RGB_WHITE, RGB_HDR_ALT, PP_ALIGN.LEFT if j in (1, 2) else PP_ALIGN.CENTER)
        for r_i, vr in enumerate(v_chunk, start=1):
            bt.rows[r_i].height = Inches(row_h)
            bg = RGB_ALT_ROW if r_i % 2 == 1 else RGB_WHITE
            w_txt = _fmt_num(vr["water"]) if vr["water"] is not None else "—"
            for j, v in enumerate((vr["target"], vr["active_oligos"], vr["chemistry"], w_txt, _fmt_num(vr["total"]))):
                _style_cell(bt.cell(r_i, j), v, 8.0, j in (0, 4), RGB_NAVY if j == 0 else RGB_DARK, bg, PP_ALIGN.LEFT if j in (1, 2) else PP_ALIGN.CENTER)

    # Slide 2+: Raw Component x Target matrix (as-is) with descriptive multi-line column headers
    targets = assignments["targets"]
    t_chunks = [targets[i:i + RAW_MATRIX_COLS_PER_SLIDE] for i in range(0, len(targets), RAW_MATRIX_COLS_PER_SLIDE)]
    comp_rows = assignments["components"]
    total_row = assignments.get("total_row")
    r_chunks = [comp_rows[i:i + RAW_MATRIX_ROWS_PER_SLIDE] for i in range(0, max(1, len(comp_rows)), RAW_MATRIX_ROWS_PER_SLIDE)]
    for p_idx, t_chunk in enumerate(t_chunks, start=1):
        for r_idx, r_chunk in enumerate(r_chunks, start=1):
            include_total = bool(total_row) and (r_idx == len(r_chunks))
            n_data_rows = len(r_chunk) + (1 if include_total else 0)
            sr = prs.slides.add_slide(layout)
            part_bits: List[str] = []
            if len(t_chunks) > 1:
                part_bits.append(f"Cols {p_idx}/{len(t_chunks)}")
            if len(r_chunks) > 1:
                part_bits.append(f"Rows {r_idx}/{len(r_chunks)}")
            suffix = f" ({', '.join(part_bits)})" if part_bits else ""
            add_title(sr, f"Reaction Setup Matrix — Raw Input Table{suffix}", f"Source: {assignments['source']} | Descriptive headers derived from Target Assignments")
            add_footer(sr, slide_num, run_date, meta, operator)
            slide_num += 1
            hdrs = [assignments.get("header_label") or f"Component ({vol_unit})"] + [
                f"{assignments['display_names'].get(t, t)}\n({_short_tag(t)})" for t in t_chunk
            ]
            n_cols = len(hdrs)
            c0_w = 2.89
            cw = (12.49 - c0_w) / max(1, n_cols - 1)
            hdr_h = 0.62
            row_h = min(0.35, max(0.20, (5.75 - hdr_h) / max(1, n_data_rows)))
            rt = sr.shapes.add_table(n_data_rows + 1, n_cols, Inches(0.42), Inches(1.04), Inches(12.49), Inches(hdr_h + n_data_rows * row_h)).table
            rt.columns[0].width = Inches(c0_w)
            for j in range(1, n_cols):
                rt.columns[j].width = Inches(cw)
            rt.rows[0].height = Inches(hdr_h)
            for j, h in enumerate(hdrs):
                _style_cell(rt.cell(0, j), h, 8.6 if j == 0 else 7.2, True, RGB_WHITE, RGB_HDR, PP_ALIGN.LEFT if j == 0 else PP_ALIGN.CENTER, lr_pt=2.0)
            for r_i, c in enumerate(r_chunk, start=1):
                rt.rows[r_i].height = Inches(row_h)
                bg = RGB_ALT_ROW if r_i % 2 == 1 else RGB_WHITE
                _style_cell(rt.cell(r_i, 0), c["raw_label"], 8.0, True, RGB_NAVY, bg, PP_ALIGN.LEFT)
                for j, t in enumerate(t_chunk, start=1):
                    v = assignments["volumes"][t].get(c["raw_label"], 0.0)
                    _style_cell(rt.cell(r_i, j), _fmt_num(v) if v > 0 else "", 8.0, False, RGB_DARK, bg)
            if include_total:
                rt.rows[n_data_rows].height = Inches(row_h)
                _style_cell(rt.cell(n_data_rows, 0), "Total", 8.4, True, RGB_NAVY, RGB_TOTAL_BG, PP_ALIGN.LEFT)
                for j, t in enumerate(t_chunk, start=1):
                    _style_cell(rt.cell(n_data_rows, j), _fmt_num(total_row.get(t, 0.0)), 8.4, True, RGB_NAVY, RGB_TOTAL_BG)
    return slide_num


def build_component_summary_slides(
    prs, layout, slide_num: int, run_date: str, meta: Dict, operator: str,
    assignments: Dict[str, Any], enriched_df: pd.DataFrame,
    *, quant_active: bool = False, curve_df: Optional[pd.DataFrame] = None,
    include_specificity: bool = False,
) -> int:
    """Render dynamic grouped grid (1x1..2x2), paginated grid, quant_per_set, or flat Option B fallback."""
    if enriched_df.empty:
        return slide_num
    oligo_sets_map = assignments["oligo_sets"]
    groups_dict: Dict[str, List[str]] = {}
    included_keys = set()
    rt_by_key: Dict[str, List[str]] = {}
    unmatched_targets: List[str] = []
    if "Raw_Target" in enriched_df.columns:
        for rt in dict.fromkeys(enriched_df["Raw_Target"].astype(str)):
            ak = _assignment_key_for_target(rt, assignments, enriched_df)
            if ak is not None:
                rt_by_key.setdefault(ak, []).append(rt)
            else:
                unmatched_targets.append(rt)
    for t in assignments["targets"]:
        oset = oligo_sets_map.get(t, t)
        actual_rts = rt_by_key.get(t) or [t]
        groups_dict.setdefault(oset, []).extend(actual_rts)
        included_keys.add(str(t))
    if unmatched_targets:
        groups_dict.setdefault("Unmatched Run Targets", []).extend(unmatched_targets)
    oligo_groups = list(groups_dict.items())
    samples = list(dict.fromkeys(enriched_df["Template"].astype(str)))
    mode = choose_grid_layout(oligo_groups, len(samples), quant_active=quant_active)

    sample_chunks = paginate_sample_columns(samples, GRID_MAX_SAMPLES_PER_CARD)
    if mode in ("1x2", "2+1", "2x2"):
        positions_check = _grid_positions(mode, len(oligo_groups))
        spec_extra_w = 1.15 if include_specificity else 0.0
        for (_, members), (_, _, card_w, _) in zip(oligo_groups, positions_check):
            _, var_comps = _fixed_and_varying_for_group(assignments, members, enriched_df)
            max_chunk_len = max(len(sc) for sc in sample_chunks)
            req_w = 0.72 + 0.58 * len(var_comps) + 0.75 * max_chunk_len + spec_extra_w
            if req_w > card_w:
                mode = "flat"
                break

    if mode == "flat":
        return _build_flat_summary_slide(prs, layout, slide_num, run_date, meta, operator, enriched_df, samples, include_specificity)
    if mode == "quant_per_set":
        return _build_quant_per_set_slides(prs, layout, slide_num, run_date, meta, operator, assignments, oligo_groups, enriched_df, samples, curve_df, include_specificity)

    # Dynamic card grid (1x1, 1x2, 2x1, 2+1, 2x2) with optional horizontal sample pagination
    for p_idx, s_chunk in enumerate(sample_chunks, start=1):
        s = prs.slides.add_slide(layout)
        p_lbl = f" (Part {p_idx}/{len(sample_chunks)})" if len(sample_chunks) > 1 else ""
        add_title(s, f"Component Combination Summary{p_lbl}", "Cq ± SD (n/N) stacked with Tm (°C) | Full fixed primer names shown in each card banner")
        add_footer(s, slide_num, run_date, meta, operator)
        slide_num += 1
        positions = _grid_positions(mode, len(oligo_groups))
        for (oset, members), (x, y, w, h) in zip(oligo_groups, positions):
            _render_group_card(s, x, y, w, h, oset, members, assignments, enriched_df, s_chunk, include_specificity=include_specificity)
    return slide_num


def _grid_positions(mode: str, n_groups: int) -> List[Tuple[float, float, float, float]]:
    if mode == "1x1":
        return [(0.42, 1.04, 12.49, 5.60)]
    if mode == "1x2":
        return [(0.42, 1.04, 6.13, 5.60), (6.78, 1.04, 6.13, 5.60)]
    if mode == "2x1":
        return [(0.42, 1.00, 12.49, 2.75), (0.42, 3.92, 12.49, 2.75)]
    if mode == "2+1":
        return [(0.42, 1.00, 6.13, 2.72), (6.78, 1.00, 6.13, 2.72), (0.42, 3.90, 12.49, 2.75)]
    return [
        (0.42, 0.98, 6.13, 2.76), (6.78, 0.98, 6.13, 2.76),
        (0.42, 3.88, 6.13, 2.76), (6.78, 3.88, 6.13, 2.76),
    ][:n_groups]


def _render_group_card(
    slide, x: float, y: float, w: float, h: float, oset: str, members: List[str],
    assignments: Dict[str, Any], enriched_df: pd.DataFrame, s_chunk: List[str],
    *, include_specificity: bool = False,
) -> None:
    fixed_str, var_comps = _fixed_and_varying_for_group(assignments, members, enriched_df)
    banner_h = 0.42 if fixed_str else 0.30
    _add_banner(slide, x, y, w, banner_h, oset, fixed_str, f1=8.5, f2=6.7)
    hdrs = ["Target"] + [c["base_name"] for c in var_comps] + s_chunk + (["Spec."] if include_specificity else [])
    n_cols = len(hdrs)
    t_w, v_w = 0.72, 0.58
    spec_w = 1.15 if include_specificity else 0.0
    s_w = max(0.75, (w - t_w - v_w * len(var_comps) - spec_w) / max(1, len(s_chunk)))
    col_w = [t_w] + [v_w] * len(var_comps) + [s_w] * len(s_chunk) + ([spec_w] if include_specificity else [])
    if sum(col_w) > w:
        scale = w / sum(col_w)
        col_w = [cw * scale for cw in col_w]
    tbl_h = max(0.90, h - banner_h)
    hdr_h = 0.32
    row_h = min(0.44, (tbl_h - hdr_h) / max(1, len(members)))
    tbl = slide.shapes.add_table(len(members) + 1, n_cols, Inches(x), Inches(y + banner_h), Inches(sum(col_w)), Inches(hdr_h + row_h * len(members))).table
    for j, cw in enumerate(col_w):
        tbl.columns[j].width = Inches(cw)
    tbl.rows[0].height = Inches(hdr_h)
    for j, hdr_txt in enumerate(hdrs):
        _style_cell(tbl.cell(0, j), hdr_txt, 7.2, True, RGB_WHITE, RGB_HDR_ALT, lr_pt=1.5)
    for r_i, rt in enumerate(members, start=1):
        tbl.rows[r_i].height = Inches(row_h)
        bg = RGB_ALT_ROW if r_i % 2 == 1 else RGB_WHITE
        _style_cell(tbl.cell(r_i, 0), rt, 7.4, True, RGB_NAVY, bg, PP_ALIGN.LEFT, lr_pt=2.5)
        for v_j, vc in enumerate(var_comps, start=1):
            ak = _assignment_key_for_target(str(rt), assignments, enriched_df)
            vol_txt = _fmt_num(assignments["volumes"].get(ak, {}).get(vc["raw_label"], 0.0)) if ak is not None else "—"
            _style_cell(tbl.cell(r_i, v_j), vol_txt, 7.4, False, RGB_DARK, bg)
        sub_rt = enriched_df[enriched_df["Raw_Target"].astype(str) == str(rt)]
        for s_j, tmpl in enumerate(s_chunk, start=1 + len(var_comps)):
            match = sub_rt[sub_rt["Template"].astype(str) == tmpl]
            l1, l2, is_amp = _format_cell_metrics(match.iloc[0] if not match.empty else None)
            is_ntc_hit = is_amp and (ROLE_NTC in tmpl.lower() or "blank" in tmpl.lower())
            _style_two_line(
                tbl.cell(r_i, s_j), l1, l2, f1=6.9, f2=6.0, b1=is_ntc_hit,
                c1=(RGB_RED_TXT if is_ntc_hit else (RGB_MUTED if not is_amp else RGB_DARK)),
                c2=(RGB_RED_TXT if is_ntc_hit else RGB_MUTED),
                bg=(RED_BG if is_ntc_hit else bg),
            )
        if include_specificity:
            spec = _summarize_target_specificity(sub_rt, s_chunk)
            _style_cell(tbl.cell(r_i, n_cols - 1), spec, 6.2, False, RGB_DARK, bg, PP_ALIGN.LEFT, lr_pt=1.5)


def _build_quant_per_set_slides(
    prs, layout, slide_num: int, run_date: str, meta: Dict, operator: str,
    assignments: Dict[str, Any], oligo_groups: List[Tuple[str, List[str]]],
    enriched_df: pd.DataFrame, samples: List[str], curve_df: Optional[pd.DataFrame],
    include_specificity: bool = False,
) -> int:
    has_multi_curve = bool(
        curve_df is not None
        and not curve_df.empty
        and "Curve_ID" in curve_df.columns
        and curve_df["Curve_ID"].dropna().nunique() > 1
    )
    for oset, members in oligo_groups:
        fixed_str, var_comps = _fixed_and_varying_for_group(assignments, members, enriched_df)
        row_items: List[Tuple[str, Optional[str]]] = []
        for rt in members:
            if has_multi_curve:
                sub_c = enriched_df[enriched_df["Raw_Target"].astype(str) == str(rt)]
                cids = list(dict.fromkeys(sub_c["Curve_ID"].dropna().astype(str))) if "Curve_ID" in sub_c.columns else []
                row_items.extend([(rt, cid) for cid in (cids or [None])])
            else:
                row_items.append((rt, None))
        chunks = [row_items[i:i + QUANT_MAX_ROWS_PER_SLIDE] for i in range(0, max(1, len(row_items)), QUANT_MAX_ROWS_PER_SLIDE)]
        for c_idx, chunk in enumerate(chunks, start=1):
            s = prs.slides.add_slide(layout)
            part = f" (Part {c_idx}/{len(chunks)})" if len(chunks) > 1 else ""
            add_title(s, f"Standard Curve Summary — {oset}{part}", "Full-width Oligo_Set view with Cq ± SD (n/N), Tm (°C), R², and Efficiency %")
            add_footer(s, slide_num, run_date, meta, operator)
            slide_num += 1
            _add_banner(s, 0.42, 1.00, 12.49, 0.44, oset, fixed_str, f1=9.6, f2=7.8)
            hdrs = ["Target"] + (["Curve_ID"] if has_multi_curve else []) + [c["base_name"] for c in var_comps] + samples + ["R²", "Eff (%)"] + (["Specificity"] if include_specificity else [])
            spec_w = 1.60 if include_specificity else 0.0
            fixed_w = 0.78 + (0.85 if has_multi_curve else 0.0) + 0.62 * len(var_comps) + 1.24 + spec_w
            sw = max(0.72, (12.49 - fixed_w) / max(1, len(samples)))
            col_w = [0.78] + ([0.85] if has_multi_curve else []) + [0.62] * len(var_comps) + [sw] * len(samples) + [0.62, 0.62] + ([spec_w] if include_specificity else [])
            scale = 12.49 / sum(col_w)
            col_w = [w * scale for w in col_w]
            row_h = min(0.62, max(0.32, 4.70 / max(1, len(chunk))))
            tbl = s.shapes.add_table(len(chunk) + 1, len(hdrs), Inches(0.42), Inches(1.44), Inches(12.49), Inches(0.42 + row_h * len(chunk))).table
            for j, cw in enumerate(col_w):
                tbl.columns[j].width = Inches(cw)
            tbl.rows[0].height = Inches(0.42)
            for j, h in enumerate(hdrs):
                _style_cell(tbl.cell(0, j), h, 7.2, True, RGB_WHITE, RGB_HDR_ALT, lr_pt=1.5)
            for r_i, (rt, cid) in enumerate(chunk, start=1):
                tbl.rows[r_i].height = Inches(row_h)
                bg = RGB_ALT_ROW if r_i % 2 == 1 else RGB_WHITE
                col_pos = 0
                _style_cell(tbl.cell(r_i, col_pos), rt, 7.6, True, RGB_NAVY, bg, PP_ALIGN.LEFT, lr_pt=2.5); col_pos += 1
                if has_multi_curve:
                    _style_cell(tbl.cell(r_i, col_pos), cid or "—", 7.3, False, RGB_DARK, bg); col_pos += 1
                for vc in var_comps:
                    ak = _assignment_key_for_target(str(rt), assignments, enriched_df)
                    vol_txt = _fmt_num(assignments["volumes"].get(ak, {}).get(vc["raw_label"], 0.0)) if ak is not None else "—"
                    _style_cell(tbl.cell(r_i, col_pos), vol_txt, 7.5, False, RGB_DARK, bg); col_pos += 1
                sub_rt = enriched_df[enriched_df["Raw_Target"].astype(str) == str(rt)]
                if cid is not None and "Curve_ID" in sub_rt.columns:
                    sub_rt = sub_rt[sub_rt["Curve_ID"].astype(str) == cid]
                for tmpl in samples:
                    match = sub_rt[sub_rt["Template"].astype(str) == tmpl]
                    l1, l2, is_amp = _format_cell_metrics(match.iloc[0] if not match.empty else None)
                    is_ntc_hit = is_amp and (ROLE_NTC in tmpl.lower() or "blank" in tmpl.lower())
                    _style_two_line(tbl.cell(r_i, col_pos), l1, l2, f1=6.7, f2=5.8, b1=is_ntc_hit, c1=(RGB_RED_TXT if is_ntc_hit else (RGB_MUTED if not is_amp else RGB_DARK)), bg=(RED_BG if is_ntc_hit else bg))
                    col_pos += 1
                r2_s, eff_s = "—", "—"
                if curve_df is not None and not curve_df.empty:
                    ak = _assignment_key_for_target(str(rt), assignments, enriched_df)
                    disp_lbl = (
                        str(sub_rt["Oligo_Combination"].iloc[0])
                        if (not sub_rt.empty and "Oligo_Combination" in sub_rt.columns)
                        else assignments["display_names"].get(ak or rt, rt)
                    )
                    cm = curve_df[curve_df["Oligo_Combination"] == disp_lbl]
                    if cm.empty and ak is not None:
                        cm = curve_df[curve_df["Oligo_Combination"] == assignments["display_names"].get(ak, rt)]
                    if cid is not None and "Curve_ID" in cm.columns:
                        cm = cm[cm["Curve_ID"].astype(str) == cid]
                    if not cm.empty:
                        cr = cm.iloc[0]
                        if pd.notna(cr.get("R_Squared")):
                            r2_s = f"{float(cr['R_Squared']):.3f}"
                        if pd.notna(cr.get("Efficiency_Pct")):
                            eff_s = f"{float(cr['Efficiency_Pct']):.1f}%"
                _style_cell(tbl.cell(r_i, col_pos), r2_s, 7.3, r2_s != "—", RGB_GOOD_TXT if r2_s != "—" else RGB_MUTED, RGB_GOOD_BG if r2_s != "—" else bg)
                _style_cell(tbl.cell(r_i, col_pos + 1), eff_s, 7.3, eff_s != "—", RGB_GOOD_TXT if eff_s != "—" else RGB_MUTED, RGB_GOOD_BG if eff_s != "—" else bg)
                if include_specificity:
                    spec = _summarize_target_specificity(sub_rt, samples)
                    _style_cell(tbl.cell(r_i, col_pos + 2), spec, 6.2, False, RGB_DARK, bg, PP_ALIGN.LEFT, lr_pt=1.5)
    return slide_num


def _build_flat_summary_slide(
    prs, layout, slide_num: int, run_date: str, meta: Dict, operator: str,
    enriched_df: pd.DataFrame, samples: List[str], include_specificity: bool,
) -> int:
    targets_order = list(dict.fromkeys(enriched_df["Raw_Target"].astype(str)))
    hdrs = ["Target", "Oligo Combination"] + samples + (["Specificity"] if include_specificity else [])
    fixed_w = 0.85 + 3.40 + (2.60 if include_specificity else 0.0)
    sw = max(1.05, (12.49 - fixed_w) / max(1, len(samples)))
    col_w = [0.85, 3.40] + [sw] * len(samples) + ([2.60] if include_specificity else [])
    scale = 12.49 / sum(col_w)
    col_w = [w * scale for w in col_w]

    t_chunks = [
        targets_order[i:i + FLAT_MAX_ROWS_PER_SLIDE]
        for i in range(0, max(1, len(targets_order)), FLAT_MAX_ROWS_PER_SLIDE)
    ]
    for c_idx, t_chunk in enumerate(t_chunks, start=1):
        s = prs.slides.add_slide(layout)
        part = f" (Part {c_idx}/{len(t_chunks)})" if len(t_chunks) > 1 else ""
        add_title(s, f"Component Combination Summary — All Targets (Flat Table){part}", "Auto-selected fallback layout (Option B)")
        add_footer(s, slide_num, run_date, meta, operator)
        slide_num += 1
        row_h = min(0.45, max(0.24, 5.45 / max(1, len(t_chunk))))
        tbl = s.shapes.add_table(len(t_chunk) + 1, len(hdrs), Inches(0.42), Inches(1.00), Inches(12.49), Inches(0.32 + row_h * len(t_chunk))).table
        for j, cw in enumerate(col_w):
            tbl.columns[j].width = Inches(cw)
        tbl.rows[0].height = Inches(0.32)
        for j, h in enumerate(hdrs):
            _style_cell(tbl.cell(0, j), h, 7.8, True, RGB_WHITE, RGB_HDR, PP_ALIGN.LEFT if j in (1, len(hdrs) - 1) and include_specificity else PP_ALIGN.CENTER)
        for r_i, rt in enumerate(t_chunk, start=1):
            tbl.rows[r_i].height = Inches(row_h)
            bg = RGB_ALT_ROW if r_i % 2 == 1 else RGB_WHITE
            sub_rt = enriched_df[enriched_df["Raw_Target"].astype(str) == rt]
            combo = str(sub_rt["Oligo_Combination"].iloc[0])
            _style_cell(tbl.cell(r_i, 0), rt, 7.5, True, RGB_NAVY, bg, PP_ALIGN.LEFT)
            _style_cell(tbl.cell(r_i, 1), combo, 7.4, False, RGB_DARK, bg, PP_ALIGN.LEFT)
            for s_j, tmpl in enumerate(samples, start=2):
                m = sub_rt[sub_rt["Template"].astype(str) == tmpl]
                if len(m) > 1 and "Annealing_Temp_C" in m.columns and m["Annealing_Temp_C"].dropna().nunique() > 1:
                    parts: List[str] = []
                    any_ntc_hit = False
                    any_amp = False
                    for _, trow in m.iterrows():
                        l1, l2, is_amp = _format_cell_metrics(trow)
                        any_amp = any_amp or is_amp
                        if is_amp and (ROLE_NTC in tmpl.lower() or "blank" in tmpl.lower()):
                            any_ntc_hit = True
                        t_lbl = f"{float(trow['Annealing_Temp_C']):g}°C: " if pd.notna(trow.get("Annealing_Temp_C")) else ""
                        parts.append(f"{t_lbl}{l1}" + (f"; {l2}" if l2 else ""))
                    _style_cell(tbl.cell(r_i, s_j), "\n".join(parts), 6.5, any_ntc_hit, RGB_RED_TXT if any_ntc_hit else (RGB_MUTED if not any_amp else RGB_DARK), RED_BG if any_ntc_hit else bg)
                else:
                    l1, l2, is_amp = _format_cell_metrics(m.iloc[0] if not m.empty else None)
                    is_ntc_hit = is_amp and (ROLE_NTC in tmpl.lower() or "blank" in tmpl.lower())
                    _style_cell(tbl.cell(r_i, s_j), f"{l1}; {l2}" if l2 else l1, 7.2, is_ntc_hit, RGB_RED_TXT if is_ntc_hit else (RGB_MUTED if not is_amp else RGB_DARK), RED_BG if is_ntc_hit else bg)
            if include_specificity:
                spec = _summarize_target_specificity(sub_rt, samples)
                _style_cell(tbl.cell(r_i, len(hdrs) - 1), spec, 6.8, False, RGB_DARK, bg, PP_ALIGN.LEFT)
    return slide_num


def add_high_rep_continuation_slides(
    prs, layout, slide_num: int, run_date: str, meta: Dict, operator: str,
    title_base: str, subtitle_base: str, sub_tmpl: pd.DataFrame,
) -> int:
    """Render replicates beyond row 10 on side-by-side 2-column continuation slides (up to 36/slide)."""
    rem = sub_tmpl.iloc[HIGH_REP_MAIN_SLIDE_MAX:]
    total_n = len(sub_tmpl)
    per_slide = HIGH_REP_CONT_PANEL_MAX * 2
    for offset in range(0, len(rem), per_slide):
        chunk = rem.iloc[offset:offset + per_slide]
        start_num = HIGH_REP_MAIN_SLIDE_MAX + offset + 1
        end_num = start_num + len(chunk) - 1
        s = prs.slides.add_slide(layout)
        add_title(s, f"{title_base} (Cont. {start_num}–{end_num} of {total_n})", subtitle_base)
        add_footer(s, slide_num, run_date, meta, operator)
        slide_num += 1
        mid = math.ceil(len(chunk) / 2)
        panels = [(0.42, chunk.iloc[:mid], start_num), (6.87, chunk.iloc[mid:], start_num + mid)]
        sub_hdrs = ["Well", "Amp", "Cq", "Tm (°C)", "-dF/dT", "Notes"]
        sub_w = [0.68, 0.58, 0.78, 0.80, 0.82, 2.38]
        for x_in, p_df, s_idx in panels:
            if p_df.empty:
                continue
            _add_banner(s, x_in, 1.06, sum(sub_w), 0.30, f"Replicates {s_idx}–{s_idx + len(p_df) - 1} of {total_n}", f1=8.6)
            row_h = min(0.36, max(0.22, 4.95 / max(1, len(p_df))))
            t = s.shapes.add_table(len(p_df) + 1, 6, Inches(x_in), Inches(1.36), Inches(sum(sub_w)), Inches(0.32 + row_h * len(p_df))).table
            for j, cw in enumerate(sub_w):
                t.columns[j].width = Inches(cw)
            t.rows[0].height = Inches(0.32)
            for j, h in enumerate(sub_hdrs):
                _style_cell(t.cell(0, j), h, 8.0, True, RGB_WHITE, RGB_HDR_ALT)
            for r_i, (_, row) in enumerate(p_df.iterrows(), start=1):
                t.rows[r_i].height = Inches(row_h)
                is_amp = bool(row.get("Amplified"))
                bg = RGB_ND_BG if not is_amp else (RGB_ALT_ROW if r_i % 2 == 1 else RGB_WHITE)
                cq_s = f"{float(row['Cq']):.2f}" if pd.notna(row.get("Cq")) else "ND"
                tm_s = f"{float(row['Tm_C']):.1f}" if pd.notna(row.get("Tm_C")) else "—"
                df_s = f"{float(row['Melt_Peak_dFdT']):.0f}" if pd.notna(row.get("Melt_Peak_dFdT")) else "—"
                note_s = "Dropout" if not is_amp else ""
                for j, v in enumerate((str(row.get("Well", "")), "Yes" if is_amp else "No", cq_s, tm_s, df_s, note_s)):
                    _style_cell(t.cell(r_i, j), v, 7.6, j == 0, RGB_NAVY if j == 0 else (RGB_MUTED if not is_amp else RGB_DARK), bg, PP_ALIGN.LEFT if j == 5 else PP_ALIGN.CENTER)
    return slide_num
