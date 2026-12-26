"""Markdown, LaTeX, and Typst report sections for Target Assignments (Table A+B, concentrations, split pivots)."""

from typing import Any, Callable, Dict, List, Optional

import pandas as pd

from qpcr_pipeline.target_assignments import _fmt_conc, _fmt_num, split_recipe_common_and_variable
from qpcr_pipeline.typst_helpers import typst_escape

_MD_MAX_SAMPLES_PER_BLOCK = 5


def md_escape_cell(text: Any) -> str:
    """Escape raw pipe characters so Markdown viewers and table parsers never mis-split cells."""
    return str(text if text is not None else "").replace("|", r"\|")


def _fmt_sample_cell(row: Optional[pd.Series]) -> str:
    if row is None:
        return "—"
    rep = str(row.get("Replicates_Amplified") or "")
    mean_cq = row.get("Mean_Cq")
    sd_cq = row.get("SD_Cq")
    mean_tm = row.get("Mean_Tm_C")
    if mean_cq is None or pd.isna(mean_cq):
        return f"ND ({rep})" if rep else "ND"
    cq_s = f"{float(mean_cq):.1f} ± {float(sd_cq):.2f}" if (sd_cq is not None and not pd.isna(sd_cq)) else f"{float(mean_cq):.1f}"
    tm_s = f"; {float(mean_tm):.1f} °C" if (mean_tm is not None and not pd.isna(mean_tm)) else ""
    return f"{cq_s} ({rep}){tm_s}" if rep else f"{cq_s}{tm_s}"


def _group_targets_by_set(assignments: Dict[str, Any]) -> List[tuple]:
    groups: Dict[str, List[str]] = {}
    for rt in assignments["targets"]:
        oset = assignments["oligo_sets"].get(rt, rt)
        groups.setdefault(oset, []).append(rt)
    return list(groups.items())


def _active_comps_with_stock(assignments: Dict[str, Any], members: List[str]) -> List[Dict[str, Any]]:
    volumes = assignments["volumes"]
    out = []
    for c in assignments["components"]:
        if c["is_template"]:
            continue
        if any(volumes[rt].get(c["raw_label"], 0.0) > 0 for rt in members):
            out.append(c)
    return out


def _conc_col_headers(active_c: List[Dict[str, Any]]) -> List[str]:
    """Build derived concentration headers, keeping raw stock label when (base_name, unit) collides."""
    counts: Dict[tuple, int] = {}
    for c in active_c:
        k = (c["base_name"], c["stock_unit"] or "n/r")
        counts[k] = counts.get(k, 0) + 1
    hdrs: List[str] = []
    for c in active_c:
        unit = c["stock_unit"] or "n/r"
        k = (c["base_name"], unit)
        hdrs.append(c["raw_label"] if counts[k] > 1 else f"{c['base_name']} ({unit})")
    return hdrs


def _rows_for_member(enriched_df: pd.DataFrame, member_key: str) -> List[tuple]:
    """Return (display_row_label, sub_df) pairs preserving distinct run-target and temperature identities."""
    key_col = "Assignment_Key" if "Assignment_Key" in enriched_df.columns else "Raw_Target"
    sub_all = enriched_df[enriched_df[key_col].astype(str) == str(member_key)]
    if sub_all.empty:
        return [(member_key, sub_all)]
    out: List[tuple] = []
    has_temp = "Annealing_Temp_C" in sub_all.columns
    for urt in dict.fromkeys(sub_all["Raw_Target"].astype(str)):
        sub_u = sub_all[sub_all["Raw_Target"].astype(str) == urt]
        if has_temp and sub_u["Annealing_Temp_C"].dropna().nunique() > 1:
            for t_val in sorted(sub_u["Annealing_Temp_C"].dropna().unique()):
                t_lbl = f"{float(t_val):g} °C"
                out.append((f"{urt} ({t_lbl})", sub_u[sub_u["Annealing_Temp_C"] == t_val]))
            na_sub = sub_u[sub_u["Annealing_Temp_C"].isna()]
            if not na_sub.empty:
                out.append((f"{urt} (n/a)", na_sub))
        else:
            out.append((urt, sub_u))
    return out


def format_target_assignments_md(
    assignments: Dict[str, Any],
    enriched_df: Optional[pd.DataFrame] = None,
) -> str:
    """Format Table A+B reaction setup, derived final concentrations, and split pivot tables in Markdown."""
    vol_unit = assignments.get("vol_unit") or "unit n/r"
    rxn_vol = assignments.get("rxn_vol")
    vol_lbl = f" ({_fmt_num(rxn_vol)} {vol_unit} / reaction)" if rxn_vol else ""
    common_rows, variable_rows = split_recipe_common_and_variable(assignments)

    lines: List[str] = ["", f"## Reaction Setup Recipe{vol_lbl}", ""]
    if common_rows:
        lines.extend([
            "### Table A — Common Reaction Components *(identical across all targets)*",
            "",
            f"| Component | Volume ({vol_unit}) | Notes |",
            "| :--- | ---: | :--- |",
        ])
        for cr in common_rows:
            note = "Fixed volume; concentration varies per sample (see `## Templates` / `## Sample Concentrations`)" if cr["is_template"] else "Shared across all targets"
            lines.append(f"| {md_escape_cell(cr['component'])} | {_fmt_num(cr['volume'])} | {note} |")
        lines.append("")

    if variable_rows:
        lines.extend([
            "### Table B — Variable & Target-Specific Components",
            "",
            f"| Raw Target | Active Oligos ({vol_unit}) | Chemistry / Mix ({vol_unit}) | Water ({vol_unit}) | Total ({vol_unit}) |",
            "| :--- | :--- | :--- | ---: | ---: |",
        ])
        for vr in variable_rows:
            w_s = _fmt_num(vr["water"]) if vr["water"] is not None else "—"
            lines.append(
                f"| {md_escape_cell(vr['target'])} | {md_escape_cell(vr['active_oligos'])} | "
                f"{md_escape_cell(vr['chemistry'])} | {w_s} | {_fmt_num(vr['total'])} |"
            )
        lines.append("")

    # Derived Final Concentrations split by Oligo_Set
    lines.extend(["## Derived Final Concentrations", ""])
    for oset, members in _group_targets_by_set(assignments):
        active_c = _active_comps_with_stock(assignments, members)
        if not active_c:
            continue
        lines.append(f"### {md_escape_cell(oset)}")
        hdrs = ["Raw Target", "Descriptive Name"] + _conc_col_headers(active_c)
        lines.append("| " + " | ".join(md_escape_cell(h) for h in hdrs) + " |")
        lines.append("| :--- | :--- |" + " ---: |" * len(active_c))
        for rt in members:
            dname = assignments["display_names"].get(rt, rt)
            vals = []
            for c in active_c:
                fc = assignments["final_concs"][rt].get(c["raw_label"])
                vals.append(_fmt_conc(fc, c["stock_unit"]) if (fc is not None and c["stock_unit"]) else "—")
            lines.append("| " + " | ".join(md_escape_cell(v) for v in ([rt, dname] + vals)) + " |")
        lines.append("")

    # Grouped Pivot Summary Tables (split by Oligo_Set; wrap sample cols when > 5)
    if enriched_df is not None and not enriched_df.empty:
        samples = list(dict.fromkeys(enriched_df["Template"].astype(str)))
        s_chunks = [samples[i:i + _MD_MAX_SAMPLES_PER_BLOCK] for i in range(0, len(samples), _MD_MAX_SAMPLES_PER_BLOCK)]
        lines.extend(["## Component Combination Pivot Summary", ""])
        has_multi_curve = "Curve_ID" in enriched_df.columns and enriched_df["Curve_ID"].dropna().nunique() > 1
        for oset, members in _group_targets_by_set(assignments):
            for c_idx, s_chunk in enumerate(s_chunks, start=1):
                part = f" *(Samples {c_idx}/{len(s_chunks)})*" if len(s_chunks) > 1 else ""
                lines.append(f"### {md_escape_cell(oset)}{part}")
                hdrs = ["Raw Target"] + (["Curve_ID"] if has_multi_curve else []) + s_chunk
                lines.append("| " + " | ".join(md_escape_cell(h) for h in hdrs) + " |")
                lines.append("| :--- |" + (" :--- |" if has_multi_curve else "") + " :--- |" * len(s_chunk))
                for rt in members:
                    for row_lbl, sub_rt in _rows_for_member(enriched_df, rt):
                        cids = list(dict.fromkeys(sub_rt["Curve_ID"].dropna().astype(str))) if has_multi_curve else [None]
                        for cid in (cids or [None]):
                            cur = sub_rt[sub_rt["Curve_ID"].astype(str) == cid] if (cid is not None and has_multi_curve) else sub_rt
                            cells = [row_lbl] + ([cid or "—"] if has_multi_curve else [])
                            for tmpl in s_chunk:
                                m = cur[cur["Template"].astype(str) == tmpl]
                                cells.append(_fmt_sample_cell(m.iloc[0] if not m.empty else None))
                            lines.append("| " + " | ".join(md_escape_cell(x) for x in cells) + " |")
                lines.append("")

    return "\n".join(lines)


def format_target_assignments_tex(
    assignments: Dict[str, Any],
    enriched_df: Optional[pd.DataFrame],
    tex_escape: Callable[[str], str],
) -> str:
    """Format Table A+B reaction setup, derived final concentrations, and split pivots in LaTeX."""
    vol_unit = assignments.get("vol_unit") or "unit n/r"
    common_rows, variable_rows = split_recipe_common_and_variable(assignments)
    lines: List[str] = [r"\subsection*{Reaction Setup Recipe (Table A + Table B)}"]
    if common_rows:
        lines.extend([
            r"\textbf{\footnotesize Table A --- Common Reaction Components}\\[2pt]",
            r"\footnotesize\begin{tabular}{@{}lrl@{}}\toprule",
            rf"\textbf{{Component}} & \textbf{{Vol ({tex_escape(vol_unit)})}} & \textbf{{Notes}} \\\midrule",
        ])
        for cr in common_rows:
            note = "Fixed volume; conc. varies by sample" if cr["is_template"] else "Identical across targets"
            lines.append(f"{tex_escape(cr['component'])} & {_fmt_num(cr['volume'])} & {tex_escape(note)} \\\\")
        lines.append(r"\bottomrule\end{tabular}\\[6pt]")
    if variable_rows:
        lines.extend([
            r"\textbf{\footnotesize Table B --- Variable \& Target-Specific Components}\\[2pt]",
            r"\footnotesize\begin{tabular}{@{}lp{1.75in}p{2.65in}rr@{}}\toprule",
            r"\textbf{Target} & \textbf{Active Oligos} & \textbf{Chemistry / Mix} & \textbf{Water} & \textbf{Total} \\\midrule",
        ])
        for vr in variable_rows:
            w_s = _fmt_num(vr["water"]) if vr["water"] is not None else "---"
            lines.append(
                f"{tex_escape(vr['target'])} & {tex_escape(vr['active_oligos'])} & "
                f"{tex_escape(vr['chemistry'])} & {w_s} & {_fmt_num(vr['total'])} \\\\"
            )
        lines.append(r"\bottomrule\end{tabular}\\[8pt]")
    lines.append(r"\subsection*{Derived Final Concentrations}")
    for oset, members in _group_targets_by_set(assignments):
        active_c = _active_comps_with_stock(assignments, members)
        if not active_c:
            continue
        lines.append(rf"\textbf{{\footnotesize {tex_escape(oset)}}}\\[2pt]")
        col_spec = "@{}lp{1.85in}" + "r" * len(active_c) + "@{}"
        hdr_cells = [r"\textbf{Raw Target}", r"\textbf{Descriptive Name}"] + [
            rf"\textbf{{{tex_escape(h)}}}" for h in _conc_col_headers(active_c)
        ]
        lines.append(r"\resizebox{\textwidth}{!}{%")
        lines.append(rf"\footnotesize\begin{{tabular}}{{{col_spec}}}\toprule")
        lines.append(" & ".join(hdr_cells) + r" \\\midrule")
        for rt in members:
            dname = assignments["display_names"].get(rt, rt)
            vals = []
            for c in active_c:
                fc = assignments["final_concs"][rt].get(c["raw_label"])
                vals.append(tex_escape(_fmt_conc(fc, c["stock_unit"]) if (fc is not None and c["stock_unit"]) else "—"))
            lines.append(f"{tex_escape(rt)} & {tex_escape(dname)} & " + " & ".join(vals) + r" \\")
        lines.append(r"\bottomrule\end{tabular}}\\[6pt]")
    if enriched_df is not None and not enriched_df.empty:
        samples = list(dict.fromkeys(enriched_df["Template"].astype(str)))
        s_chunks = [samples[i:i + _MD_MAX_SAMPLES_PER_BLOCK] for i in range(0, len(samples), _MD_MAX_SAMPLES_PER_BLOCK)]
        lines.append(r"\subsection*{Component Combination Pivot Summary}")
        for oset, members in _group_targets_by_set(assignments):
            for c_idx, s_chunk in enumerate(s_chunks, start=1):
                part = f" (Samples {c_idx}/{len(s_chunks)})" if len(s_chunks) > 1 else ""
                lines.append(rf"\textbf{{\footnotesize {tex_escape(oset + part)}}}\\[2pt]")
                col_spec = "@{}l" + "l" * len(s_chunk) + "@{}"
                lines.append(rf"\footnotesize\begin{{tabular}}{{{col_spec}}}\toprule")
                lines.append(r"\textbf{Target} & " + " & ".join(rf"\textbf{{{tex_escape(s)}}}" for s in s_chunk) + r" \\\midrule")
                for rt in members:
                    for row_lbl, sub_rt in _rows_for_member(enriched_df, rt):
                        vals = []
                        for tmpl in s_chunk:
                            m = sub_rt[sub_rt["Template"].astype(str) == tmpl]
                            vals.append(tex_escape(_fmt_sample_cell(m.iloc[0] if not m.empty else None)))
                        lines.append(f"{tex_escape(row_lbl)} & " + " & ".join(vals) + r" \\")
                lines.append(r"\bottomrule\end{tabular}\\[6pt]")
    return "\n".join(lines)


def format_target_assignments_typst(
    assignments: Dict[str, Any],
    enriched_df: Optional[pd.DataFrame],
    typst_table: Callable[..., str],
) -> str:
    """Format Table A+B reaction setup, derived final concentrations, and split pivots in Typst."""
    vol_unit = assignments.get("vol_unit") or "unit n/r"
    common_rows, variable_rows = split_recipe_common_and_variable(assignments)
    blocks: List[str] = ["\n= Reaction Setup Recipe (Table A + Table B)\n"]
    if common_rows:
        t_rows = [
            [cr["component"], _fmt_num(cr["volume"]), "Fixed volume; conc. varies by sample" if cr["is_template"] else "Shared across targets"]
            for cr in common_rows
        ]
        blocks.append("== Table A — Common Reaction Components\n" + typst_table(["Component", f"Volume ({vol_unit})", "Notes"], t_rows, columns="(2.1in, 1.1in, 1fr)", align="(left, right, left)", font_size="8pt"))
    if variable_rows:
        v_rows = [
            [vr["target"], vr["active_oligos"], vr["chemistry"], _fmt_num(vr["water"]) if vr["water"] is not None else "—", _fmt_num(vr["total"])]
            for vr in variable_rows
        ]
        blocks.append("== Table B — Variable & Target-Specific Components\n" + typst_table(["Target", "Active Oligos", "Chemistry / Mix", "Water", "Total"], v_rows, columns="(0.7in, 1.7in, 1fr, 0.55in, 0.55in)", align="(left, left, left, right, right)", font_size="7.5pt"))
    blocks.append("\n= Derived Final Concentrations\n")
    for oset, members in _group_targets_by_set(assignments):
        active_c = _active_comps_with_stock(assignments, members)
        if not active_c:
            continue
        hdrs = ["Raw Target", "Descriptive Name"] + _conc_col_headers(active_c)
        c_rows = []
        for rt in members:
            dname = assignments["display_names"].get(rt, rt)
            vals = [rt, dname]
            for c in active_c:
                fc = assignments["final_concs"][rt].get(c["raw_label"])
                vals.append(_fmt_conc(fc, c["stock_unit"]) if (fc is not None and c["stock_unit"]) else "—")
            c_rows.append(vals)
        cols_spec = "(" + ", ".join(["0.85in", "1.65in"] + ["1fr"] * len(active_c)) + ")"
        align_spec = "(" + ", ".join(["left", "left"] + ["right"] * len(active_c)) + ")"
        blocks.append(f"== {typst_escape(oset)}\n" + typst_table(hdrs, c_rows, columns=cols_spec, align=align_spec, font_size="7.5pt"))
    if enriched_df is not None and not enriched_df.empty:
        samples = list(dict.fromkeys(enriched_df["Template"].astype(str)))
        s_chunks = [samples[i:i + _MD_MAX_SAMPLES_PER_BLOCK] for i in range(0, len(samples), _MD_MAX_SAMPLES_PER_BLOCK)]
        blocks.append("\n= Component Combination Pivot Summary\n")
        for oset, members in _group_targets_by_set(assignments):
            for c_idx, s_chunk in enumerate(s_chunks, start=1):
                part = f" (Samples {c_idx}/{len(s_chunks)})" if len(s_chunks) > 1 else ""
                p_rows = []
                for rt in members:
                    for row_lbl, sub_rt in _rows_for_member(enriched_df, rt):
                        vals = [row_lbl]
                        for tmpl in s_chunk:
                            m = sub_rt[sub_rt["Template"].astype(str) == tmpl]
                            vals.append(_fmt_sample_cell(m.iloc[0] if not m.empty else None))
                        p_rows.append(vals)
                cols_spec = "(" + ", ".join(["0.85in"] + ["1fr"] * len(s_chunk)) + ")"
                align_spec = "(" + ", ".join(["left"] * (1 + len(s_chunk))) + ")"
                blocks.append(f"== {typst_escape(oset)}{typst_escape(part)}\n" + typst_table(["Target"] + s_chunk, p_rows, columns=cols_spec, align=align_spec, font_size="7.5pt"))
    return "\n".join(blocks)
