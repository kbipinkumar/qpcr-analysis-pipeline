"""Parse companion .md design notes and .xlsx setup recipes."""

import logging
import math
import re
import zipfile
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import openpyxl
from openpyxl.utils.exceptions import InvalidFileException

from qpcr_pipeline.errors import InputError
from qpcr_pipeline.target_assignments import parse_target_assignments_from_md

logger = logging.getLogger("qpcr_pipeline")


def parse_run_name(stem: str) -> Tuple[str, str]:
    """Split '<Date> - <Experiment Title>' into (date_str, title_str)."""
    m = re.match(r"^(\d{2}-\d{2}-\d{4})\s*-\s*(.+)$", stem.strip())
    if m:
        return m.group(1).strip(), m.group(2).strip()
    return "", stem.strip()


def _extract_section_body(text: str, heading_pattern: str, *, stop_max_level: Optional[int] = None) -> str:
    """Return markdown lines under a ##..#### heading matching heading_pattern until a stopping heading."""
    lines = text.splitlines()
    start_re = re.compile(rf"^\s*(#{{2,4}})\s+{heading_pattern}\s*$", re.IGNORECASE)
    heading_re = re.compile(r"^\s*(#{1,4})\s+\S")
    start_level = 0
    collected: List[str] = []
    for ln in lines:
        if start_level == 0:
            m = start_re.match(ln)
            if m:
                start_level = len(m.group(1))
            continue
        m_stop = heading_re.match(ln)
        limit = stop_max_level if stop_max_level is not None else start_level
        if m_stop and len(m_stop.group(1)) <= limit:
            break
        collected.append(ln)
    return "\n".join(collected)


def _parse_md_table(section_text: str) -> Tuple[List[str], List[List[str]]]:
    """Parse the first contiguous markdown pipe table found in section_text into (cols, rows)."""
    tbl_lines: List[str] = []
    in_table = False
    for ln in section_text.splitlines():
        s = ln.strip()
        if s.startswith("|") and s.endswith("|"):
            tbl_lines.append(s)
            in_table = True
        elif in_table:
            break
    cols: List[str] = []
    rows: List[List[str]] = []
    if len(tbl_lines) < 3:
        return cols, rows
    for ln in tbl_lines:
        cells = [re.sub(r"<[^>]+>", "", c).strip() for c in ln.strip("|").split("|")]
        if all(set(c) <= set("-: ") for c in cells):
            continue
        if not cols:
            cols = cells
        else:
            rows.append(cells)
    return cols, rows


def _parse_target_primer_map(section_text: str) -> Dict[str, str]:
    """Parse Oligos Combinations Tested table into {Target: Primer1-Primer2}, disambiguating collisions."""
    cols, rows = _parse_md_table(section_text)
    if not cols or not rows:
        return {}
    norm_cols = [c.strip().lower() for c in cols]
    try:
        t_idx = norm_cols.index("target")
        p1_idx = norm_cols.index("primer 1")
        p2_idx = norm_cols.index("primer 2")
    except ValueError:
        return {}
    sno_idx = next((i for i, c in enumerate(norm_cols) if c in ("s. no", "s.no", "sno")), None)

    entries: List[Tuple[str, str, Optional[str]]] = []
    combo_counts: Dict[str, int] = {}
    for row in rows:
        if max(t_idx, p1_idx, p2_idx) >= len(row):
            continue
        target = row[t_idx].strip()
        p1 = row[p1_idx].strip()
        p2 = row[p2_idx].strip()
        if not (target and p1 and p2):
            continue
        combo = f"{p1}-{p2}"
        m_num = re.search(r"(\d+)\s*$", target)
        t_num = m_num.group(1) if m_num else None
        if t_num is None and sno_idx is not None and sno_idx < len(row):
            sno_val = row[sno_idx].strip()
            if re.fullmatch(r"\d+", sno_val):
                t_num = sno_val
        entries.append((target, combo, t_num))
        combo_counts[combo] = combo_counts.get(combo, 0) + 1

    mapped: Dict[str, str] = {}
    for target, combo, t_num in entries:
        if combo_counts[combo] > 1:
            suffix = f"T{t_num}" if t_num else target
            mapped[target] = f"{combo} ({suffix})"
        else:
            mapped[target] = combo
    return mapped


_GENERIC_TARGET_RE = re.compile(r"^(?:target|t)\s*(\d+)$", re.IGNORECASE)


def resolve_target_name(raw_name: str, target_primer_map: Dict[str, str]) -> str:
    """Resolve raw target/column name to oligo combination, preserving unique proper names."""
    if not target_primer_map or not raw_name:
        return raw_name
    if raw_name in target_primer_map:
        return target_primer_map[raw_name]
    norm = raw_name.strip().lower()
    for k, v in target_primer_map.items():
        if k.strip().lower() == norm:
            return v
    m_raw = _GENERIC_TARGET_RE.match(raw_name.strip())
    if m_raw:
        raw_num = m_raw.group(1)
        for k, v in target_primer_map.items():
            m_key = _GENERIC_TARGET_RE.match(k.strip())
            if m_key and m_key.group(1) == raw_num:
                return v
    return raw_name


def parse_md_design(md_path: Optional[Path]) -> Dict:
    """Extract operator, objective, temperatures, specificity request, and notes from .md."""
    info: Dict = {
        "operator": "",
        "objective": "",
        "temps_mentioned": [],
        "master_mix": "",
        "template_input": "",
        "request_specificity": False,
        "raw_text": "",
        "md_recipe_cols": [],
        "md_recipe_rows": [],
        "md_total_vol": "",
        "target_primer_map": {},
        "target_assignments": None,
        "fluorescent_oligos": [],
        "complement_oligos": [],
        "plate_samples": [],
        "read_temperatures": [],
        "sample_concentrations": [],
        "sample_colors": {},
    }
    if not md_path or not md_path.exists():
        return info

    text = md_path.read_text(encoding="utf-8", errors="replace")
    info["raw_text"] = text

    m_op = re.search(r"Operator\s*:\s*(.+)", text, re.IGNORECASE)
    if m_op:
        info["operator"] = m_op.group(1).strip()

    m_obj = re.search(r"#\s*Objective\s*\n+[-*]?\s*(.+)", text, re.IGNORECASE)
    if m_obj:
        info["objective"] = m_obj.group(1).strip()

    m_mm = re.search(r"##\s*PCR Master Mix\s*\n+[-*]?\s*(.+)", text, re.IGNORECASE)
    if m_mm:
        info["master_mix"] = re.sub(r"<[^>]+>", "", m_mm.group(1)).strip()

    m_ti = re.search(r"##\s*Templates\s*\(([^)]+)\)", text, re.IGNORECASE)
    if m_ti:
        info["template_input"] = m_ti.group(1).strip()

    temp_sec = _extract_section_body(text, r"Annealing\s+Temperatures?\s+Tested")
    temp_src = temp_sec if temp_sec.strip() else text
    temps = [int(t) for t in re.findall(r"(\d{2})\s*°?\s*C", temp_src)]
    if not temps and temp_sec.strip():
        temps = [int(t) for t in re.findall(r"(\d{2})\s*°?\s*C", text)]
    info["temps_mentioned"] = sorted(set(temps))

    if re.search(r"specificity\s+assessment", text, re.IGNORECASE):
        info["request_specificity"] = True

    oligo_sec = _extract_section_body(text, r"Oligos\s+Combinations\s+Tested")
    info["target_primer_map"] = _parse_target_primer_map(oligo_sec)
    info["target_assignments"] = parse_target_assignments_from_md(_extract_section_body, _parse_md_table, text)
    if info["target_assignments"] and oligo_sec.strip():
        known_oligos = {
            c["base_name"].lower()
            for c in info["target_assignments"]["components"]
            if c["class"] == "oligo"
        }
        for ln in oligo_sec.splitlines():
            m_item = re.match(r"^\s*\d+[.)]\s*([A-Za-z0-9_]+)\s*[-–]\s*([A-Za-z0-9_]+)\s*$", ln)
            if not m_item:
                continue
            for tok in (m_item.group(1), m_item.group(2)):
                if tok.lower() not in known_oligos:
                    msg = f"Oligo naming mismatch: prose lists '{tok}' which is not found in Target Assignments matrix (matrix labels used verbatim)."
                    if msg not in info["target_assignments"]["warnings"]:
                        logger.warning(msg)
                        info["target_assignments"]["warnings"].append(msg)

    mm_sec = _extract_section_body(text, r"PCR\s+Master\s+Mix")
    md_cols, md_rows = _parse_md_table(mm_sec)
    md_vol = ""
    for cells in md_rows:
        if cells and "total" in cells[0].lower() and len(cells) > 1:
            md_vol = cells[1]
    info["md_recipe_cols"] = md_cols
    info["md_recipe_rows"] = md_rows
    info["md_total_vol"] = md_vol

    fo_sec = _extract_section_body(text, r"Fluorescent\s+Oligos")
    if fo_sec.strip():
        _fo_item_re = re.compile(r"^\s*(?:[-*]|\d+[.)])\s+(\S.*?)\s*$")
        info["fluorescent_oligos"] = [
            m.group(1)
            for ln in fo_sec.splitlines()
            if (m := _fo_item_re.match(ln))
        ]

    co_sec = _extract_section_body(text, r"Complement\s+Oligos")
    co_cols, co_rows = _parse_md_table(co_sec)
    if co_cols and co_rows:
        info["complement_oligos"] = [dict(zip(co_cols, r)) for r in co_rows if len(r) == len(co_cols)]

    ps_sec = _extract_section_body(text, r"Plate\s+Samples")
    ps_cols, ps_rows = _parse_md_table(ps_sec)
    if ps_cols and ps_rows:
        info["plate_samples"] = [dict(zip(ps_cols, r)) for r in ps_rows if len(r) == len(ps_cols)]

    rt_sec = _extract_section_body(text, r"(?:Read\s+)?Temperatures")
    if rt_sec.strip():
        parsed_temps: List[float] = []
        for m_t in re.finditer(r"(?<![\w.])([+-]?\d+(?:\.\d+)?)\s*°?\s*C", rt_sec):
            val = float(m_t.group(1))
            parsed_temps.append(int(val) if val.is_integer() else val)
        info["read_temperatures"] = parsed_temps

    sc_sec = _extract_section_body(text, r"Sample\s+Concentrations", stop_max_level=3)
    sc_cols, sc_rows = _parse_md_table(sc_sec)
    if sc_cols and sc_rows:
        entries = _parse_sample_concentrations_table(sc_cols, sc_rows)
        info["sample_concentrations"] = entries
        for e in entries:
            if e.get("color"):
                info["sample_colors"][e["sample"]] = e["color"]

    for m_col in re.finditer(r"^\s*(?:[-*]\s+)?\[([^\]]+)\]\s*-\s*\[Color:\s*([^\]]+)\]\s*$", text, re.IGNORECASE | re.MULTILINE):
        s_name = m_col.group(1).strip()
        hex_col = _normalize_hex_color(m_col.group(2), f"sample '{s_name}'")
        if s_name and hex_col:
            info["sample_colors"][s_name] = hex_col

    return info


def _normalize_hex_color(raw: str, context: str) -> Optional[str]:
    """Validate and normalize #RGB or #RRGGBB hex codes, ignoring empty cells and <placeholder> tokens."""
    val = (raw or "").strip()
    if not val or (val.startswith("<") and val.endswith(">")):
        return None
    m = re.fullmatch(r"#?([0-9a-fA-F]{3}|[0-9a-fA-F]{6})", val)
    if not m:
        raise InputError(f"Invalid hex color {raw!r} for {context}; expected #RRGGBB or #RGB.")
    hx = m.group(1).upper()
    if len(hx) == 3:
        hx = "".join(ch * 2 for ch in hx)
    return f"#{hx}"


def _parse_sample_concentrations_table(cols: List[str], rows: List[List[str]]) -> List[Dict]:
    """Parse '## Sample Concentrations' table into structured concentration/Curve_ID/color records."""
    norm = [c.strip().lower() for c in cols]
    if "sample" not in norm:
        raise InputError("'## Sample Concentrations' table must include a 'Sample' column.")
    s_idx = norm.index("sample")
    t_idx = norm.index("target") if "target" in norm else None
    c_idx = next((i for i, h in enumerate(norm) if h in ("curve_id", "curve id")), None)
    col_idx = next((i for i, h in enumerate(norm) if h in ("color", "colour")), None)
    conc_idx = None
    conc_unit: Optional[str] = None
    for i, h in enumerate(cols):
        m_c = re.match(r"^\s*concentration(?:\s*\(([^)]+)\))?\s*$", h, re.IGNORECASE)
        if m_c:
            conc_idx = i
            conc_unit = (m_c.group(1) or "").strip() or None
            break

    entries: List[Dict] = []
    for r in rows:
        if s_idx >= len(r):
            continue
        sample = r[s_idx].strip()
        if not sample:
            continue
        target = r[t_idx].strip() or None if (t_idx is not None and t_idx < len(r)) else None
        curve_id = r[c_idx].strip() or None if (c_idx is not None and c_idx < len(r)) else None
        color_hex = (
            _normalize_hex_color(r[col_idx], f"sample '{sample}' in '## Sample Concentrations'")
            if (col_idx is not None and col_idx < len(r))
            else None
        )
        conc_val: Optional[float] = None
        if conc_idx is not None and conc_idx < len(r) and r[conc_idx].strip():
            raw_c = r[conc_idx].strip()
            try:
                conc_val = float(raw_c)
            except ValueError as exc:
                raise InputError(f"Invalid concentration {raw_c!r} for sample '{sample}' in '## Sample Concentrations'.") from exc
            if not math.isfinite(conc_val) or conc_val <= 0:
                raise InputError(
                    f"Concentration for sample '{sample}' in '## Sample Concentrations' must be finite and > 0 (got {conc_val})."
                )
        if conc_val is None and curve_id is None and color_hex is None and col_idx is None:
            raise InputError(f"Row for sample '{sample}' in '## Sample Concentrations' must specify Concentration or Curve_ID.")
        entries.append({
            "sample": sample,
            "target": target,
            "concentration": conc_val,
            "unit": conc_unit if conc_val is not None else None,
            "curve_id": curve_id,
            "color": color_hex,
        })
    return entries


def _is_total_row_label(label: object) -> bool:
    """Return True for summary total-volume labels, excluding component names like 'Total RNA input'."""
    if not isinstance(label, str):
        return False
    s = re.sub(r"\s+", " ", label.strip())
    return bool(
        re.fullmatch(
            r"(?:(?:rxn|reaction)\s+)?total(?:\s+(?:rxn|reaction))?(?:\s+vol(?:ume)?\.?)?(?:\s*(?:\([^)]*\)|\[[^\]]*\]))?:?",
            s,
            re.IGNORECASE,
        )
    )


def parse_xlsx_recipe(xlsx_path: Optional[Path]) -> Tuple[List[str], List[List[str]], str]:
    """Extract per-reaction setup recipe from Sheet1 of companion .xlsx."""
    if not xlsx_path or not xlsx_path.exists():
        return [], [], ""

    try:
        wb = openpyxl.load_workbook(xlsx_path, data_only=True)
    except (zipfile.BadZipFile, InvalidFileException, KeyError, OSError) as exc:
        raise InputError(f"Could not read setup workbook '{xlsx_path}': {exc}") from exc

    try:
        ws = wb.worksheets[0]
        raw_rows = []
        for r in range(1, ws.max_row + 1):
            vals = [ws.cell(r, c).value for c in range(1, ws.max_column + 1)]
            if any(v is not None for v in vals):
                raw_rows.append((r, vals))

        # Locate component column (first column with >= 5 non-empty string labels in lower rows)
        comp_col = None
        for c in range(ws.max_column):
            str_count = sum(1 for _, v in raw_rows if c < len(v) and isinstance(v[c], str) and v[c].strip())
            if str_count >= 5:
                comp_col = c
                break

        if comp_col is None:
            logger.warning("setup recipe omitted: could not locate component table in %s", xlsx_path)
            return [], [], ""

        # Locate numeric mix columns to the right of comp_col
        candidate_mix_cols = []
        for c in range(comp_col + 1, ws.max_column):
            num_count = sum(
                1 for _, v in raw_rows
                if c < len(v) and isinstance(v[c], (int, float))
            )
            if num_count >= 3:
                candidate_mix_cols.append(c)

        if not candidate_mix_cols:
            logger.warning("setup recipe omitted: could not locate component table in %s", xlsx_path)
            return [], [], ""

        def _has_non_numeric_header(c: int) -> bool:
            return any(
                c < len(vals) and vals[c] is not None and not isinstance(vals[c], (int, float))
                for _, vals in raw_rows[:4]
            )

        headered_cols = [c for c in candidate_mix_cols if _has_non_numeric_header(c)]
        ref_cols = headered_cols or candidate_mix_cols

        # Identify Total row and target volume from trusted (headered) columns first
        total_row_index = -1
        total_vol_num: Optional[float] = None
        for r_idx, (_, vals) in enumerate(raw_rows):
            comp = vals[comp_col] if comp_col < len(vals) else None
            if _is_total_row_label(comp):
                total_row_index = r_idx
                for c in ref_cols:
                    raw_tv = vals[c] if c < len(vals) else None
                    if isinstance(raw_tv, (int, float)) and not isinstance(raw_tv, bool):
                        total_vol_num = float(raw_tv)
                        break
                break

        def _is_valid_mix_col(c: int) -> bool:
            # Require either a non-numeric header in upper rows or a matching Total volume
            if _has_non_numeric_header(c):
                return True
            if total_row_index != -1 and total_vol_num is not None:
                t_vals = raw_rows[total_row_index][1]
                t_val = t_vals[c] if c < len(t_vals) else None
                if isinstance(t_val, (int, float)) and not isinstance(t_val, bool):
                    return float(t_val) == total_vol_num
            return False

        final_mix_cols = [c for c in candidate_mix_cols if _is_valid_mix_col(c)]
        if not final_mix_cols:
            logger.warning("setup recipe omitted: no valid mix columns found in %s", xlsx_path)
            return [], [], ""

        # Build column headers from rows above component list
        headers = ["Component"]
        for idx, c in enumerate(final_mix_cols, start=1):
            parts = []
            for _, vals in raw_rows[:4]:
                if c < len(vals) and vals[c] is not None and not isinstance(vals[c], (int, float)):
                    s_part = str(vals[c]).strip()
                    if s_part:
                        parts.append(s_part)
            label = "-".join(parts) if parts else f"Mix {idx}"
            headers.append(f"{idx}: {label.strip()} (µL)")

        # Build recipe rows, stopping after the first Total row
        recipe_rows: List[List[str]] = []
        total_vol = ""
        for _, vals in raw_rows:
            comp = vals[comp_col] if comp_col < len(vals) else None
            if not isinstance(comp, str) or not comp.strip():
                continue
            comp_str = comp.strip()
            row_vals = [comp_str]
            has_any = False
            for c in final_mix_cols:
                val = vals[c] if c < len(vals) else None
                if isinstance(val, (int, float)) and not isinstance(val, bool):
                    has_any = True
                    row_vals.append(f"{round(float(val), 2):g}")
                else:
                    row_vals.append("—")
            if has_any:
                recipe_rows.append(row_vals)
                if _is_total_row_label(comp_str):
                    total_vol = row_vals[1]
                    break

        return headers, recipe_rows, total_vol
    finally:
        wb.close()
