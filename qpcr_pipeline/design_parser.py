"""Parse companion .md design notes and .xlsx setup recipes."""

import logging
import re
import zipfile
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import openpyxl
from openpyxl.utils.exceptions import InvalidFileException

from qpcr_pipeline.errors import InputError

logger = logging.getLogger("qpcr_pipeline")


def parse_run_name(stem: str) -> Tuple[str, str]:
    """Split '<Date> - <Experiment Title>' into (date_str, title_str)."""
    m = re.match(r"^(\d{2}-\d{2}-\d{4})\s*-\s*(.+)$", stem.strip())
    if m:
        return m.group(1).strip(), m.group(2).strip()
    return "", stem.strip()


def _extract_section_body(text: str, heading_pattern: str) -> str:
    """Return markdown lines under a ## or ### heading matching heading_pattern until the next heading."""
    lines = text.splitlines()
    start_re = re.compile(rf"^\s*#{{2,3}}\s+{heading_pattern}\s*$", re.IGNORECASE)
    stop_re = re.compile(r"^\s*#{1,3}\s+\S")
    in_section = False
    collected: List[str] = []
    for ln in lines:
        if not in_section:
            if start_re.match(ln):
                in_section = True
            continue
        if stop_re.match(ln):
            break
        collected.append(ln)
    return "\n".join(collected)


def _parse_md_table(section_text: str) -> Tuple[List[str], List[List[str]]]:
    """Parse the first markdown pipe table found in section_text into (cols, rows)."""
    tbl_lines = [ln.strip() for ln in section_text.splitlines() if ln.strip().startswith("|") and ln.strip().endswith("|")]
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

    mm_sec = _extract_section_body(text, r"PCR\s+Master\s+Mix")
    md_cols, md_rows = _parse_md_table(mm_sec)
    md_vol = ""
    for cells in md_rows:
        if cells and "total" in cells[0].lower() and len(cells) > 1:
            md_vol = cells[1]
    info["md_recipe_cols"] = md_cols
    info["md_recipe_rows"] = md_rows
    info["md_total_vol"] = md_vol

    return info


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

        # --- Identify Total Row and Target Volume ---
        total_row_index = -1
        for r_idx, v in enumerate(raw_rows):
            comp = v[comp_col] if comp_col < len(v) else None
            if isinstance(comp, str) and "total" in comp.lower():
                total_row_index = r_idx
                # The total volume is typically in the next column if it's the component row
                # or in the cell adjacent to the component name if the table structure is consistent.
                # We will rely on the row value at the first numeric column (which should be the volume)
                if candidate_mix_cols:
                    total_vol = raw_rows[r_idx][candidate_mix_cols[0]]
                break
        
        if total_row_index == -1:
            logger.warning("setup recipe omitted: Total row not found in %s", xlsx_path)
            return [], [], ""

        # --- Filter Mix Columns (Requirement 2) ---
        
        # Keep a mix_col if:
        # 1. It has a non-empty header label (from raw_rows[:4])
        # 2. OR it has a valid numeric value on the Total row matching total_vol
        
        def is_valid_mixer(c):
            # Check header condition (first 4 rows)
            header_parts = []
            for r_idx in range(min(4, len(raw_rows))):
                _, v = raw_rows[r_idx]
                if c < len(v) and v[c] is not None and not isinstance(v[c], (int, float)):
                    header_parts.append(str(v[c]).strip())
            
            if header_parts:
                return True

            # Check Total row condition
            total_val = raw_rows[total_row_index][c] if total_row_index < len(raw_rows) and c < len(raw_rows[total_row_index]) else None
            if isinstance(total_val, (int, float)):
                # Check if the numeric value matches the target volume (must be string/float comparison)
                try:
                    return float(total_val) == float(total_vol)
                except (ValueError, TypeError):
                    pass
            return False

        final_mix_cols = [c for c in candidate_mix_cols if is_valid_mixer(c)]
        
        if not final_mix_cols:
            logger.warning("setup recipe omitted: no valid mix columns found in %s", xlsx_path)
            return [], [], ""

        # Build column headers from rows above component list
        headers = ["Component"]
        for idx, c in enumerate(final_mix_cols, start=1):
            parts = []
            for r_idx, v in raw_rows[:4]:
                vals = v[1]
                if c < len(vals) and vals[c] is not None and not isinstance(vals[c], (int, float)):
                    parts.append(str(vals[c]).strip())
            label = "-".join(parts) if parts else f"Mix {idx}"
            headers.append(f"{idx}: {label} (µL)")
        
        # Build recipe rows (Requirement 1 implemented here)
        recipe_rows: List[List[str]] = []
        stop_after_total = False
        for _, v in raw_rows:
            vals = v[1]
            comp = vals[comp_col] if comp_col < len(vals) else None
            if not isinstance(comp, str) or not comp.strip():
                continue
            comp_str = comp.strip()

            # Requirement 1: Stop scanning rows after the first 'Total' row is processed
            if stop_after_total:
                continue
            
            row_vals = [comp_str]
            has_any = False
            for c in final_mix_cols:
                val = vals[c] if c < len(vals) else None
                if isinstance(val, (int, float)):
                    has_any = True
                    row_vals.append(f"{round(float(val), 2):g}")
                else:
                    row_vals.append("—")
            
            if has_any:
                if "total" in comp_str.lower():
                    # If we found the total row, record the volume and set the stop flag
                    stop_after_total = True
                    # Ensure we still capture the total row itself
                    row_vals[0] = "Total" # Ensure component name is clean
                    recipe_rows.append(row_vals)
                else:
                    # Append non-total rows
                    recipe_rows.append(row_vals)

        return headers, recipe_rows, total_vol

        
        return headers, recipe_rows, total_vol

        return headers, recipe_rows, total_vol
    finally:
        wb.close()
