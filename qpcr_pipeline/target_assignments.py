"""Parse Target Assignments / PCR Reaction Setup matrices, derive concentrations, and build pivots."""

import logging
import math
import re
from typing import Any, Callable, Dict, List, Optional, Tuple

import pandas as pd

from qpcr_pipeline.errors import InputError

logger = logging.getLogger("qpcr_pipeline")

_GENERIC_TARGET_RE = re.compile(r"^(?:target|t)\s*(\d+)$", re.IGNORECASE)
_INCOMPLETE_TARGET_RE = re.compile(r"^target$", re.IGNORECASE)
_HEADER_RXN_RE = re.compile(r"\(\s*([µμunm]?l)\s*/\s*([0-9]+(?:\.[0-9]+)?)\s*([µμunm]?l)", re.IGNORECASE)
_HEADER_UNIT_RE = re.compile(r"\(\s*([µμunm]?l)\s*\)", re.IGNORECASE)
_TRAILING_STOCK_RE = re.compile(
    r"^(?P<name>.+?)\s*\(\s*(?P<val>[0-9]+(?:\.[0-9]+)?)\s*(?P<unit>[^)]+?)\s*\)\s*$"
)
_LEADING_STOCK_RE = re.compile(
    r"^(?P<val>[0-9]+(?:\.[0-9]+)?)\s*(?P<unit>X|x|mM|µM|μM|uM|nM|pM|ng/µl|ng/ul|pg/µl|pg/ul|U/µl|U/ul|U/µL)\s+(?P<name>.+?)\s*$"
)
_TOTAL_ROW_RE = re.compile(
    r"^(?:(?:rxn|reaction)\s+)?total(?:\s+(?:rxn|reaction))?(?:\s+vol(?:ume)?\.?)?(?:\s*(?:\([^)]*\)|\[[^\]]*\]))?:?$",
    re.IGNORECASE,
)

_BACKBONE_RE = re.compile(
    r"\b(?:water|h2o|ddh2o|nfw|nuclease[\s-]*free\s+water|template|polymerase|taq|"
    r"premix|master\s*mix|sybr|buffer|dntp|dntps|rox)\b",
    re.IGNORECASE,
)
_ADDITIVE_RE = re.compile(
    r"\b(?:mgcl2|mgso4|mg|dmso|betaine|bsa|kcl|nacl|glycerol|tween|triton|edta)\b",
    re.IGNORECASE,
)
_TEMPLATE_RE = re.compile(r"^template\b", re.IGNORECASE)
_VOL_TO_UL = {"ul": 1.0, "µl": 1.0, "μl": 1.0, "nl": 1e-3, "ml": 1e3}
_VOL_SUM_TOL = 1e-2


def _norm_vol_unit(unit: str) -> str:
    return unit.strip().lower().replace("μ", "µ")


def _fmt_num(val: float) -> str:
    if abs(val - round(val)) < 1e-9:
        return str(int(round(val)))
    return f"{val:.4f}".rstrip("0").rstrip(".")


def _fmt_conc(val: float, unit: str) -> str:
    if unit.lower() == "x":
        return f"{val:.2f}".rstrip("0").rstrip(".") + "X" if abs(val - round(val, 1)) > 1e-9 else f"{val:.1f}X"
    if abs(val) < 0.01:
        return f"{val:.4f}".rstrip("0").rstrip(".") + f" {unit}"
    if abs(val) < 1 and len(f"{val:.3f}".rstrip("0").rstrip(".")) > 4:
        return f"{val:.3f}".rstrip("0").rstrip(".") + f" {unit}"
    return f"{val:.2f} {unit}"


def classify_component(label: str) -> str:
    """Classify a matrix row label as 'backbone', 'additive', or 'oligo' via exclusion lists."""
    base = parse_stock_label(label)["base_name"]
    if _BACKBONE_RE.search(base):
        return "backbone"
    if _ADDITIVE_RE.search(base):
        return "additive"
    return "oligo"


def parse_stock_label(raw_label: str) -> Dict[str, Any]:
    """Extract (base_name, stock_conc, stock_unit) supporting trailing '(5 µM)' and leading '2X' / '25 mM'."""
    text = re.sub(r"\s+", " ", (raw_label or "").strip())
    m_tr = _TRAILING_STOCK_RE.match(text)
    if m_tr:
        unit = m_tr.group("unit").strip()
        if unit.lower() == "x":
            unit = "X"
        return {
            "raw_label": text,
            "base_name": m_tr.group("name").strip(),
            "stock_conc": float(m_tr.group("val")),
            "stock_unit": unit,
        }
    m_ld = _LEADING_STOCK_RE.match(text)
    if m_ld:
        unit = m_ld.group("unit").strip()
        if unit.lower() == "x":
            unit = "X"
        return {
            "raw_label": text,
            "base_name": text,
            "stock_conc": float(m_ld.group("val")),
            "stock_unit": unit,
        }
    return {
        "raw_label": text,
        "base_name": text,
        "stock_conc": None,
        "stock_unit": None,
    }


def parse_target_assignments_table(
    cols: List[str],
    rows: List[List[str]],
    *,
    source_label: str = "Target Assignments",
) -> Optional[Dict[str, Any]]:
    """Parse a transposed Component x Target table into structured metadata, volumes, and final concentrations."""
    if not cols or len(cols) < 2 or not rows:
        return None

    header_0 = (cols[0] or "").strip()
    m_hdr = _HEADER_RXN_RE.search(header_0)
    m_unit = None if m_hdr else _HEADER_UNIT_RE.search(header_0)
    vol_unit = _norm_vol_unit(m_hdr.group(1)) if m_hdr else (_norm_vol_unit(m_unit.group(1)) if m_unit else None)
    rxn_vol = float(m_hdr.group(2)) if m_hdr else None
    rxn_unit = _norm_vol_unit(m_hdr.group(3)) if m_hdr else vol_unit
    warnings: List[str] = []
    infos: List[str] = []
    if vol_unit is None:
        msg = f"{source_label}: volume unit not recorded in header '{header_0}'; leaving vol_unit unset."
        logger.warning(msg)
        warnings.append(msg)

    raw_targets: List[str] = []
    for idx, c in enumerate(cols[1:], start=1):
        t_lbl = (c or "").strip()
        if not t_lbl:
            t_lbl = f"Target {idx}"
            msg = f"{source_label}: blank header in target column {idx}; mapped positionally as '{t_lbl}'."
            logger.warning(msg)
            warnings.append(msg)
        elif _INCOMPLETE_TARGET_RE.match(t_lbl):
            t_lbl = f"Target {idx}"
            msg = f"{source_label}: incomplete header '{c.strip()}' in column {idx} (missing numeral); mapped positionally as '{t_lbl}'."
            logger.warning(msg)
            warnings.append(msg)
        raw_targets.append(t_lbl)

    if not raw_targets:
        return None
    if len(set(raw_targets)) < len(raw_targets):
        seen_t: set[str] = set()
        dups: List[str] = []
        for t_lbl in raw_targets:
            if t_lbl in seen_t and t_lbl not in dups:
                dups.append(t_lbl)
            seen_t.add(t_lbl)
        raise InputError(f"{source_label}: duplicate target column header(s): {', '.join(dups)}.")

    components: List[Dict[str, Any]] = []
    seen_comp_labels: set[str] = set()
    volumes: Dict[str, Dict[str, float]] = {t: {} for t in raw_targets}
    total_row: Optional[Dict[str, float]] = None

    for row in rows:
        if not row:
            continue
        raw_label = (row[0] or "").strip()
        if not raw_label:
            continue
        parsed_vals: Dict[str, float] = {}
        for idx, t in enumerate(raw_targets, start=1):
            cell = (row[idx] if idx < len(row) else "").strip()
            if not cell:
                parsed_vals[t] = 0.0
                continue
            try:
                val = float(cell)
            except ValueError as exc:
                raise InputError(f"{source_label}: non-numeric volume {cell!r} for component '{raw_label}' / '{t}'.") from exc
            if not math.isfinite(val) or val < 0:
                raise InputError(f"{source_label}: volume must be finite and >= 0 (got {val}) for '{raw_label}' / '{t}'.")
            parsed_vals[t] = val

        if _TOTAL_ROW_RE.match(raw_label):
            if total_row is not None:
                raise InputError(f"{source_label}: duplicate Total row '{raw_label}'.")
            total_row = parsed_vals
            continue

        stock_info = parse_stock_label(raw_label)
        norm_comp_label = stock_info["raw_label"]
        if norm_comp_label in seen_comp_labels:
            raise InputError(f"{source_label}: duplicate component row '{norm_comp_label}'.")
        seen_comp_labels.add(norm_comp_label)
        comp_class = classify_component(raw_label)
        is_template = bool(_TEMPLATE_RE.match(stock_info["base_name"]))
        if is_template and stock_info["stock_conc"] is None:
            msg = (
                f"{source_label}: '{raw_label}' has no stock concentration listed; "
                "assuming fixed volume with sample-specific concentration (see '## Templates' / '## Sample Concentrations')."
            )
            infos.append(msg)
        elif comp_class != "backbone" and stock_info["stock_conc"] is None:
            msg = f"{source_label}: stock concentration not recorded for '{raw_label}'; final concentration omitted."
            logger.warning(msg)
            warnings.append(msg)

        comp_rec = {
            **stock_info,
            "class": comp_class,
            "is_template": is_template,
        }
        components.append(comp_rec)
        for t in raw_targets:
            volumes[t][comp_rec["raw_label"]] = parsed_vals[t]

    if not components:
        return None

    # Infer reaction volume from Total row if header didn't specify one
    if rxn_vol is None and total_row is not None:
        pos_totals = sorted({round(v, 6) for v in total_row.values() if v > 0})
        if len(pos_totals) == 1:
            rxn_vol = pos_totals[0]
            if rxn_unit is None:
                rxn_unit = vol_unit

    # Check column sums against Total row and Total row against header reaction volume
    header_scale = (
        _VOL_TO_UL[vol_unit] / _VOL_TO_UL[rxn_unit]
        if (vol_unit and rxn_unit and vol_unit in _VOL_TO_UL and rxn_unit in _VOL_TO_UL)
        else None
    )
    if total_row is not None:
        for t in raw_targets:
            col_sum = sum(volumes[t].values())
            expected = total_row[t]
            if expected > 0 and abs(col_sum - expected) > _VOL_SUM_TOL:
                msg = f"{source_label}: '{t}' component volumes sum to {col_sum:g}, expected Total={expected:g}."
                logger.warning(msg)
                warnings.append(msg)
            if rxn_vol is not None and header_scale is not None and expected > 0:
                scaled_total = expected * header_scale
                if abs(scaled_total - rxn_vol) > _VOL_SUM_TOL:
                    msg = (
                        f"{source_label}: '{t}' Total={expected:g} ({vol_unit}) disagrees with header "
                        f"reaction volume {rxn_vol:g} ({rxn_unit})."
                    )
                    logger.warning(msg)
                    warnings.append(msg)

    # Derive final concentrations where compatible
    final_concs: Dict[str, Dict[str, Optional[float]]] = {t: {} for t in raw_targets}
    final_conc_units: Dict[str, Optional[str]] = {}
    scale = None
    if vol_unit and rxn_unit and vol_unit in _VOL_TO_UL and rxn_unit in _VOL_TO_UL:
        scale = _VOL_TO_UL[vol_unit] / _VOL_TO_UL[rxn_unit]
    if rxn_vol is None:
        msg = f"{source_label}: reaction volume not recorded in header; derived final concentrations omitted."
        logger.warning(msg)
        warnings.append(msg)

    for comp in components:
        lbl = comp["raw_label"]
        s_conc = comp["stock_conc"]
        s_unit = comp["stock_unit"]
        final_conc_units[lbl] = s_unit
        for t in raw_targets:
            v = volumes[t][lbl]
            if v <= 0 or s_conc is None or rxn_vol is None or rxn_vol <= 0 or scale is None:
                final_concs[t][lbl] = None
            else:
                final_concs[t][lbl] = (v * scale / rxn_vol) * s_conc

    rxn_vol_out = (rxn_vol / scale) if (rxn_vol is not None and scale is not None and scale != 1.0) else rxn_vol
    assignments: Dict[str, Any] = {
        "source": source_label,
        "header_label": header_0,
        "vol_unit": vol_unit,
        "rxn_vol": rxn_vol_out,
        "targets": raw_targets,
        "components": components,
        "volumes": volumes,
        "total_row": total_row,
        "final_concs": final_concs,
        "final_conc_units": final_conc_units,
        "warnings": warnings,
        "infos": infos,
    }
    disp_map, set_map, sub_map = build_target_display_names(assignments)
    assignments["display_names"] = disp_map
    assignments["oligo_sets"] = set_map
    assignments["conc_subtitles"] = sub_map
    return assignments


def _short_tag(raw_target: str) -> str:
    m = _GENERIC_TARGET_RE.match(raw_target.strip())
    return f"T{m.group(1)}" if m else raw_target.strip()


def build_target_display_names(
    assignments: Dict[str, Any],
) -> Tuple[Dict[str, str], Dict[str, str], Dict[str, str]]:
    """Build (raw->display_name, raw->oligo_set, raw->conc_subtitle) with full names and Markdown-safe separators."""
    targets: List[str] = assignments["targets"]
    components: List[Dict[str, Any]] = assignments["components"]
    volumes: Dict[str, Dict[str, float]] = assignments["volumes"]
    final_concs: Dict[str, Dict[str, Optional[float]]] = assignments["final_concs"]
    vol_unit: Optional[str] = assignments.get("vol_unit")

    comp_by_label = {c["raw_label"]: c for c in components}
    oligo_labels = [c["raw_label"] for c in components if c["class"] == "oligo"]
    additive_labels = [c["raw_label"] for c in components if c["class"] == "additive"]
    active_key_labels = oligo_labels if oligo_labels else [c["raw_label"] for c in components if c["class"] != "backbone"]

    oligo_sets: Dict[str, str] = {}
    group_members: Dict[str, List[str]] = {}
    for t in targets:
        active_oligos = [comp_by_label[lbl]["base_name"] for lbl in active_key_labels if volumes[t].get(lbl, 0.0) > 0]
        o_set = " + ".join(active_oligos) if active_oligos else t
        oligo_sets[t] = o_set
        group_members.setdefault(o_set, []).append(t)

    raw_display: Dict[str, str] = {}
    display_counts: Dict[str, int] = {}
    conc_subtitles: Dict[str, str] = {}

    for t in targets:
        o_set = oligo_sets[t]
        peers = group_members[o_set]
        # Oligo part: show volume only for oligos that vary across targets in the same Oligo_Set
        oligo_parts: List[str] = []
        for lbl in active_key_labels:
            v = volumes[t].get(lbl, 0.0)
            if v <= 0:
                continue
            bname = comp_by_label[lbl]["base_name"]
            peer_vals = {round(volumes[p].get(lbl, 0.0), 6) for p in peers if volumes[p].get(lbl, 0.0) > 0}
            if len(peer_vals) > 1:
                u_sfx = f" {vol_unit}" if vol_unit else ""
                oligo_parts.append(f"{bname} ({_fmt_num(v)}{u_sfx})")
            else:
                oligo_parts.append(bname)

        add_parts: List[str] = []
        for lbl in additive_labels:
            v = volumes[t].get(lbl, 0.0)
            if v <= 0:
                continue
            bname = comp_by_label[lbl]["base_name"]
            u_sfx = f" {vol_unit}" if vol_unit else ""
            add_parts.append(f"{bname} {_fmt_num(v)}{u_sfx}")

        base_disp = " + ".join(oligo_parts) if oligo_parts else t
        if add_parts:
            base_disp = f"{base_disp}, {', '.join(add_parts)}"
        raw_display[t] = base_disp
        display_counts[base_disp] = display_counts.get(base_disp, 0) + 1

        # Subtitle: oligos + additives only (standard PCR backbone excluded)
        sub_parts: List[str] = []
        for lbl in oligo_labels + additive_labels:
            v = volumes[t].get(lbl, 0.0)
            if v <= 0:
                continue
            c = comp_by_label[lbl]
            fc = final_concs[t].get(lbl)
            if fc is not None and c["stock_unit"]:
                sub_parts.append(f"{c['base_name']} {_fmt_conc(fc, c['stock_unit'])}")
            else:
                sub_parts.append(f"{c['base_name']} (stock n/r)")
        conc_subtitles[t] = f"{t} | Final conc.: " + " | ".join(sub_parts) if sub_parts else t

    final_display: Dict[str, str] = {}
    for t in targets:
        d = raw_display[t]
        if display_counts[d] > 1:
            final_display[t] = f"{d} ({t})"
        else:
            final_display[t] = d

    return final_display, oligo_sets, conc_subtitles


def resolve_assignment_target(raw_name: str, target_map: Dict[str, str]) -> Optional[str]:
    """Resolve an .eds/.rdml target label against matrix target keys (exact, ci/trim, Target N <-> TN)."""
    if not target_map or not raw_name:
        return None
    if raw_name in target_map:
        return raw_name
    norm = raw_name.strip().lower()
    for k in target_map:
        if k.strip().lower() == norm:
            return k
    m_raw = _GENERIC_TARGET_RE.match(raw_name.strip())
    if m_raw:
        raw_num = m_raw.group(1)
        for k in target_map:
            m_key = _GENERIC_TARGET_RE.match(k.strip())
            if m_key and m_key.group(1) == raw_num:
                return k
    return None


def split_recipe_common_and_variable(
    assignments: Dict[str, Any],
) -> Tuple[List[Dict[str, Any]], List[Dict[str, Any]]]:
    """Split matrix into Table A (common identical rows) and Table B (variable rows transposed by target)."""
    targets: List[str] = assignments["targets"]
    components: List[Dict[str, Any]] = assignments["components"]
    volumes: Dict[str, Dict[str, float]] = assignments["volumes"]
    total_row: Optional[Dict[str, float]] = assignments.get("total_row")

    common_rows: List[Dict[str, Any]] = []
    variable_comps: List[Dict[str, Any]] = []
    for c in components:
        lbl = c["raw_label"]
        vals = {round(volumes[t].get(lbl, 0.0), 6) for t in targets}
        if len(vals) == 1 and next(iter(vals)) > 0:
            v = next(iter(vals))
            common_rows.append({
                "component": lbl,
                "volume": v,
                "class": c["class"],
                "is_template": c["is_template"],
            })
        elif any(v > 0 for v in vals):
            variable_comps.append(c)

    variable_rows: List[Dict[str, Any]] = []
    for t in targets:
        oligo_items: List[str] = []
        chem_items: List[str] = []
        water_vol: Optional[float] = None
        for c in variable_comps:
            lbl = c["raw_label"]
            v = volumes[t].get(lbl, 0.0)
            if v <= 0:
                continue
            b_lower = c["base_name"].lower()
            if re.search(r"\b(?:water|h2o|ddh2o|nfw)\b", b_lower):
                water_vol = (water_vol or 0.0) + v
            elif c["class"] == "oligo":
                oligo_items.append(f"{c['base_name']} ({_fmt_num(v)})")
            else:
                chem_items.append(f"{c['base_name']} ({_fmt_num(v)})")
        tot_v = total_row[t] if (total_row and t in total_row) else sum(volumes[t].values())
        variable_rows.append({
            "target": t,
            "active_oligos": ", ".join(oligo_items) if oligo_items else "—",
            "chemistry": ", ".join(chem_items) if chem_items else "—",
            "water": water_vol,
            "total": tot_v,
        })

    return common_rows, variable_rows


def enrich_summary_with_assignments(
    summary_df: pd.DataFrame,
    assignments: Dict[str, Any],
    wells_df: Optional[pd.DataFrame] = None,
) -> pd.DataFrame:
    """Attach Raw_Target, Oligo_Set, component volumes, and derived final concentrations to summary_df."""
    if summary_df.empty:
        return summary_df.copy()
    out = summary_df.copy()
    disp_to_raw = {v: k for k, v in assignments["display_names"].items()}
    oligo_sets = assignments["oligo_sets"]
    volumes = assignments["volumes"]
    final_concs = assignments["final_concs"]
    vol_unit = assignments.get("vol_unit") or "unit n/r"

    raw_targets: List[str] = []
    assignment_keys: List[str] = []
    if wells_df is not None and "Raw_Target" in wells_df.columns and "Oligo_Combination" in wells_df.columns:
        o_to_r = dict(zip(wells_df["Oligo_Combination"].astype(str), wells_df["Raw_Target"].astype(str)))
    else:
        o_to_r = {}

    for o_val in out["Oligo_Combination"].astype(str):
        raw_t = o_to_r.get(o_val) or disp_to_raw.get(o_val) or o_val
        matched = resolve_assignment_target(raw_t, assignments["volumes"])
        raw_targets.append(raw_t)
        assignment_keys.append(matched or raw_t)

    out.insert(0, "Raw_Target", raw_targets)
    out.insert(1, "Assignment_Key", assignment_keys)
    out.insert(2, "Oligo_Set", [oligo_sets.get(ak, rt) for ak, rt in zip(assignment_keys, raw_targets)])

    stock_base_counts: Dict[str, int] = {}
    for comp in assignments["components"]:
        if comp["stock_unit"]:
            stock_base_counts[comp["base_name"]] = stock_base_counts.get(comp["base_name"], 0) + 1

    for comp in assignments["components"]:
        lbl = comp["raw_label"]
        out[f"{lbl} [{vol_unit}]"] = [volumes[ak][lbl] if ak in volumes else None for ak in assignment_keys]
        if comp["stock_unit"]:
            conc_name = lbl if stock_base_counts.get(comp["base_name"], 0) > 1 else comp["base_name"]
            out[f"{conc_name} [final {comp['stock_unit']}]"] = [
                round(final_concs[ak][lbl], 4) if (ak in final_concs and final_concs[ak][lbl] is not None) else None
                for ak in assignment_keys
            ]
    return out


def build_component_pivot_df(enriched_df: pd.DataFrame) -> pd.DataFrame:
    """Pivot enriched summary wide by Template into single-level <Sample>__<Metric> columns (O(N), no Cartesian blowup)."""
    if enriched_df.empty or "Template" not in enriched_df.columns:
        return pd.DataFrame()

    id_cols = [c for c in ("Oligo_Set", "Raw_Target", "Oligo_Combination", "Annealing_Temp_C") if c in enriched_df.columns]
    if "Curve_ID" in enriched_df.columns and enriched_df["Curve_ID"].dropna().nunique() > 1:
        id_cols.append("Curve_ID")
    comp_cols = [c for c in enriched_df.columns if c.endswith("]") and "[" in c]
    index_cols = id_cols + comp_cols

    metric_cols = [
        c for c in (
            "Replicates_Amplified", "Amp_Pct", "Mean_Cq", "SD_Cq",
            "Mean_Tm_C", "SD_Tm_C", "Delta_Cq", "Specificity_Assessment",
        )
        if c in enriched_df.columns
    ]
    if not metric_cols:
        return enriched_df[index_cols].drop_duplicates().reset_index(drop=True)

    samples = list(dict.fromkeys(enriched_df["Template"].astype(str)))
    grouped_rows: Dict[tuple, Dict[str, Any]] = {}
    for _, row in enriched_df.iterrows():
        key = tuple(None if pd.isna(row[c]) else row[c] for c in index_cols)
        if key not in grouped_rows:
            grouped_rows[key] = {c: row[c] for c in index_cols}
        tmpl = str(row["Template"])
        rec = grouped_rows[key]
        for mc in metric_cols:
            col_name = f"{tmpl}__{mc}"
            if col_name not in rec:
                rec[col_name] = row[mc]

    ordered_cols = list(index_cols) + [f"{tmpl}__{mc}" for mc in metric_cols for tmpl in samples]
    out_df = pd.DataFrame(list(grouped_rows.values()))
    for col in ordered_cols:
        if col not in out_df.columns:
            out_df[col] = None
    return out_df[ordered_cols]


_CSV_FORMULA_PREFIXES = ("=", "+", "-", "@")


def sanitize_csv_dataframe(df: pd.DataFrame) -> pd.DataFrame:
    """Prefix text cells starting with spreadsheet formula characters with a single quote."""
    if df.empty:
        return df
    out = df.copy()
    for col in out.columns:
        if pd.api.types.is_string_dtype(out[col]) or out[col].dtype == object:
            def _esc(val: Any) -> Any:
                if not isinstance(val, str) or not val:
                    return val
                if val.startswith(_CSV_FORMULA_PREFIXES):
                    try:
                        float(val)
                        return val
                    except ValueError:
                        return f"'{val}"
                return val
            out[col] = out[col].map(_esc)
    return out


def parse_target_assignments_from_md(
    extract_section_fn: Callable[[str, str], str],
    parse_table_fn: Callable[[str], Tuple[List[str], List[List[str]]]],
    text: str,
) -> Optional[Dict[str, Any]]:
    """Extract and parse Target Assignments (or fallback PCR Reaction Setup matrix) from companion markdown."""
    for pat, label in (
        (r"Target\s+Assignments", "Target Assignments"),
        (r"PCR\s+Reaction\s+Setup", "PCR Reaction Setup"),
    ):
        sec = extract_section_fn(text, pat)
        if not sec.strip():
            continue
        cols, rows = parse_table_fn(sec)
        if len(cols) >= 2 and rows:
            parsed = parse_target_assignments_table(cols, rows, source_label=label)
            if parsed:
                return parsed
    return None
