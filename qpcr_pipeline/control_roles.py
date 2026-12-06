"""Control role mapping and CLI override helpers for qPCR wells."""

import logging
from typing import Dict, List, Optional, Set, Tuple

logger = logging.getLogger("qpcr_pipeline")

_EDS_TASK_MAP = {
    "NTC": "ntc",
    "POSITIVE_CONTROL": "positive",
}

_RDML_TYPE_MAP = {
    "ntc": "ntc",
    "pos": "positive",
    "unkn": "sample",
}


def map_control_role(
    raw_task: Optional[str],
    *,
    is_rdml: bool = False,
    unmapped_out: Optional[Set[str]] = None,
) -> Tuple[str, str, Optional[str]]:
    """Map a raw file task/type string to (Control_Role, Control_Role_Source, Vendor_Task)."""
    raw = (raw_task or "").strip()
    if not raw:
        return "unknown", "none", None

    if is_rdml:
        low = raw.lower()
        if low in _RDML_TYPE_MAP:
            return _RDML_TYPE_MAP[low], "file", raw
        if unmapped_out is not None:
            unmapped_out.add(raw)
        return "sample", "file", raw

    up = raw.upper()
    if up in _EDS_TASK_MAP:
        return _EDS_TASK_MAP[up], "file", raw
    return "sample", "file", raw


def apply_cli_control_overrides(
    wells: List[Dict],
    ntc_samples: Optional[List[str]] = None,
    pc_samples: Optional[List[str]] = None,
    warnings_out: Optional[List[str]] = None,
) -> None:
    """Apply --ntc-sample and --pc-sample overrides in place, logging one WARNING on conflict."""
    ntc_set = {s.strip() for s in (ntc_samples or []) if s and s.strip()}
    pc_set = {s.strip() for s in (pc_samples or []) if s and s.strip()}
    both = ntc_set & pc_set
    if both:
        msg = f"Sample(s) {sorted(both)} passed to both --ntc-sample and --pc-sample; --pc-sample takes precedence."
        logger.warning(msg)
        if warnings_out is not None:
            warnings_out.append(msg)

    conflicts: List[str] = []
    for w in wells:
        tmpl = str(w.get("Template") or "").strip()
        new_role: Optional[str] = None
        if tmpl in pc_set:
            new_role = "positive"
        elif tmpl in ntc_set:
            new_role = "ntc"

        if new_role is not None:
            prev_src = w.get("Control_Role_Source")
            prev_role = w.get("Control_Role")
            if prev_src == "file" and prev_role != new_role:
                conflicts.append(f"{w.get('Well', '?')} ({tmpl}: file={prev_role} -> cli={new_role})")
            w["Control_Role"] = new_role
            w["Control_Role_Source"] = "cli"

    if conflicts:
        msg = f"CLI control role override conflicts with file role: {', '.join(conflicts)}"
        logger.warning(msg)
        if warnings_out is not None:
            warnings_out.append(msg)
