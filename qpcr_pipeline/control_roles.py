"""Control role mapping and CLI override helpers for qPCR wells."""

import logging
from typing import Any, Dict, List, Optional, Set, Tuple

logger = logging.getLogger("qpcr_pipeline")

ROLE_NTC = "ntc"
ROLE_STANDARD = "standard"
NTC_LABEL = "NTC"


def is_ntc_raw_series(series: Any) -> Any:
    """Return boolean mask for raw Task/Sample_Type values equal to NTC (case-insensitive)."""
    return series.fillna("").astype(str).str.upper() == NTC_LABEL


_EDS_TASK_MAP = {
    "NTC": "ntc",
    "POSITIVE_CONTROL": "positive",
    "STANDARD": ROLE_STANDARD,
}

_RDML_TYPE_MAP = {
    "ntc": "ntc",
    "pos": "positive",
    "unkn": "sample",
    "std": ROLE_STANDARD,
}


def deprecated_vendor_task(task: Optional[str], sample_type: Optional[str]) -> Optional[str]:
    """Return deprecated Vendor_Task alias (`Task` if not None, else `Sample_Type`)."""
    return task if task is not None else sample_type


def _map_single(raw: str, is_rdml: bool) -> Tuple[str, bool]:
    if is_rdml:
        low = raw.lower()
        if low in _RDML_TYPE_MAP:
            return _RDML_TYPE_MAP[low], True
        return "sample", False
    up = raw.upper()
    if up in _EDS_TASK_MAP:
        return _EDS_TASK_MAP[up], True
    return "sample", False


def map_control_role(
    task: Optional[str],
    sample_type: Optional[str] = None,
    *,
    is_rdml: bool = False,
    unmapped_task_out: Optional[Set[str]] = None,
    unmapped_sample_type_out: Optional[Set[str]] = None,
    conflict_out: Optional[List[str]] = None,
    well_id: Optional[str] = None,
) -> Tuple[str, str, str]:
    """Map raw Task and Sample_Type to (Control_Role, Control_Role_Source, Control_Role_Basis)."""
    task_s = (task or "").strip() or None
    stype_s = (sample_type or "").strip() or None

    t_role: Optional[str] = None
    s_role: Optional[str] = None

    if task_s is not None:
        t_role, t_mapped = _map_single(task_s, is_rdml)
        if not t_mapped and unmapped_task_out is not None:
            unmapped_task_out.add(task_s)

    if stype_s is not None:
        s_role, s_mapped = _map_single(stype_s, is_rdml)
        if not s_mapped and unmapped_sample_type_out is not None:
            unmapped_sample_type_out.add(stype_s)

    if task_s is not None and t_role is not None:
        if (
            stype_s is not None
            and s_role is not None
            and t_role != s_role
            and t_role != "sample"
            and s_role != "sample"
            and conflict_out is not None
        ):
            conflict_out.append(f"{well_id or '?'} (Task={task_s!r}->{t_role}, Sample_Type={stype_s!r}->{s_role})")
        return t_role, "file", "task"

    if stype_s is not None and s_role is not None:
        return s_role, "file", "sample_type"

    return "unknown", "none", "none"


def log_role_diagnostics(
    unmapped_task: Set[str],
    unmapped_sample_type: Set[str],
    conflicts: List[str],
    warnings_out: Optional[List[str]] = None,
) -> None:
    """Emit aggregated INFO for unmapped raw values and WARNING for role conflicts."""
    if unmapped_task:
        logger.info("Unmapped Task values mapped to 'sample': %s", ", ".join(sorted(unmapped_task)))
    if unmapped_sample_type:
        logger.info("Unmapped Sample_Type values mapped to 'sample': %s", ", ".join(sorted(unmapped_sample_type)))
    if conflicts:
        msg = f"Task and Sample_Type map to different non-sample roles; Task wins: {', '.join(conflicts)}"
        logger.warning(msg)
        if warnings_out is not None:
            warnings_out.append(msg)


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
            w["Control_Role_Basis"] = "cli"

    if conflicts:
        msg = f"CLI control role override conflicts with file role: {', '.join(conflicts)}"
        logger.warning(msg)
        if warnings_out is not None:
            warnings_out.append(msg)
