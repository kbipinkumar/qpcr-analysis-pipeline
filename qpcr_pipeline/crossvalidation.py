"""Cross-validate EDS well results against an explicit RDML export (--crossvalidate)."""

from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
import pandas as pd

from qpcr_pipeline.errors import InputError
from qpcr_pipeline.provenance import sha256_file
from qpcr_pipeline.rdml_parser import parse_rdml


def crossvalidate_eds_with_rdml(
    eds_meta: Dict[str, Any],
    eds_wells: List[Dict],
    rdml_path: Path,
    *,
    tol: Optional[float] = None,
) -> Tuple[pd.DataFrame, Dict[str, Any]]:
    """Compare EDS wells against an explicit RDML file by well label."""
    if not rdml_path.is_file():
        raise InputError(f"Cross-validation RDML file not found: {rdml_path}")
    if tol is not None and tol < 0:
        raise InputError(f"Invalid --crossval-tol {tol!r}; expected >= 0.")

    rdml_meta, rdml_wells = parse_rdml(rdml_path)
    eds_by_well = {w["Well"]: w for w in eds_wells}
    rdml_by_well = {w["Well"]: w for w in rdml_wells}
    all_wells = sorted(set(eds_by_well) | set(rdml_by_well))

    eds_only: List[str] = []
    rdml_only: List[str] = []
    label_mismatches: List[str] = []
    discordant: List[str] = []
    dcq_abs: List[float] = []
    dtm_abs: List[float] = []
    rows: List[Dict[str, Any]] = []

    for wid in all_wells:
        ew = eds_by_well.get(wid)
        rw = rdml_by_well.get(wid)
        if ew is None:
            rdml_only.append(wid)
            rows.append({
                "Well": wid, "Presence": "rdml_only",
                "EDS_Sample": None, "RDML_Sample": rw["Template"],
                "EDS_Target": None, "RDML_Target": rw["Oligo_Combination"],
                "Label_Match": False,
                "EDS_Cq": np.nan, "RDML_Cq": rw["Cq"], "Delta_Cq": np.nan,
                "Discordant": False,
                "EDS_Tm_C": np.nan, "RDML_Tm_C": rw["Tm_C"], "Delta_Tm_C": np.nan,
            })
            continue
        if rw is None:
            eds_only.append(wid)
            rows.append({
                "Well": wid, "Presence": "eds_only",
                "EDS_Sample": ew["Template"], "RDML_Sample": None,
                "EDS_Target": ew.get("Raw_Target") or ew["Oligo_Combination"], "RDML_Target": None,
                "Label_Match": False,
                "EDS_Cq": ew["Cq"], "RDML_Cq": np.nan, "Delta_Cq": np.nan,
                "Discordant": False,
                "EDS_Tm_C": ew["Tm_C"], "RDML_Tm_C": np.nan, "Delta_Tm_C": np.nan,
            })
            continue

        eds_target = ew.get("Raw_Target") or ew["Oligo_Combination"]
        lbl_ok = (
            str(ew["Template"]).strip() == str(rw["Template"]).strip()
            and str(eds_target).strip() == str(rw["Oligo_Combination"]).strip()
        )
        if not lbl_ok:
            label_mismatches.append(wid)

        ecq, rcq = ew["Cq"], rw["Cq"]
        e_ok, r_ok = not pd.isna(ecq), not pd.isna(rcq)
        is_disc = e_ok != r_ok
        if is_disc:
            discordant.append(wid)

        dcq = float(ecq) - float(rcq) if (e_ok and r_ok) else np.nan
        if e_ok and r_ok:
            dcq_abs.append(abs(dcq))

        etm, rtm = ew["Tm_C"], rw["Tm_C"]
        dtm = float(etm) - float(rtm) if (e_ok and r_ok and not pd.isna(etm) and not pd.isna(rtm)) else np.nan
        if not pd.isna(dtm):
            dtm_abs.append(abs(dtm))

        rows.append({
            "Well": wid, "Presence": "both",
            "EDS_Sample": ew["Template"], "RDML_Sample": rw["Template"],
            "EDS_Target": eds_target, "RDML_Target": rw["Oligo_Combination"],
            "Label_Match": lbl_ok,
            "EDS_Cq": ecq, "RDML_Cq": rcq, "Delta_Cq": dcq,
            "Discordant": is_disc,
            "EDS_Tm_C": etm, "RDML_Tm_C": rtm, "Delta_Tm_C": dtm,
        })

    max_dcq = float(max(dcq_abs)) if dcq_abs else None
    mean_dcq = float(np.mean(dcq_abs)) if dcq_abs else None
    med_dtm = float(np.median(dtm_abs)) if dtm_abs else None
    max_dtm = float(max(dtm_abs)) if dtm_abs else None

    if tol is None:
        verdict = "report only"
    else:
        ok = (
            len(eds_wells) == len(rdml_wells)
            and not eds_only
            and not rdml_only
            and not label_mismatches
            and not discordant
            and (max_dcq is None or max_dcq <= tol)
        )
        verdict = "PASS" if ok else "FAIL"

    summary = {
        "rdml_path": str(rdml_path),
        "rdml_sha256": sha256_file(rdml_path),
        "eds_reactions": len(eds_wells),
        "rdml_reactions": len(rdml_wells),
        "eds_only_wells": eds_only,
        "rdml_only_wells": rdml_only,
        "label_mismatch_wells": label_mismatches,
        "discordant_wells": discordant,
        "both_cq_count": len(dcq_abs),
        "max_abs_dcq": max_dcq,
        "mean_abs_dcq": mean_dcq,
        "eds_n_cycles": eds_meta.get("n_cycles"),
        "rdml_n_cycles": rdml_meta.get("n_cycles"),
        "median_abs_dtm": med_dtm,
        "max_abs_dtm": max_dtm,
        "tolerance": tol,
        "verdict": verdict,
    }
    return pd.DataFrame(rows), summary
