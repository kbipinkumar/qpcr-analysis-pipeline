"""Plate QC, replicate statistics, conditional quenching, and n=3 selection."""

import itertools
import logging
import math
import re
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
import pandas as pd

logger = logging.getLogger("qpcr_pipeline")

_QUENCHER_RE = re.compile(r"(?:bhq|quench|iad|eclipse|mgb)", re.IGNORECASE)
_NEG_QUENCHER_RE = re.compile(
    r"(?:\b(?:no|not|without)[-\s]+(?:[a-z0-9-]+\s+){0,3}(?:quench(?:er|ed|ing)?|(?:bhq|iad|eclipse|mgb)\d*)\b"
    r"|\b(?:non[-\s]?|un)(?:quench(?:er|ed|ing)?|(?:bhq|iad|eclipse|mgb)\d*)\b"
    r"|\b(?:quench(?:er|ed|ing)?|(?:bhq|iad|eclipse|mgb)\d*)[-\s]*free\b)",
    re.IGNORECASE,
)
MAX_N3_COMBINATIONS = 5000


def is_quencher_sample(sample_name: str, plate_samples: Optional[List[Dict[str, str]]] = None) -> bool:
    """Return True if sample_name or its description indicates a quencher (excluding negatives)."""
    sname = sample_name or ""
    sname_stripped = sname.strip()
    descs = [
        str(row.get("Description") or "")
        for row in (plate_samples or [])
        if str(row.get("Sample") or "").strip() == sname_stripped
    ]
    if _NEG_QUENCHER_RE.search(sname) or any(_NEG_QUENCHER_RE.search(d) for d in descs):
        return False
    return bool(_QUENCHER_RE.search(sname) or any(_QUENCHER_RE.search(d) for d in descs))


def has_any_quencher(df: pd.DataFrame, plate_samples: Optional[List[Dict[str, str]]] = None) -> bool:
    """Return True if any assigned sample in the run is quencher-labeled."""
    assigned = df[df["Assigned"]]
    return any(is_quencher_sample(str(s), plate_samples) for s in assigned["Sample_Name"].unique())


def usable_mask(df: pd.DataFrame) -> pd.Series:
    """Return boolean mask of assigned, non-null, non-bubble observations."""
    mask = df["Assigned"] & df["Signal"].notna()
    if "QC_Flag" in df.columns:
        mask = mask & (df["QC_Flag"] != "BUBBLE")
    elif "Bubble_Found" in df.columns:
        mask = mask & (~df["Bubble_Found"].fillna(False).astype(bool))
    return mask


def assign_plate_qc(df: pd.DataFrame) -> pd.DataFrame:
    """Assign QC_Flag per row while preserving raw plate setup assignments."""
    out = df.copy()
    flags: List[str] = []
    for _, r in out.iterrows():
        if not bool(r["Assigned"]):
            flags.append("UNASSIGNED")
        elif pd.isna(r["Signal"]):
            flags.append("MISSING_SIGNAL")
        elif bool(r.get("Bubble_Found", False)):
            flags.append("BUBBLE")
        else:
            flags.append("OK")
    out["QC_Flag"] = flags
    return out


def _paired_ttest_p(a: np.ndarray, b: np.ndarray) -> float:
    """Two-sided paired t-test p-value in pure Python/NumPy (no SciPy required)."""
    mask = np.isfinite(a) & np.isfinite(b)
    d = b[mask] - a[mask]
    n = len(d)
    if n < 2:
        return float("nan")
    sd = float(np.std(d, ddof=1))
    if sd == 0.0:
        return 1.0 if float(np.mean(d)) == 0.0 else 0.0
    t_stat = abs(float(np.mean(d))) / (sd / math.sqrt(n))
    df_val = n - 1
    x = df_val / (df_val + t_stat * t_stat)
    return _betainc(df_val / 2.0, 0.5, x)


def _betacf(a: float, b: float, x: float) -> float:
    qab, qap, qam = a + b, a + 1.0, a - 1.0
    c, d = 1.0, 1.0 - qab * x / qap
    if abs(d) < 1e-30:
        d = 1e-30
    d = 1.0 / d
    h = d
    for m in range(1, 200):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d
        if abs(d) < 1e-30:
            d = 1e-30
        c = 1.0 + aa / c
        if abs(c) < 1e-30:
            c = 1e-30
        d = 1.0 / d
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d
        if abs(d) < 1e-30:
            d = 1e-30
        c = 1.0 + aa / c
        if abs(c) < 1e-30:
            c = 1e-30
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < 1e-12:
            break
    return h


def _betainc(a: float, b: float, x: float) -> float:
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    bt = math.exp(math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b) + a * math.log(x) + b * math.log(1.0 - x))
    if x < (a + 1.0) / (a + b + 2.0):
        return bt * _betacf(a, b, x) / a
    return 1.0 - bt * _betacf(b, a, 1.0 - x) / b


def _find_baseline_sample(sub_target: pd.DataFrame) -> Optional[str]:
    """Return explicit 'Oligo' reference sample name if present, else None (never fall back)."""
    for s in dict.fromkeys(sub_target["Sample_Name"]):
        if str(s).strip().lower() == "oligo":
            return str(s)
    return None


def _sample_desc_map(plate_samples: Optional[List[Dict[str, str]]]) -> Dict[str, str]:
    return {
        str(r.get("Sample") or "").strip(): str(r.get("Description") or "").strip()
        for r in (plate_samples or [])
        if str(r.get("Sample") or "").strip() and str(r.get("Description") or "").strip()
    }


def summarize_oligo_fluorescence(
    df_wells: pd.DataFrame,
    *,
    has_quencher: bool,
    plate_samples: Optional[List[Dict[str, str]]] = None,
    only_selected_n3: bool = False,
) -> pd.DataFrame:
    """Compute per-(Read_Index, Dye, Target, Sample_Name) summary statistics and F/F0."""
    desc_map = _sample_desc_map(plate_samples)
    active = df_wells[usable_mask(df_wells)].copy()
    if only_selected_n3 and "Selected_N3" in active.columns:
        active = active[active["Selected_N3"]]
    if active.empty:
        return pd.DataFrame()

    rows: List[Dict[str, Any]] = []
    missing_oligo_targets: set[str] = set()

    for ri in sorted(int(x) for x in active["Read_Index"].unique()):
        sub_r = active[active["Read_Index"] == ri]
        read_lbl = str(sub_r["Read_Label"].iloc[0])
        read_short = str(sub_r["Read_Short"].iloc[0])
        u_temps = sub_r["Temp_C"].dropna().unique()
        read_temp = float(u_temps[0]) if len(u_temps) == 1 else float("nan")

        for dye in list(dict.fromkeys(sub_r["Dye"])):
            sub_d = sub_r[sub_r["Dye"] == dye]
            for target in list(dict.fromkeys(sub_d["Target"])):
                sub_t = sub_d[sub_d["Target"] == target]
                base_sample = _find_baseline_sample(sub_t)
                if base_sample is None:
                    missing_oligo_targets.add(str(target))
                    f0 = float("nan")
                else:
                    f0_vals = sub_t.loc[sub_t["Sample_Name"] == base_sample, "Signal"].dropna()
                    f0 = float(f0_vals.mean()) if len(f0_vals) else float("nan")
                for sample in list(dict.fromkeys(sub_t["Sample_Name"])):
                    sigs = sub_t.loc[sub_t["Sample_Name"] == sample, "Signal"].dropna()
                    n = int(len(sigs))
                    if only_selected_n3 and n < 3:
                        continue
                    mean_v = float(sigs.mean()) if n > 0 else float("nan")
                    sd_v = float(sigs.std(ddof=1)) if n > 1 else float("nan")
                    cv_v = (100.0 * sd_v / mean_v) if (n > 1 and mean_v and not math.isnan(mean_v)) else float("nan")
                    ratio = (mean_v / f0) if (f0 and not math.isnan(f0) and not math.isnan(mean_v)) else float("nan")
                    delta = (mean_v - f0) if (not math.isnan(f0) and not math.isnan(mean_v)) else float("nan")
                    rec: Dict[str, Any] = {
                        "Read_Index": ri,
                        "Read_Label": read_lbl,
                        "Read_Short": read_short,
                        "Temp_C": read_temp,
                        "Dye": dye,
                        "Target": target,
                        "Sample_Name": sample,
                        "Condition": desc_map.get(str(sample), str(sample)),
                        "N": n,
                        "Mean": mean_v,
                        "SD": sd_v,
                        "CV_Pct": cv_v,
                        "Ratio_vs_Oligo": ratio,
                        "Delta_vs_Oligo": delta,
                    }
                    if has_quencher:
                        is_q = is_quencher_sample(str(sample), plate_samples)
                        rec["Quenching_Eff_Pct"] = (
                            (1.0 - mean_v / f0) * 100.0
                            if (is_q and f0 and not math.isnan(f0) and not math.isnan(mean_v))
                            else float("nan")
                        )
                    rows.append(rec)

    if missing_oligo_targets:
        logger.warning(
            "No explicit 'Oligo' baseline sample for target(s) %s; Ratio_vs_Oligo/Delta_vs_Oligo set to NaN.",
            ", ".join(sorted(missing_oligo_targets)),
        )
    return pd.DataFrame(rows)


def select_best_n3(df_wells: pd.DataFrame) -> Tuple[pd.DataFrame, Dict[Tuple[str, str], List[str]], bool]:
    """Select best 3 replicates with complete measurements across all reads minimizing max %CV."""
    out = df_wells.copy()
    active = out[usable_mask(out)]
    if active.empty:
        out["Selected_N3"] = False
        return out, {}, False

    all_reads = sorted(int(r) for r in out["Read_Index"].unique())
    max_n = int(active.groupby(["Read_Index", "Target", "Sample_Name", "Dye"])["Well"].nunique().max())
    if max_n <= 3:
        complete_keys: set[Tuple[str, str, str, str]] = set()
        for (target, sample, dye), grp in active.groupby(["Target", "Sample_Name", "Dye"], sort=False):
            piv = grp.pivot_table(index="Well", columns="Read_Index", values="Signal", aggfunc="first")
            piv = piv.reindex(columns=all_reads)
            for w, row in piv.iterrows():
                if row.notna().all():
                    complete_keys.add((str(target), str(sample), str(dye), str(w)))
        out["Selected_N3"] = [
            bool(
                usable_mask(out).iloc[i]
                and (str(r["Target"]), str(r["Sample_Name"]), str(r["Dye"]), str(r["Well"])) in complete_keys
            )
            for i, (_, r) in enumerate(out.iterrows())
        ]
        return out, {}, False
    selected_map: Dict[Tuple[str, str, str], List[str]] = {}
    selected_wells_set = set()
    truncated_groups: set[Tuple[str, str, str]] = set()
    has_any_complete_n3 = False

    for (target, sample, dye), grp in active.groupby(["Target", "Sample_Name", "Dye"], sort=False):
        piv = grp.pivot_table(index="Well", columns="Read_Index", values="Signal", aggfunc="first")
        piv = piv.reindex(columns=all_reads)
        complete_wells = [str(w) for w, row in piv.iterrows() if row.notna().all()]
        if len(complete_wells) < 3:
            selected_map[(str(target), str(sample), str(dye))] = []
            continue

        mat = piv.loc[complete_wells].to_numpy(dtype=float)
        n_cand = math.comb(len(complete_wells), 3)
        if n_cand > MAX_N3_COMBINATIONS:
            truncated_groups.add((str(target), str(sample), str(dye)))
            logger.warning(
                "Target %s / %s / %s has %d combinations (> %d limit); evaluating first %d triples.",
                target, sample, dye, n_cand, MAX_N3_COMBINATIONS, MAX_N3_COMBINATIONS,
            )

        best_key: Optional[Tuple[float, float]] = None
        best_idx: Tuple[int, int, int] = (0, 1, 2)
        for comb in itertools.islice(itertools.combinations(range(len(complete_wells)), 3), MAX_N3_COMBINATIONS):
            sub_m = mat[list(comb), :]
            means = np.mean(sub_m, axis=0)
            sds = np.std(sub_m, axis=0, ddof=1)
            cvs = np.where(means > 0, 100.0 * sds / means, np.inf)
            key = (float(np.max(cvs)), float(np.max(sds)))
            if best_key is None or key < best_key:
                best_key = key
                best_idx = comb

        chosen = [complete_wells[i] for i in best_idx]
        has_any_complete_n3 = True
        selected_map[(str(target), str(sample), str(dye))] = chosen
        for w in chosen:
            selected_wells_set.add((str(target), str(sample), str(dye), w))

    out["Selected_N3"] = [
        bool(
            r["Assigned"]
            and pd.notna(r["Signal"])
            and (str(r["Target"]), str(r["Sample_Name"]), str(r["Dye"]), str(r["Well"])) in selected_wells_set
        )
        for _, r in out.iterrows()
    ]
    out["N3_Search_Truncated"] = [
        (str(r["Target"]), str(r["Sample_Name"]), str(r["Dye"])) in truncated_groups
        for _, r in out.iterrows()
    ]
    return out, selected_map, has_any_complete_n3


def build_cross_stage_comparison(
    df_wells: pd.DataFrame,
    summary_df: pd.DataFrame,
    *,
    has_quencher: bool,
    plate_samples: Optional[List[Dict[str, str]]] = None,
    reads_meta: Optional[List[Dict[str, Any]]] = None,
) -> pd.DataFrame:
    """Build cross-stage comparison table keyed by Read_Index (preserving same-temp reads and Dye)."""
    if summary_df.empty:
        return pd.DataFrame()
    if reads_meta:
        read_list = sorted(
            [(int(r["read_index"]), str(r.get("short_label") or r.get("label") or f"Read {int(r['read_index']) + 1}")) for r in reads_meta],
            key=lambda x: x[0],
        )
    else:
        reads = df_wells[["Read_Index", "Read_Short"]].drop_duplicates().sort_values("Read_Index")
        read_list = [(int(r["Read_Index"]), str(r["Read_Short"])) for _, r in reads.iterrows()]
    active = df_wells[usable_mask(df_wells)]
    desc_map = _sample_desc_map(plate_samples)

    rows: List[Dict[str, Any]] = []
    for (target, sample, dye), grp in summary_df.groupby(["Target", "Sample_Name", "Dye"], sort=False):
        by_r = {int(r["Read_Index"]): r for _, r in grp.iterrows()}
        rec: Dict[str, Any] = {
            "Target": target,
            "Dye": dye,
            "Sample_Name": sample,
            "Condition": desc_map.get(str(sample), str(sample)),
        }
        means_by_r: Dict[int, float] = {}
        for ri, _rshort in read_list:
            row = by_r.get(ri)
            m_val = float(row["Mean"]) if row is not None and pd.notna(row["Mean"]) else float("nan")
            rat = float(row["Ratio_vs_Oligo"]) if row is not None and pd.notna(row["Ratio_vs_Oligo"]) else float("nan")
            means_by_r[ri] = m_val
            rec[f"r{ri}_Mean"] = m_val
            rec[f"r{ri}_Ratio"] = rat

        if len(read_list) >= 2:
            r0 = read_list[0][0]
            rl = read_list[-1][0]
            m0 = means_by_r[r0]
            ml = means_by_r[rl]
            if len(read_list) >= 3:
                r1 = read_list[1][0]
                m1 = means_by_r[r1]
                rec["Mid_vs_Pre_Pct"] = (
                    (100.0 * m1 / m0)
                    if (not math.isnan(m0) and m0 != 0.0 and not math.isnan(m1))
                    else float("nan")
                )
            rec["Post_vs_Pre_Pct"] = (
                (100.0 * ml / m0)
                if (not math.isnan(m0) and m0 != 0.0 and not math.isnan(ml))
                else float("nan")
            )

            w_sub = active[(active["Target"] == target) & (active["Sample_Name"] == sample) & (active["Dye"] == dye)]
            piv = w_sub.pivot_table(index="Well", columns="Read_Index", values="Signal", aggfunc="first")
            if r0 in piv.columns and rl in piv.columns:
                rec["p_Post_vs_Pre"] = _paired_ttest_p(piv[r0].to_numpy(dtype=float), piv[rl].to_numpy(dtype=float))
            else:
                rec["p_Post_vs_Pre"] = float("nan")

            if has_quencher:
                is_q = is_quencher_sample(str(sample), plate_samples)
                q0 = float(by_r[r0]["Quenching_Eff_Pct"]) if (is_q and r0 in by_r and pd.notna(by_r[r0].get("Quenching_Eff_Pct"))) else float("nan")
                ql = float(by_r[rl]["Quenching_Eff_Pct"]) if (is_q and rl in by_r and pd.notna(by_r[rl].get("Quenching_Eff_Pct"))) else float("nan")
                rec["Pre_Quench_Pct"] = q0
                rec["Post_Quench_Pct"] = ql
                rec["Quench_Gain_pp"] = (ql - q0) if (not math.isnan(q0) and not math.isnan(ql)) else float("nan")
        rows.append(rec)
    return pd.DataFrame(rows)
