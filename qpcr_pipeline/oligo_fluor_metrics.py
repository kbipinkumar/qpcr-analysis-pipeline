"""Plate QC, replicate statistics, conditional quenching, and n=3 selection."""

import itertools
import math
import re
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
import pandas as pd

_QUENCHER_RE = re.compile(r"(?:bhq|quench|iad|eclipse|mgb)", re.IGNORECASE)


def is_quencher_sample(sample_name: str, plate_samples: Optional[List[Dict[str, str]]] = None) -> bool:
    """Return True if sample_name or its .md Plate Samples description indicates a quencher."""
    if _QUENCHER_RE.search(sample_name or ""):
        return True
    for row in plate_samples or []:
        s = str(row.get("Sample") or "").strip()
        if s == sample_name and _QUENCHER_RE.search(str(row.get("Description") or "")):
            return True
    return False


def has_any_quencher(df: pd.DataFrame, plate_samples: Optional[List[Dict[str, str]]] = None) -> bool:
    """Return True if any assigned sample in the run is quencher-labeled."""
    assigned = df[df["Assigned"]]
    return any(is_quencher_sample(str(s), plate_samples) for s in assigned["Sample_Name"].unique())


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


def _find_baseline_sample(sub_target: pd.DataFrame) -> str:
    samples = list(dict.fromkeys(sub_target["Sample_Name"]))
    for s in samples:
        if str(s).strip().lower() == "oligo":
            return s
    return samples[0]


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
    """Compute per-(Read, Dye, Target, Sample_Name) summary statistics and F/F0."""
    desc_map = _sample_desc_map(plate_samples)
    active = df_wells[df_wells["Assigned"] & df_wells["Signal"].notna()].copy()
    if only_selected_n3 and "Selected_N3" in active.columns:
        active = active[active["Selected_N3"]]

    rows: List[Dict[str, Any]] = []
    read_keys = (
        active[["Read_Index", "Read_Label", "Read_Short", "Temp_C"]]
        .drop_duplicates()
        .sort_values("Read_Index")
    )
    for _, rk in read_keys.iterrows():
        ri = int(rk["Read_Index"])
        sub_r = active[active["Read_Index"] == ri]
        for dye in list(dict.fromkeys(sub_r["Dye"])):
            sub_d = sub_r[sub_r["Dye"] == dye]
            for target in list(dict.fromkeys(sub_d["Target"])):
                sub_t = sub_d[sub_d["Target"] == target]
                base_sample = _find_baseline_sample(sub_t)
                f0_vals = sub_t.loc[sub_t["Sample_Name"] == base_sample, "Signal"].dropna()
                f0 = float(f0_vals.mean()) if len(f0_vals) else float("nan")
                for sample in list(dict.fromkeys(sub_t["Sample_Name"])):
                    sigs = sub_t.loc[sub_t["Sample_Name"] == sample, "Signal"].dropna()
                    n = int(len(sigs))
                    mean_v = float(sigs.mean()) if n > 0 else float("nan")
                    sd_v = float(sigs.std(ddof=1)) if n > 1 else 0.0
                    cv_v = (100.0 * sd_v / mean_v) if (n > 1 and mean_v and not math.isnan(mean_v)) else float("nan")
                    ratio = (mean_v / f0) if (f0 and not math.isnan(f0) and not math.isnan(mean_v)) else float("nan")
                    delta = (mean_v - f0) if (not math.isnan(f0) and not math.isnan(mean_v)) else float("nan")
                    rec: Dict[str, Any] = {
                        "Read_Index": ri,
                        "Read_Label": rk["Read_Label"],
                        "Read_Short": rk["Read_Short"],
                        "Temp_C": rk["Temp_C"],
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
    return pd.DataFrame(rows)


def select_best_n3(df_wells: pd.DataFrame) -> Tuple[pd.DataFrame, Dict[Tuple[str, str], List[str]], bool]:
    """Select best 3 replicates minimizing max %CV across reads when any condition has n > 3."""
    out = df_wells.copy()
    active = out[out["Assigned"] & out["Signal"].notna()]
    max_n = int(active.groupby(["Read_Index", "Target", "Sample_Name"])["Well"].nunique().max()) if not active.empty else 0
    if max_n <= 3:
        out["Selected_N3"] = out["Assigned"] & out["Signal"].notna()
        return out, {}, False

    selected_map: Dict[Tuple[str, str], List[str]] = {}
    selected_wells_set = set()
    for (target, sample), grp in active.groupby(["Target", "Sample_Name"], sort=False):
        wells = list(dict.fromkeys(grp["Well"]))
        if len(wells) <= 3:
            chosen = wells
        else:
            best_key = None
            chosen = wells[:3]
            for comb in itertools.combinations(wells, 3):
                sub_c = grp[grp["Well"].isin(comb)]
                cvs, sds = [], []
                for _, rg in sub_c.groupby("Read_Index"):
                    vals = rg["Signal"].dropna().to_numpy(dtype=float)
                    if len(vals) == 3 and float(np.mean(vals)) > 0:
                        sd = float(np.std(vals, ddof=1))
                        cvs.append(100.0 * sd / float(np.mean(vals)))
                        sds.append(sd)
                key = (max(cvs) if cvs else float("inf"), max(sds) if sds else float("inf"))
                if best_key is None or key < best_key:
                    best_key = key
                    chosen = list(comb)
        selected_map[(str(target), str(sample))] = chosen
        for w in chosen:
            selected_wells_set.add((str(target), str(sample), w))

    out["Selected_N3"] = [
        bool(r["Assigned"] and pd.notna(r["Signal"]) and (str(r["Target"]), str(r["Sample_Name"]), str(r["Well"])) in selected_wells_set)
        for _, r in out.iterrows()
    ]
    return out, selected_map, True


def build_cross_stage_comparison(
    df_wells: pd.DataFrame,
    summary_df: pd.DataFrame,
    *,
    has_quencher: bool,
    plate_samples: Optional[List[Dict[str, str]]] = None,
) -> pd.DataFrame:
    """Build cross-stage comparison table with F/F0 ratios, % changes, and paired p-values."""
    reads = summary_df[["Read_Index", "Read_Short"]].drop_duplicates().sort_values("Read_Index")
    read_list = [(int(r["Read_Index"]), str(r["Read_Short"])) for _, r in reads.iterrows()]
    active = df_wells[df_wells["Assigned"] & df_wells["Signal"].notna()]
    desc_map = _sample_desc_map(plate_samples)

    rows: List[Dict[str, Any]] = []
    for (target, sample), grp in summary_df.groupby(["Target", "Sample_Name"], sort=False):
        by_r = {int(r["Read_Index"]): r for _, r in grp.iterrows()}
        rec: Dict[str, Any] = {
            "Target": target,
            "Sample_Name": sample,
            "Condition": desc_map.get(str(sample), str(sample)),
        }
        means_by_r: Dict[int, float] = {}
        for ri, rshort in read_list:
            row = by_r.get(ri)
            m_val = float(row["Mean"]) if row is not None and pd.notna(row["Mean"]) else float("nan")
            rat = float(row["Ratio_vs_Oligo"]) if row is not None and pd.notna(row["Ratio_vs_Oligo"]) else float("nan")
            means_by_r[ri] = m_val
            rec[f"{rshort}_Mean"] = m_val
            rec[f"{rshort}_Ratio"] = rat

        if len(read_list) >= 2:
            r0 = read_list[0][0]
            rl = read_list[-1][0]
            if len(read_list) >= 3:
                r1 = read_list[1][0]
                rec["Mid_vs_Pre_Pct"] = (100.0 * means_by_r[r1] / means_by_r[r0]) if (means_by_r[r0] and not math.isnan(means_by_r[r0])) else float("nan")
            rec["Post_vs_Pre_Pct"] = (100.0 * means_by_r[rl] / means_by_r[r0]) if (means_by_r[r0] and not math.isnan(means_by_r[r0])) else float("nan")

            w_sub = active[(active["Target"] == target) & (active["Sample_Name"] == sample)]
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
