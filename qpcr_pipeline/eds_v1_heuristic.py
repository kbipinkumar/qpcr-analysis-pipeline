"""Heuristic baseline, Cq, and melt-peak calculations for QuantStudio v1.3.x multicomponent data."""

from typing import List, Tuple

import numpy as np

from qpcr_pipeline.eds_params import EdsAnalysisParams


def _compute_well_heuristic_cq(
    rep_arr: np.ndarray,
    arrays: List[np.ndarray],
    dyes: List[str],
    amp_mask: np.ndarray,
    params: EdsAnalysisParams,
) -> Tuple[np.ndarray, np.ndarray, float, bool, float]:
    """ROX-normalise, fit adaptive linear baseline, and compute heuristic Cq for one well."""
    rox_i = dyes.index(params.rox_dye_name) if params.rox_dye_name in dyes else None
    rep_amp = rep_arr[amp_mask]
    if rox_i is not None:
        rox_amp = arrays[rox_i][amp_mask]
        rn_amp = rep_amp / np.maximum(rox_amp, params.rox_floor)
        rox_norm, rox_med = True, (float(np.median(rox_amp)) if len(rox_amp) else np.nan)
    else:
        rn_amp = rep_amp.copy()
        rox_norm, rox_med = False, np.nan

    cycs = np.arange(1, len(rn_amp) + 1, dtype=float)
    b_start, n_consec = params.baseline_start_idx, params.baseline_consec_points
    b_end = max(params.baseline_min_end_cycle, len(rn_amp) - 1)
    for k in range(min(params.baseline_scan_start_cycle, len(rn_amp) - (n_consec + 1)), len(rn_amp) - n_consec):
        m_k, b_k = np.polyfit(cycs[b_start:k], rn_amp[b_start:k], 1)
        res_k = rn_amp[b_start:k] - (m_k * cycs[b_start:k] + b_k)
        res_sd_k = max(params.baseline_min_res_sd, float(np.std(res_k, ddof=1)))
        pred_next = m_k * cycs[k:k + n_consec] + b_k
        if np.all(rn_amp[k:k + n_consec] - pred_next > max(params.baseline_step_min_delta, params.baseline_step_sd_mult * res_sd_k)) and (rn_amp[-1] - (m_k * cycs[-1] + b_k) > params.baseline_end_rise_min):
            b_end = k
            break

    m_fit, b_fit = np.polyfit(cycs[b_start:b_end], rn_amp[b_start:b_end], 1)
    drn = rn_amp - (m_fit * cycs + b_fit)
    res_sd = float(np.std(drn[b_start:b_end], ddof=1)) if b_end > b_start + 1 else params.baseline_fallback_res_sd
    thr = max(params.threshold_floor, params.threshold_sd_mult * res_sd)
    cq_heur = np.nan
    if len(drn) and drn[-1] >= thr and float(np.max(drn)) >= params.min_peak_drn:
        search_start = max(b_start, b_end - params.cq_search_back_cycles)
        above = np.where(drn[search_start:] >= thr)[0]
        if len(above):
            i = int(above[0]) + search_start
            if i > 0 and drn[i] > drn[i - 1]:
                cq_heur = float(cycs[i - 1] + (thr - drn[i - 1]) / (drn[i] - drn[i - 1]))

    return cycs, drn, cq_heur, rox_norm, rox_med


def _compute_well_melt(
    rep_arr: np.ndarray,
    temps_all: np.ndarray,
    idx: int,
    n_pts: int,
    melt_mask: np.ndarray,
    mw_lo: float,
    mw_hi: float,
    params: EdsAnalysisParams,
) -> Tuple[np.ndarray, np.ndarray, float, float, bool]:
    """Compute -d(RFU)/dT melt curve and peak Tm for one well."""
    if np.any(melt_mask) and len(temps_all) >= (idx + 1) * n_pts:
        tmps = temps_all[idx * n_pts:(idx + 1) * n_pts][melt_mask]
        m_raw = rep_arr[melt_mask]
        order = np.argsort(tmps)
        tmps, m_raw = tmps[order], m_raw[order]
        if len(m_raw) > params.melt_smooth_min_points:
            win = params.melt_smooth_window
            m_smooth = np.convolve(np.pad(m_raw, win // 2, mode="edge"), np.ones(win) / win, mode="valid")
        else:
            m_smooth = m_raw
        dflt = -np.gradient(m_smooth, tmps) if len(tmps) > 1 else np.zeros_like(tmps)
        mask_melt = (tmps >= mw_lo) & (tmps <= mw_hi)
        sub_t, sub_d = (tmps[mask_melt], dflt[mask_melt]) if np.any(mask_melt) else (tmps, dflt)
        p_i = int(np.argmax(sub_d))
        return tmps, dflt, float(sub_t[p_i]), float(sub_d[p_i]), False

    return np.array([], dtype=float), np.array([], dtype=float), np.nan, np.nan, bool(np.any(melt_mask))
