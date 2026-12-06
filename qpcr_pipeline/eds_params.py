"""Centralised analysis parameters for QuantStudio EDS v1.3.x raw multicomponent parsing."""

from dataclasses import dataclass
from typing import Optional


@dataclass(frozen=True)
class EdsAnalysisParams:
    """Heuristic re-implementation of baseline/threshold analysis for v1.3.x files.

    Constants carried over from commit 70cd665; derivation undocumented;
    not validated against instrument software.
    """

    rox_dye_name: str = "ROX"
    rox_floor: float = 1.0
    baseline_start_idx: int = 2
    baseline_min_end_cycle: int = 12
    baseline_scan_start_cycle: int = 15
    baseline_consec_points: int = 3
    baseline_min_res_sd: float = 0.002
    baseline_step_min_delta: float = 0.012
    baseline_step_sd_mult: float = 4.0
    baseline_end_rise_min: float = 0.12
    baseline_fallback_res_sd: float = 0.005
    threshold_floor: float = 0.04
    threshold_sd_mult: float = 10.0
    min_peak_drn: float = 0.10
    cq_search_back_cycles: int = 3
    melt_smooth_min_points: int = 100
    melt_smooth_window: int = 11
    cq_crosscheck_tolerance: Optional[float] = None


DEFAULT_EDS_PARAMS = EdsAnalysisParams()
