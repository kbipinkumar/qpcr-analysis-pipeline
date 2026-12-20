"""Centralized QC thresholds and assay constants."""

from dataclasses import dataclass
from typing import Tuple


@dataclass(frozen=True)
class QCThresholds:
    """Immutable threshold configuration for qPCR parsing, QC, and reporting.

    ``undetermined_cq`` is a display value (for ``Cq_Adj`` and plots/slides)
    and a fallback only when a run's ``n_cycles`` cannot be determined.
    """

    undetermined_cq: float = 45.0
    cq_sd_flag: float = 1.0
    cq_cv_flag_pct: float = 5.0
    tm_sd_flag_c: float = 1.5
    dcq_differential: float = 10.0
    melt_window_c: Tuple[float, float] = (70.0, 92.0)
    # Quantitative standard-curve & CLSI EP17-A2 LoB/LoD/LoQ defaults
    ep17_alpha: float = 0.05
    ep17_beta: float = 0.05
    loq_max_cv_pct: float = 25.0
    loq_max_te_log10: float = 0.5
    probit_hit_rate: float = 0.95
    min_standard_levels: int = 3
    min_amplified_blanks: int = 2
    min_amplified_blank_frac: float = 0.05
    ep17_regulatory_min_n: int = 60
    probit_maxiter: int = 200


DEFAULT_THRESHOLDS = QCThresholds()
