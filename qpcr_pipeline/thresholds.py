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


DEFAULT_THRESHOLDS = QCThresholds()
