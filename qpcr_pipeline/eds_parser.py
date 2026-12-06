"""Entry point wrapper dispatching QuantStudio .eds parsing to v1 or v2 parsers."""

from pathlib import Path
from typing import Dict, List, Optional, Tuple
import zipfile

from qpcr_pipeline.eds_params import DEFAULT_EDS_PARAMS, EdsAnalysisParams
from qpcr_pipeline.eds_v1_heuristic import _compute_well_heuristic_cq, _compute_well_melt
from qpcr_pipeline.eds_v1_parser import _epoch_ms_to_iso, _parse_eds_v1
from qpcr_pipeline.eds_v1_vendor import (
    _parse_float,
    _parse_num_series,
    _parse_v1_analysis_txt,
    _parse_v1_melt_txt,
    _summarize_cq_crosscheck,
)
from qpcr_pipeline.eds_v2_parser import _parse_eds_v2, derive_eds_n_cycles
from qpcr_pipeline.thresholds import DEFAULT_THRESHOLDS, QCThresholds


def parse_eds(
    eds_path: Path,
    default_temp: Optional[float] = None,
    thresholds: Optional[QCThresholds] = None,
    params: Optional[EdsAnalysisParams] = None,
    cq_source: str = "auto",
) -> Tuple[Dict, List[Dict]]:
    """Extract metadata and per-well amplification/melt data from QuantStudio .eds (v1 or v2)."""
    if thresholds is None:
        thresholds = DEFAULT_THRESHOLDS
    if params is None:
        params = DEFAULT_EDS_PARAMS
    with zipfile.ZipFile(eds_path, "r") as zf:
        names = set(zf.namelist())
        if "apldbio/sds/experiment.xml" in names:
            return _parse_eds_v1(
                zf, eds_path, default_temp=default_temp, thresholds=thresholds,
                params=params, cq_source=cq_source,
            )
        if "summary.json" not in names:
            raise ValueError(f"Unsupported .eds version in {eds_path.name}")
        return _parse_eds_v2(
            zf, names, eds_path, default_temp=default_temp, thresholds=thresholds, cq_source=cq_source,
        )


__all__ = [
    "DEFAULT_EDS_PARAMS",
    "EdsAnalysisParams",
    "derive_eds_n_cycles",
    "parse_eds",
    "_compute_well_heuristic_cq",
    "_compute_well_melt",
    "_epoch_ms_to_iso",
    "_parse_eds_v1",
    "_parse_eds_v2",
    "_parse_float",
    "_parse_num_series",
    "_parse_v1_analysis_txt",
    "_parse_v1_melt_txt",
    "_summarize_cq_crosscheck",
]
