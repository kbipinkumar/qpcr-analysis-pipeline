"""Shared synthetic fixtures for qpcr_pipeline tests."""

import zipfile
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd


def make_wells_df(rows: List[Dict]) -> pd.DataFrame:
    """Build a minimal wells DataFrame accepted by build_summary_and_qc."""
    records = []
    for idx, r in enumerate(rows, start=1):
        cq = r.get("Cq", np.nan)
        amp = r.get("Amplified", not pd.isna(cq))
        records.append({
            "Reaction_ID": idx,
            "Well": r.get("Well", f"A{idx}"),
            "Row": r.get("Row", "A"),
            "Column": r.get("Column", idx),
            "Oligo_Combination": r.get("Oligo_Combination", "Oligo1"),
            "Annealing_Temp_C": r.get("Annealing_Temp_C", 60.0),
            "Template": r.get("Template", "SampleA"),
            "Cq": cq,
            "Cq_Adj": r.get("Cq_Adj", 45.0 if pd.isna(cq) else float(cq)),
            "Amplified": bool(amp),
            "Max_RFU": r.get("Max_RFU", 1000.0 if amp else 100.0),
            "End_RFU": r.get("End_RFU", 900.0 if amp else 90.0),
            "Min_RFU": r.get("Min_RFU", 50.0),
            "Tm_C": r.get("Tm_C", 82.0),
            "Melt_Peak_dFdT": r.get("Melt_Peak_dFdT", 250.0 if amp else 5.0),
        })
    return pd.DataFrame(records)


def write_minimal_rdml(
    path: Path,
    wells: Optional[List[Tuple[int, str, str, Optional[float]]]] = None,
    grad_high: float = 65.0,
    grad_low: float = 55.0,
    n_rows: int = 16,
    n_cols: int = 24,
    melt_temps: Tuple[float, ...] = (70.0, 75.0, 80.0, 85.0, 90.0),
) -> Path:
    """Write a minimal valid Bio-Rad-style .rdml zip archive."""
    if wells is None:
        wells = [
            (1, "SampleA", "Oligo1", 22.5),
            (2, "SampleA", "Oligo1", 22.7),
            (3, "SampleB", "Oligo1", None),
        ]

    react_xml_parts = []
    for rid, sample_id, target_id, cq_val in wells:
        cq_tag = f"<cq>{cq_val}</cq>" if cq_val is not None else ""
        adps = "".join(
            f"<adp><cyc>{c}</cyc><fluor>{100.0 + (c * 20.0 if cq_val is not None else 1.0)}</fluor></adp>"
            for c in range(1, 6)
        )
        mdps = "".join(
            f"<mdp><tmp>{t}</tmp><fluor>{1000.0 - 50.0 * max(0, t - 75)}</fluor></mdp>"
            for t in melt_temps
        )
        react_xml_parts.append(
            f'<react id="{rid}">'
            f'<sample id="{sample_id}"/>'
            f'<data><tar id="{target_id}"/>{cq_tag}{adps}{mdps}</data>'
            f'</react>'
        )

    xml_str = (
        '<?xml version="1.0" encoding="UTF-8"?>'
        '<rdml xmlns="http://www.rdml.org" version="1.1">'
        '<dateMade>2026-01-15T10:00:00</dateMade>'
        '<dateUpdated>2026-01-15T11:00:00</dateUpdated>'
        '<experimenter id="Tester"><labName>TestLab</labName></experimenter>'
        '<thermalCyclingConditions id="TestProtocol">'
        '<lidTemperature>105</lidTemperature>'
        f'<step><gradient><highTemperature>{grad_high}</highTemperature><lowTemperature>{grad_low}</lowTemperature><duration>30</duration></gradient></step>'
        '</thermalCyclingConditions>'
        '<experiment id="Exp1">'
        '<run id="Run1">'
        '<instrument>CFX384</instrument>'
        '<dataCollectionSoftware><name>CFX Maestro</name><version>2.3</version></dataCollectionSoftware>'
        '<backgroundDeterminationMethod>Auto</backgroundDeterminationMethod>'
        '<cqDetectionMethod>Single Threshold</cqDetectionMethod>'
        f'<pcrFormat><rows>{n_rows}</rows><columns>{n_cols}</columns></pcrFormat>'
        + "".join(react_xml_parts)
        + '</run></experiment></rdml>'
    )
    with zipfile.ZipFile(path, "w") as zf:
        zf.writestr("rdml_data.xml", xml_str.encode("utf-8"))
    return path
