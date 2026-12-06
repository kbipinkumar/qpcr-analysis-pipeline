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


def write_synthetic_eds_v1_mc(
    path: Path,
    *,
    n_rows: int = 16,
    n_cols: int = 24,
    n_cycles: int = 40,
    melt_temps: Optional[List[float]] = None,
    include_tc: bool = True,
    include_sample_temps: bool = True,
    seed: int = 42,
) -> Path:
    """Build a synthetic QuantStudio v1.3.x .eds archive with multicomponentdata.xml."""
    import json

    rng = np.random.default_rng(seed)
    if melt_temps is None:
        melt_temps = list(np.linspace(60.0, 95.0, 36))
    n_melt = len(melt_temps)
    flags = [3] * n_cycles + [4] * n_melt
    n_pts = len(flags)

    cycs = np.arange(1, n_cycles + 1, dtype=float)
    rox_amp = np.full(n_cycles, 1000.0)
    rox_melt = np.full(n_melt, 1000.0)
    rox_all = np.concatenate([rox_amp, rox_melt])

    # Well 0: amplified (flat baseline + sigmoid rise), clear melt peak at 82.0 C
    sig_amp_0 = 1000.0 * (0.20 + 2.5 / (1.0 + np.exp(-(cycs - 22.0) / 1.2)) + rng.normal(0.0, 0.001, n_cycles))
    m_arr = np.array(melt_temps, dtype=float)
    sig_melt_0 = 1000.0 * (2.0 / (1.0 + np.exp((m_arr - 82.0) / 1.0)) + 0.1)

    # Well 1: flat well (no amplification, flat melt)
    sig_amp_1 = 1000.0 * (0.20 + rng.normal(0.0, 0.001, n_cycles))
    sig_melt_1 = np.full(n_melt, 200.0)

    # Well 2: slow-drift well (linear drift, below 0.12 / 0.10 amp threshold)
    sig_amp_2 = 1000.0 * (0.20 + 0.0015 * cycs + rng.normal(0.0, 0.0005, n_cycles))
    sig_melt_2 = np.full(n_melt, 200.0)

    well_signals = {
        0: (rox_all, np.concatenate([sig_amp_0, sig_melt_0])),
        1: (rox_all, np.concatenate([sig_amp_1, sig_melt_1])),
        2: (rox_all, np.concatenate([sig_amp_2, sig_melt_2])),
    }

    exp_xml = (
        '<?xml version="1.0" encoding="UTF-8"?>'
        '<Experiment><Name>CharV1Exp</Name><RunState>COMPLETE</RunState>'
        '<Operator>CharOp</Operator>'
        '<RunStartTime>1700000000000</RunStartTime><RunEndTime>1700003600000</RunEndTime></Experiment>'
    )

    sample_fvs = "".join(
        f'<FeatureValue><Index>{i}</Index><FeatureItem><Sample><Name>Sample{i}</Name></Sample></FeatureItem></FeatureValue>'
        for i in range(3)
    )
    det_fvs = "".join(
        f'<FeatureValue><Index>{i}</Index><FeatureItem><DetectorTaskList><DetectorTask>'
        f'<Detector><Name>TargetA</Name><Reporter>SYBR</Reporter></Detector>'
        f'</DetectorTask></DetectorTaskList></FeatureItem></FeatureValue>'
        for i in range(3)
    )
    plate_xml = (
        f'<?xml version="1.0" encoding="UTF-8"?>'
        f'<Plate><Rows>{n_rows}</Rows><Columns>{n_cols}</Columns>'
        f'<PlateKind><Name>{n_rows}x{n_cols} ({n_rows * n_cols}-well)</Name></PlateKind>'
        f'<FeatureMap><Feature><Id>sample</Id></Feature>{sample_fvs}</FeatureMap>'
        f'<FeatureMap><Feature><Id>detector-task</Id></Feature>{det_fvs}</FeatureMap>'
        f'</Plate>'
    )

    temps_str = ""
    if include_sample_temps:
        one_well_temps = [60.0] * n_cycles + [round(float(t), 4) for t in melt_temps]
        temps_str = " ".join(str(t) for t in (one_well_temps * 3))

    dye_data_xml = "".join(
        f'<DyeData WellIndex="{i}"><DyeList>[ROX, SYBR]</DyeList></DyeData>'
        for i in range(3)
    )
    sig_data_xml = ""
    for i in range(3):
        r_arr, s_arr = well_signals[i]
        sig_data_xml += (
            f'<SignalData WellIndex="{i}">'
            f'<ChannelData>{json.dumps([round(float(x), 6) for x in r_arr])}</ChannelData>'
            f'<ChannelData>{json.dumps([round(float(x), 6) for x in s_arr])}</ChannelData>'
            f'</SignalData>'
        )

    mc_xml = (
        '<?xml version="1.0" encoding="UTF-8"?>'
        '<MulticomponentData>'
        f'<TCStageFlags>{json.dumps(flags)}</TCStageFlags>'
        f'<SampleTemperatures>{temps_str}</SampleTemperatures>'
        f'{dye_data_xml}{sig_data_xml}'
        '</MulticomponentData>'
    )

    tc_xml = (
        '<?xml version="1.0" encoding="UTF-8"?>'
        '<TCProtocol><CoverTemperature>105.0</CoverTemperature>'
        f'<TCStage><StageFlag>3</StageFlag><NumOfRepetitions>{n_cycles}</NumOfRepetitions></TCStage>'
        '<TCStage><StageFlag>4</StageFlag><NumOfRepetitions>1</NumOfRepetitions></TCStage>'
        '</TCProtocol>'
    )

    with zipfile.ZipFile(path, "w") as zf:
        zf.writestr("apldbio/sds/experiment.xml", exp_xml)
        zf.writestr("apldbio/sds/plate_setup.xml", plate_xml)
        zf.writestr("apldbio/sds/multicomponentdata.xml", mc_xml)
        if include_tc:
            zf.writestr("apldbio/sds/tcprotocol.xml", tc_xml)
    return path


def write_synthetic_eds_v2(
    path: Path,
    *,
    block_type: str = "96-well",
    n_cycles: int = 40,
) -> Path:
    """Build a synthetic QuantStudio v2.0.0 JSON .eds archive."""
    # synthetic, structure per documentation, unverified
    import json

    summary = {
        "experimentName": "CharV2Exp",
        "runStatus": "COMPLETE",
        "instrumentType": "QuantStudio 5",
        "blockType": block_type,
    }
    run_sum = {"startTime": "2026-01-10T10:00:00Z", "endTime": "2026-01-10T11:00:00Z"}
    plate = {
        "wells": [
            {"index": 0, "sampleName": "Sample0"},
            {"index": 1, "sampleName": "Sample1"},
        ]
    }
    cycs = np.arange(1, n_cycles + 1, dtype=float)
    drn_amp = [round(float(2.5 / (1.0 + np.exp(-(c - 22.0) / 1.2))), 6) for c in cycs]
    drn_flat = [0.005] * n_cycles
    melt_temps = [75.0, 82.0, 89.0]
    analysis = {
        "wellResults": [
            {
                "wellIndex": 0,
                "reactionResults": [{
                    "targetName": "TargetA",
                    "amplificationResult": {"cq": 22.0, "deltaRn": drn_amp},
                    "meltResult": {
                        "derivativeRnTemperatures": melt_temps,
                        "derivativeRn": [1.0, 30.0, 1.5],
                        "peaks": [{"temperature": 82.0}],
                    },
                }],
            },
            {
                "wellIndex": 1,
                "reactionResults": [{
                    "targetName": "TargetA",
                    "amplificationResult": {"cq": -1.0, "deltaRn": drn_flat},
                    "meltResult": {
                        "derivativeRnTemperatures": melt_temps,
                        "derivativeRn": [0.2, 0.3, 0.1],
                        "peaks": [],
                    },
                }],
            },
        ]
    }
    with zipfile.ZipFile(path, "w") as zf:
        zf.writestr("summary.json", json.dumps(summary))
        zf.writestr("run/run_summary.json", json.dumps(run_sum))
        zf.writestr("setup/plate_setup.json", json.dumps(plate))
        zf.writestr("primary/analysis_result.json", json.dumps(analysis))
    return path
