"""Characterisation tests pinning current EDS v1 and v2 numerical outputs."""

import numpy as np
import pytest

from qpcr_pipeline.eds_parser import parse_eds
from tests.conftest import write_synthetic_eds_v1_mc, write_synthetic_eds_v2


def test_eds_v1_characterisation(tmp_path):
    eds = write_synthetic_eds_v1_mc(tmp_path / "10-01-2026 - Char V1.eds")
    meta, wells = parse_eds(eds)

    assert meta["n_cycles"] == 40
    assert len(wells) == 3

    # Well A1: amplified sigmoid + clear melt peak at 82.0 C
    w0 = wells[0]
    assert w0["Well"] == "A1"
    assert w0["Amplified"] is True
    assert w0["Cq"] == pytest.approx(17.206252, abs=1e-6)
    assert w0["Max_RFU"] == pytest.approx(2.481788, abs=1e-6)
    assert w0["End_RFU"] == pytest.approx(2.474618, abs=1e-6)
    assert w0["Min_RFU"] == pytest.approx(-0.003404, abs=1e-6)
    assert w0["ROX_Median"] == pytest.approx(1000.0, abs=1e-6)
    assert w0["Tm_C"] == pytest.approx(82.0, abs=1e-6)
    assert w0["Melt_Peak_dFdT"] == pytest.approx(462.117157, abs=1e-6)

    # Well A2: flat well
    w1 = wells[1]
    assert w1["Well"] == "A2"
    assert w1["Amplified"] is False
    assert np.isnan(w1["Cq"])
    assert w1["Max_RFU"] == pytest.approx(0.001497, abs=1e-6)
    assert w1["End_RFU"] == pytest.approx(-0.000233, abs=1e-6)
    assert w1["Min_RFU"] == pytest.approx(-0.001671, abs=1e-6)
    assert w1["ROX_Median"] == pytest.approx(1000.0, abs=1e-6)
    assert w1["Tm_C"] == pytest.approx(70.0, abs=1e-6)
    assert w1["Melt_Peak_dFdT"] == pytest.approx(0.0, abs=1e-6)

    # Well A3: slow-drift well
    w2 = wells[2]
    assert w2["Well"] == "A3"
    assert w2["Amplified"] is False
    assert np.isnan(w2["Cq"])
    assert w2["Max_RFU"] == pytest.approx(0.000851, abs=1e-6)
    assert w2["End_RFU"] == pytest.approx(-0.000074, abs=1e-6)
    assert w2["Min_RFU"] == pytest.approx(-0.000779, abs=1e-6)
    assert w2["ROX_Median"] == pytest.approx(1000.0, abs=1e-6)
    assert w2["Tm_C"] == pytest.approx(70.0, abs=1e-6)
    assert w2["Melt_Peak_dFdT"] == pytest.approx(0.0, abs=1e-6)


def test_eds_v2_characterisation(tmp_path):
    eds = write_synthetic_eds_v2(tmp_path / "10-01-2026 - Char V2.eds")
    _, wells = parse_eds(eds)

    assert len(wells) == 2

    w0 = wells[0]
    assert w0["Well"] == "A1"
    assert w0["Amplified"] is True
    assert w0["Cq"] == pytest.approx(22.0, abs=1e-6)
    assert w0["Max_RFU"] == pytest.approx(2.499999, abs=1e-6)
    assert w0["End_RFU"] == pytest.approx(2.499999, abs=1e-6)
    assert w0["Min_RFU"] == pytest.approx(0.0, abs=1e-6)
    assert w0["Tm_C"] == pytest.approx(82.0, abs=1e-6)
    assert w0["Melt_Peak_dFdT"] == pytest.approx(30.0, abs=1e-6)

    w1 = wells[1]
    assert w1["Well"] == "A2"
    assert w1["Amplified"] is False
    assert np.isnan(w1["Cq"])
    assert w1["Max_RFU"] == pytest.approx(0.005, abs=1e-6)
    assert w1["End_RFU"] == pytest.approx(0.005, abs=1e-6)
    assert w1["Min_RFU"] == pytest.approx(0.005, abs=1e-6)
    assert w1["Tm_C"] == pytest.approx(82.0, abs=1e-6)
    assert w1["Melt_Peak_dFdT"] == pytest.approx(0.3, abs=1e-6)
