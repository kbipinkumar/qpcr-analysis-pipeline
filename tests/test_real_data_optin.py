"""Structural and end-to-end CLI tests for real data (opt-in) and synthetic archives (CI)."""

import json
import os
from pathlib import Path
import shutil
import xml.etree.ElementTree as ET
import zipfile

import numpy as np
import pandas as pd
import pytest

from qpcr_pipeline import cli
from qpcr_pipeline.eds_parser import parse_eds
from qpcr_pipeline.rdml_parser import parse_rdml
from tests.conftest import write_minimal_rdml, write_synthetic_eds_v1_mc, write_synthetic_eds_v2

_EXAMPLE_DIR_RAW = os.environ.get("QPCR_EXAMPLE_DATA_DIR", "").strip()
_EXAMPLE_DIR = Path(_EXAMPLE_DIR_RAW) if _EXAMPLE_DIR_RAW else None
_REAL_FILES = (
    sorted([*(_EXAMPLE_DIR.glob("*.eds")), *(_EXAMPLE_DIR.glob("*.rdml"))])
    if (_EXAMPLE_DIR and _EXAMPLE_DIR.is_dir())
    else []
)


def _run_structural_and_cli_check(run_copy: Path, monkeypatch) -> tuple[dict, list[dict], dict]:
    if run_copy.suffix.lower() == ".eds":
        meta, wells = parse_eds(run_copy)
    else:
        meta, wells = parse_rdml(run_copy)

    assert isinstance(meta.get("n_cycles"), int) and meta["n_cycles"] > 0
    assert len(wells) > 0

    df = pd.DataFrame(wells)
    assert (df["Amplified"] == (~df["Cq"].isna())).all()

    monkeypatch.setattr("sys.argv", ["qpcr-analyze", str(run_copy), "--stage", "all"])
    cli.main()

    out_dir = cli.output_dir_for(run_copy)
    prov = json.loads((out_dir / "provenance.json").read_text(encoding="utf-8"))
    assert prov["status"] == "complete"
    assert prov["derived"]["n_cycles"] == meta["n_cycles"]
    assert prov["derived"]["delta_cq_bound_basis"] == "n_cycles"
    return meta, wells, prov


_SYNTHETIC_CASES = ["synthetic_v1", "synthetic_v2", "synthetic_rdml"]
_PARAMS = _REAL_FILES if _REAL_FILES else _SYNTHETIC_CASES
_IDS = [f"real_{i}" for i in range(len(_REAL_FILES))] if _REAL_FILES else _SYNTHETIC_CASES


@pytest.mark.parametrize("case", _PARAMS, ids=_IDS)
def test_structural_and_cli_shared(tmp_path, monkeypatch, case):
    if isinstance(case, Path):
        run_copy = tmp_path / f"sample_run{case.suffix.lower()}"
        shutil.copy2(case, run_copy)
    elif case == "synthetic_v1":
        run_copy = write_synthetic_eds_v1_mc(tmp_path / "10-01-2026 - SynV1.eds")
    elif case == "synthetic_v2":
        run_copy = write_synthetic_eds_v2(tmp_path / "10-01-2026 - SynV2.eds")
    else:
        run_copy = write_minimal_rdml(tmp_path / "15-01-2026 - SynRDML.rdml")

    _run_structural_and_cli_check(run_copy, monkeypatch)


@pytest.mark.skipif(not _REAL_FILES, reason="QPCR_EXAMPLE_DATA_DIR not set or contains no .eds/.rdml files")
def test_real_data_cross_format_and_metadata(tmp_path, monkeypatch):
    parsed_eds = []
    parsed_rdml = []

    for i, src in enumerate(_REAL_FILES):
        run_copy = tmp_path / f"run_{i}{src.suffix.lower()}"
        shutil.copy2(src, run_copy)
        meta, wells, prov = _run_structural_and_cli_check(run_copy, monkeypatch)
        assert prov["status"] == "complete"

        if run_copy.suffix.lower() == ".eds":
            with zipfile.ZipFile(run_copy) as zf:
                is_v2 = "summary.json" in zf.namelist()
            if is_v2:
                for key in ("lid_temp_c", "sample_volume", "passive_reference", "instrument_serial"):
                    assert meta[key] is not None, f"Expected v2 {key} to be populated"
                assert all(w.get("Task") is not None for w in wells), "Expected v2 Task populated for every well"
                assert all(w.get("Sample_Type") is not None for w in wells), "Expected v2 Sample_Type populated for every well"
            parsed_eds.append((meta, wells))
        else:
            with zipfile.ZipFile(run_copy) as zf:
                xml_name = [n for n in zf.namelist() if n.endswith(".xml")][0]
                root = ET.fromstring(zf.read(xml_name))
            has_grad = root.find(".//{http://www.rdml.org}gradient") is not None
            if has_grad:
                assert meta["_sources"]["annealing_temp_c"] == "assumed"
            parsed_rdml.append((meta, wells))

    # Pair any EDS with an RDML export matching well count, targets, and samples
    for _, e_wells in parsed_eds:
        e_targets = {w["Oligo_Combination"] for w in e_wells}
        e_samples = {w["Template"] for w in e_wells}
        for _, r_wells in parsed_rdml:
            if (
                len(e_wells) == len(r_wells)
                and e_targets == {w["Oligo_Combination"] for w in r_wells}
                and e_samples == {w["Template"] for w in r_wells}
            ):
                e_by_w = {w["Well"]: w["Cq"] for w in e_wells}
                r_by_w = {w["Well"]: w["Cq"] for w in r_wells}
                assert set(e_by_w) == set(r_by_w)
                for well_id in e_by_w:
                    ecq, rcq = e_by_w[well_id], r_by_w[well_id]
                    assert np.isnan(ecq) == np.isnan(rcq)
                    if not np.isnan(ecq):
                        assert np.isclose(ecq, rcq, atol=1e-6)
                assert all(w.get("Sample_Type") is not None for w in r_wells), "Expected RDML export Sample_Type populated"
                e_role_by_w = {w["Well"]: w["Control_Role"] for w in e_wells}
                r_role_by_w = {w["Well"]: w["Control_Role"] for w in r_wells}
                role_mismatches = [
                    f"{wid}:eds={e_role_by_w[wid]}!=rdml={r_role_by_w[wid]}"
                    for wid in sorted(e_role_by_w)
                    if e_role_by_w[wid] != r_role_by_w[wid]
                ]
                assert not role_mismatches, f"Control_Role mismatch between EDS and RDML export: {role_mismatches}"


def test_cli_output_dir_for_eds_and_rdml(tmp_path, monkeypatch):
    eds = write_synthetic_eds_v2(tmp_path / "10-01-2026 - Demo.eds")
    rdml = write_minimal_rdml(tmp_path / "15-01-2026 - Demo.rdml")

    assert cli.output_dir_for(eds) == tmp_path / "10-01-2026 - Demo_eds"
    assert cli.output_dir_for(rdml) == tmp_path / "15-01-2026 - Demo_rdml"

    monkeypatch.setattr("sys.argv", ["qpcr-analyze", str(eds), "--stage", "analyze"])
    cli.main()
    monkeypatch.setattr("sys.argv", ["qpcr-analyze", str(rdml), "--stage", "analyze"])
    cli.main()

    assert (tmp_path / "10-01-2026 - Demo_eds" / "provenance.json").is_file()
    assert (tmp_path / "15-01-2026 - Demo_rdml" / "provenance.json").is_file()
