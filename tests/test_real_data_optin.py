"""Opt-in structural tests against a local directory of real .eds files.

Skipped unless QPCR_EXAMPLE_DATA_DIR is set to an existing directory containing .eds files.
"""

import json
import os
from pathlib import Path
import shutil

import pandas as pd
import pytest

from qpcr_pipeline import cli
from qpcr_pipeline.eds_parser import parse_eds

_EXAMPLE_DIR_RAW = os.environ.get("QPCR_EXAMPLE_DATA_DIR", "").strip()
_EXAMPLE_DIR = Path(_EXAMPLE_DIR_RAW) if _EXAMPLE_DIR_RAW else None
_EDS_FILES = sorted(_EXAMPLE_DIR.glob("*.eds")) if (_EXAMPLE_DIR and _EXAMPLE_DIR.is_dir()) else []


@pytest.mark.skipif(not _EDS_FILES, reason="QPCR_EXAMPLE_DATA_DIR not set or contains no .eds files")
@pytest.mark.parametrize("eds_src", _EDS_FILES, ids=lambda p: f"eds_{_EDS_FILES.index(p)}")
def test_real_eds_structural(tmp_path, monkeypatch, eds_src):
    local_copy = tmp_path / "sample_run.eds"
    shutil.copy2(eds_src, local_copy)

    meta, wells = parse_eds(local_copy)
    assert isinstance(meta.get("n_cycles"), int) and meta["n_cycles"] > 0
    assert len(wells) > 0

    df = pd.DataFrame(wells)
    assert (df["Amplified"] == (~df["Cq"].isna())).all()

    monkeypatch.setattr("sys.argv", ["qpcr-analyze", str(local_copy), "--stage", "analyze"])
    cli.main()

    prov = json.loads((tmp_path / "sample_run" / "provenance.json").read_text(encoding="utf-8"))
    assert prov["status"] == "complete"
    assert prov["derived"]["n_cycles"] == meta["n_cycles"]
    assert prov["derived"]["delta_cq_bound_basis"] == "n_cycles"
