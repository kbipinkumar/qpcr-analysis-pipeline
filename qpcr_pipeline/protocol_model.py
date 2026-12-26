"""Normalized thermal cycling protocol model across EDS v2, EDS v1, and RDML."""

from dataclasses import dataclass, field
import json
import logging
from pathlib import Path
from typing import List, Optional, Tuple
import xml.etree.ElementTree as ET
import zipfile

import numpy as np

logger = logging.getLogger("qpcr_pipeline")


@dataclass
class ProtocolStep:
    temperature: Optional[float] = None
    duration_s: Optional[float] = None
    ramp_rate: Optional[float] = None
    collects: bool = False
    melt: bool = False
    gradient: Optional[Tuple[float, float]] = None
    temp_change: Optional[float] = None
    melt_end_temp: Optional[float] = None


@dataclass
class ProtocolStage:
    name: str
    repeat: int = 1
    steps: List[ProtocolStep] = field(default_factory=list)


@dataclass
class ProtocolModel:
    lid_temp_c: Optional[str] = None
    stages: List[ProtocolStage] = field(default_factory=list)


def _opt_float(val) -> Optional[float]:
    if val is None or isinstance(val, bool):
        return None
    try:
        num = float(str(val).strip())
        return num if np.isfinite(num) else None
    except ValueError:
        return None


def _extract_v2_protocol(zf: zipfile.ZipFile, names: set[str]) -> ProtocolModel:
    if "setup/run_method.json" not in names:
        return ProtocolModel()
    rm = json.loads(zf.read("setup/run_method.json"))
    lid = str(rm.get("coverTemperature")).strip() if rm.get("coverTemperature") is not None else None
    stages: List[ProtocolStage] = []
    for st in rm.get("stages") or []:
        if not isinstance(st, dict):
            continue
        rep_raw = st.get("repeat")
        rep = int(rep_raw) if isinstance(rep_raw, int) and rep_raw > 0 else 1
        steps: List[ProtocolStep] = []
        has_melt = False
        has_quant = False
        for step in st.get("steps") or []:
            if not isinstance(step, dict):
                continue
            ramp = step.get("ramp") if isinstance(step.get("ramp"), dict) else {}
            hold = step.get("hold") if isinstance(step.get("hold"), dict) else {}
            h_cp = hold.get("collectionProfile") if isinstance(hold.get("collectionProfile"), dict) else {}
            r_cp = ramp.get("collectionProfile") if isinstance(ramp.get("collectionProfile"), dict) else {}
            is_quant = str(h_cp.get("processing") or "").strip().upper() == "QUANT"
            is_melt = str(r_cp.get("collectionMode") or "").strip().upper() == "CONTINUOUS"
            has_quant = has_quant or is_quant
            has_melt = has_melt or is_melt
            steps.append(ProtocolStep(
                temperature=_opt_float(ramp.get("temperature")),
                duration_s=_opt_float(hold.get("duration")),
                ramp_rate=_opt_float(ramp.get("rate")),
                collects=is_quant or is_melt,
                melt=is_melt,
            ))
        stype = str(st.get("type") or "").strip() or ("MELT" if has_melt else ("PCR" if has_quant else "STAGE"))
        stages.append(ProtocolStage(name=stype, repeat=rep, steps=steps))
    return ProtocolModel(lid_temp_c=lid, stages=stages)


def _extract_v1_protocol(zf: zipfile.ZipFile, names: set[str]) -> ProtocolModel:
    if "apldbio/sds/tcprotocol.xml" not in names:
        return ProtocolModel()
    tc = ET.fromstring(zf.read("apldbio/sds/tcprotocol.xml"))
    lid = (tc.findtext("CoverTemperature") or "").strip() or None
    stages: List[ProtocolStage] = []
    for st in tc.findall("TCStage"):
        flag = (st.findtext("StageFlag") or "").strip() or "STAGE"
        reps_raw = (st.findtext("NumOfRepetitions") or "").strip()
        rep = int(reps_raw) if reps_raw.isdigit() and int(reps_raw) > 0 else 1
        steps: List[ProtocolStep] = []
        for sp in st.findall("TCStep"):
            steps.append(ProtocolStep(
                temperature=_opt_float(sp.findtext("Temperature")),
                duration_s=_opt_float(sp.findtext("HoldTime")),
                ramp_rate=_opt_float(sp.findtext("RampRate")),
                collects=(sp.findtext("CollectionFlag") or "").strip() == "1",
                melt=False,
            ))
        stages.append(ProtocolStage(name=flag, repeat=rep, steps=steps))
    return ProtocolModel(lid_temp_c=lid, stages=stages)


def _extract_rdml_protocol(zf: zipfile.ZipFile, names: set[str]) -> ProtocolModel:
    xml_name = [n for n in names if n.endswith(".xml")][0]
    root = ET.fromstring(zf.read(xml_name))
    ns = "{http://www.rdml.org}"
    tccs = root.findall(f"{ns}thermalCyclingConditions")
    if not tccs:
        return ProtocolModel()
    all_runs: List[ET.Element] = [
        run_el
        for exp_el in root.findall(f"{ns}experiment")
        for run_el in exp_el.findall(f"{ns}run")
    ]
    tcc = tccs[0]
    if len(all_runs) == 1:
        ref_el = all_runs[0].find(f"{ns}thermalCyclingConditionsId")
        sole_ref_id = (ref_el.get("id") or "").strip() if ref_el is not None else ""
        if sole_ref_id:
            matched_tcc = next((el for el in tccs if (el.get("id") or "").strip() == sole_ref_id), None)
            if matched_tcc is not None:
                tcc = matched_tcc
            else:
                logger.warning(
                    "RDML sole run references thermalCyclingConditionsId='%s', which is not present in file; "
                    "omitting mismatched protocol.",
                    sole_ref_id,
                )
                return ProtocolModel()
    lid_el = tcc.find(f"{ns}lidTemperature")
    lid = (lid_el.text or "").strip() if lid_el is not None else None
    lid = lid or None

    # Scope <mdp> melt readings to the experiment/runs referencing this thermalCyclingConditions.
    tcc_id = (tcc.get("id") or "").strip()
    scoped_runs: List[ET.Element] = []
    for run_el in all_runs:
        ref_el = run_el.find(f"{ns}thermalCyclingConditionsId")
        ref_id = (ref_el.get("id") or "").strip() if ref_el is not None else ""
        if tcc_id and ref_id == tcc_id:
            scoped_runs.append(run_el)
    ambiguous_melt_scope = False
    if not scoped_runs:
        if len(all_runs) == 1:
            ref_el = all_runs[0].find(f"{ns}thermalCyclingConditionsId")
            sole_ref_id = (ref_el.get("id") or "").strip() if ref_el is not None else ""
            if sole_ref_id and tcc_id and sole_ref_id != tcc_id:
                ambiguous_melt_scope = True
                logger.warning(
                    "RDML sole run references thermalCyclingConditionsId='%s', not '%s'; "
                    "leaving melt_end_temp unset.",
                    sole_ref_id,
                    tcc_id,
                )
            else:
                scoped_runs = all_runs
                logger.warning(
                    "RDML sole run does not reference thermalCyclingConditionsId='%s'; "
                    "inferring association for melt endpoint extraction.",
                    tcc_id or "<unnamed>",
                )
        elif len(all_runs) > 1:
            ambiguous_melt_scope = True

    raw_items: List[Tuple[str, object]] = []
    for idx, st in enumerate(tcc.findall(f"{ns}step"), start=1):
        nr_el = st.find(f"{ns}nr")
        nr = int(nr_el.text.strip()) if (nr_el is not None and (nr_el.text or "").strip().isdigit()) else idx
        loop_el = st.find(f"{ns}loop")
        if loop_el is not None:
            goto_txt = (loop_el.findtext(f"{ns}goto") or "").strip()
            rep_txt = (loop_el.findtext(f"{ns}repeat") or "").strip()
            goto_nr = int(goto_txt) if goto_txt.isdigit() else 1
            rep = int(rep_txt) if rep_txt.isdigit() and int(rep_txt) > 0 else 1
            raw_items.append(("loop", (nr, goto_nr, rep)))
            continue
        grad_el = st.find(f"{ns}gradient")
        if grad_el is not None:
            hi = _opt_float(grad_el.findtext(f"{ns}highTemperature"))
            lo = _opt_float(grad_el.findtext(f"{ns}lowTemperature"))
            dur = _opt_float(grad_el.findtext(f"{ns}duration"))
            step = ProtocolStep(
                duration_s=dur,
                gradient=(lo, hi) if (lo is not None and hi is not None) else None,
            )
            raw_items.append(("step", (nr, step)))
            continue
        t_el = st.find(f"{ns}temperature")
        if t_el is not None:
            measure = (t_el.findtext(f"{ns}measure") or "").strip().lower()
            is_melt = measure == "meltcurve"
            start_t = _opt_float(t_el.findtext(f"{ns}temperature"))
            t_chg = _opt_float(t_el.findtext(f"{ns}temperatureChange"))
            m_end: Optional[float] = None
            if is_melt and start_t is not None:
                if ambiguous_melt_scope:
                    logger.warning(
                        "Multiple RDML runs/experiments found without an unambiguous "
                        "thermalCyclingConditionsId match for '%s'; leaving melt_end_temp unset.",
                        tcc_id or "<unnamed>",
                    )
                else:
                    mdp_temps = [
                        v
                        for run_el in scoped_runs
                        for el in run_el.iter(f"{ns}mdp")
                        if (v := _opt_float(el.findtext(f"{ns}tmp"))) is not None
                    ]
                    if mdp_temps:
                        max_t = max(mdp_temps)
                        if max_t > start_t:
                            m_end = max_t
            step = ProtocolStep(
                temperature=start_t,
                duration_s=_opt_float(t_el.findtext(f"{ns}duration")),
                ramp_rate=_opt_float(t_el.findtext(f"{ns}ramp")),
                collects=measure in ("real time", "meltcurve"),
                melt=is_melt,
                temp_change=t_chg,
                melt_end_temp=m_end,
            )
            raw_items.append(("step", (nr, step)))

    stages: List[ProtocolStage] = []
    pending: List[Tuple[int, ProtocolStep]] = []
    for kind, payload in raw_items:
        if kind == "step":
            pending.append(payload)  # type: ignore[arg-type]
        else:
            _, goto_nr, rep = payload  # type: ignore[misc]
            pre = [s for nr_s, s in pending if nr_s < goto_nr]
            loop_steps = [s for nr_s, s in pending if nr_s >= goto_nr]
            if pre:
                stages.append(ProtocolStage(name="HOLD", repeat=1, steps=pre))
            if loop_steps:
                stages.append(ProtocolStage(name="CYCLING", repeat=rep, steps=loop_steps))
            pending = []
    if pending:
        stages.append(ProtocolStage(name="STAGE", repeat=1, steps=[s for _, s in pending]))
    return ProtocolModel(lid_temp_c=lid, stages=stages)


def extract_protocol_model(run_file: Path) -> ProtocolModel:
    """Extract normalized ProtocolModel from an .eds (v1/v2) or .rdml file."""
    with zipfile.ZipFile(run_file, "r") as zf:
        names = set(zf.namelist())
        if run_file.suffix.lower() == ".rdml":
            return _extract_rdml_protocol(zf, names)
        if "apldbio/sds/experiment.xml" in names:
            return _extract_v1_protocol(zf, names)
        if "summary.json" in names:
            return _extract_v2_protocol(zf, names)
    return ProtocolModel()
