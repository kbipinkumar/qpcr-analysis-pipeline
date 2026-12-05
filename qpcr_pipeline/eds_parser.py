"""Parse Applied Biosystems QuantStudio .eds archives (Spec v2.0.0 JSON & v1.3.2 XML)."""

import json
import xml.etree.ElementTree as ET
import zipfile
from datetime import datetime, timezone
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np


def _epoch_ms_to_iso(ms_str: str) -> str:
    try:
        ms = int(ms_str)
        return datetime.fromtimestamp(ms / 1000.0, tz=timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    except Exception:
        return ms_str


def _parse_eds_v1(zf: zipfile.ZipFile, eds_path: Path, default_temp: float = 62.0, thresholds=None) -> Tuple[Dict, List[Dict]]:
    """Parse QuantStudio / SDS v1.3.2 .eds (apldbio/sds/*.xml)."""
    names = set(zf.namelist())
    exp_xml = ET.fromstring(zf.read("apldbio/sds/experiment.xml"))
    ps_xml = ET.fromstring(zf.read("apldbio/sds/plate_setup.xml"))
    mc_xml = ET.fromstring(zf.read("apldbio/sds/multicomponentdata.xml"))

    n_rows = int(ps_xml.findtext("Rows", "16"))
    n_cols = int(ps_xml.findtext("Columns", "24"))
    plate_kind = ps_xml.findtext("PlateKind/Name") or f"{n_rows}x{n_cols} ({n_rows * n_cols}-well)"

    lid_temp = "105"
    tc_summary = ""
    if "apldbio/sds/tcprotocol.xml" in names:
        tc_xml = ET.fromstring(zf.read("apldbio/sds/tcprotocol.xml"))
        lid_temp = tc_xml.findtext("CoverTemperature", "105")
        stages = []
        for st in tc_xml.findall("TCStage"):
            stages.append(f"{st.findtext('StageFlag')} x{st.findtext('NumOfRepetitions')}")
        tc_summary = " | ".join(stages)

    meta = {
        "source_type": "eds_v1",
        "experiment_id": exp_xml.findtext("Name") or eds_path.stem,
        "run_id": exp_xml.findtext("RunState") or "COMPLETE",
        "experimenter_id": exp_xml.findtext("Operator") or "",
        "instrument": "Applied Biosystems QuantStudio 5 (EDS v1.3.2)",
        "date_made": _epoch_ms_to_iso(exp_xml.findtext("RunStartTime", "")),
        "date_updated": _epoch_ms_to_iso(exp_xml.findtext("RunEndTime", "")),
        "plate_format": plate_kind,
        "software": "QuantStudio v1.x / Appletini (Raw Multicomponent)",
        "bg_method": "ROX-Normalized Baseline Subtraction (cycles 3–12)",
        "cq_method": "Threshold Crossing (max(0.05, 10*SD_baseline))",
        "thermal_protocol": tc_summary or eds_path.name,
        "lid_temp_c": lid_temp,
        "row_temp_map": {},
        "n_cycles": int(np.sum(np.array(json.loads(mc_xml.findtext("TCStageFlags", "[]")), dtype=int) == 3)),
    }

    samples: Dict[int, str] = {}
    targets: Dict[int, str] = {}
    reporters: Dict[int, str] = {}
    for fm in ps_xml.findall("FeatureMap"):
        fid = fm.findtext("Feature/Id")
        for fv in fm.findall("FeatureValue"):
            idx = int(fv.findtext("Index"))
            if fid == "sample":
                samples[idx] = fv.findtext("FeatureItem/Sample/Name") or "Unknown"
            elif fid == "detector-task":
                targets[idx] = fv.findtext("FeatureItem/DetectorTaskList/DetectorTask/Detector/Name") or "Target"
                reporters[idx] = fv.findtext("FeatureItem/DetectorTaskList/DetectorTask/Detector/Reporter") or "VIC"

    flags = np.array(json.loads(mc_xml.findtext("TCStageFlags", "[]")), dtype=int)
    n_pts = len(flags)
    amp_mask = flags == 3
    melt_mask = flags == 4
    temps_all = np.fromstring(mc_xml.findtext("SampleTemperatures", ""), sep=" ")

    dye_lists = {}
    for dd in mc_xml.findall("DyeData"):
        w_idx = int(dd.attrib["WellIndex"])
        txt = (dd.findtext("DyeList") or "[]").strip("[] ")
        dye_lists[w_idx] = [d.strip() for d in txt.split(",") if d.strip()]

    sig_data = {}
    for sd in mc_xml.findall("SignalData"):
        w_idx = int(sd.attrib["WellIndex"])
        sig_data[w_idx] = [np.array(json.loads(cd.text), dtype=float) for cd in sd]

    wells: List[Dict] = []
    for idx in sorted(samples):
        row_ch = chr(65 + idx // n_cols)
        col_idx = (idx % n_cols) + 1
        well = f"{row_ch}{col_idx}"
        dyes = dye_lists.get(idx, ["ROX", "VIC"])
        arrays = sig_data.get(idx, [])
        if not arrays:
            continue

        rep_name = reporters.get(idx, "VIC")
        rep_i = dyes.index(rep_name) if rep_name in dyes else (1 if len(arrays) > 1 else 0)
        rox_i = dyes.index("ROX") if "ROX" in dyes else None

        rep_arr = arrays[rep_i]
        rox_arr = arrays[rox_i] if rox_i is not None else np.ones_like(rep_arr)

        # Amplification: ROX-normalized Rn -> linear-baseline-subtracted dRn (matching QuantStudio D&A)
        rep_amp = rep_arr[amp_mask]
        rox_amp = rox_arr[amp_mask]
        rn_amp = rep_amp / np.maximum(rox_amp, 1.0)
        cycs = np.arange(1, len(rn_amp) + 1, dtype=float)

        b_end = max(12, len(rn_amp) - 1)
        for k in range(min(15, len(rn_amp) - 4), len(rn_amp) - 3):
            m_k, b_k = np.polyfit(cycs[2:k], rn_amp[2:k], 1)
            res_k = rn_amp[2:k] - (m_k * cycs[2:k] + b_k)
            res_sd_k = max(0.002, float(np.std(res_k, ddof=1)))
            pred_next = m_k * cycs[k:k + 3] + b_k
            if (
                np.all(rn_amp[k:k + 3] - pred_next > max(0.012, 4.0 * res_sd_k))
                and (rn_amp[-1] - (m_k * cycs[-1] + b_k) > 0.12)
            ):
                b_end = k
                break

        m_fit, b_fit = np.polyfit(cycs[2:b_end], rn_amp[2:b_end], 1)
        drn = rn_amp - (m_fit * cycs + b_fit)
        res_sd = float(np.std(drn[2:b_end], ddof=1)) if b_end > 3 else 0.005

        thr = max(0.04, 10.0 * res_sd)
        cq = np.nan
        if len(drn) and drn[-1] >= thr and float(np.max(drn)) >= 0.10:
            search_start = max(2, b_end - 3)
            above = np.where(drn[search_start:] >= thr)[0]
            if len(above):
                i = int(above[0]) + search_start
                if i > 0 and drn[i] > drn[i - 1]:
                    cq = float(cycs[i - 1] + (thr - drn[i - 1]) / (drn[i] - drn[i - 1]))

        # Melt curve: temperature-sorted derivative -d(RFU)/dT
        if np.any(melt_mask):
            if len(temps_all) >= (idx + 1) * n_pts:
                tmps = temps_all[idx * n_pts:(idx + 1) * n_pts][melt_mask]
            else:
                tmps = np.linspace(60.0, 95.0, int(np.sum(melt_mask)))
            m_raw = rep_arr[melt_mask]
            order = np.argsort(tmps)
            tmps = tmps[order]
            m_raw = m_raw[order]
            if len(m_raw) > 100:
                # Smooth high-density continuous melt data (0.05 C/s) before differentiation
                win = 11
                kernel = np.ones(win) / win
                m_smooth = np.convolve(np.pad(m_raw, win // 2, mode="edge"), kernel, mode="valid")
            else:
                m_smooth = m_raw
            dflt = -np.gradient(m_smooth, tmps) if len(tmps) > 1 else np.zeros_like(tmps)
            mask_melt = (tmps >= 70.0) & (tmps <= 92.0)
            if np.any(mask_melt):
                sub_t, sub_d = tmps[mask_melt], dflt[mask_melt]
                p_i = int(np.argmax(sub_d))
                tm_peak, melt_h = float(sub_t[p_i]), float(sub_d[p_i])
            else:
                p_i = int(np.argmax(dflt))
                tm_peak, melt_h = float(tmps[p_i]), float(dflt[p_i])
        else:
            tmps, dflt, tm_peak, melt_h = np.array([]), np.array([]), np.nan, np.nan

        wells.append({
            "Reaction_ID": idx + 1,
            "Well": well,
            "Row": row_ch,
            "Column": col_idx,
            "Fluor": rep_name,
            "Oligo_Combination": targets.get(idx, "Target"),
            "Annealing_Temp_C": default_temp,
            "Template": samples[idx],
            "Cq": cq,
            "Cq_Adj": 45.0 if np.isnan(cq) else cq,
            "Amplified": not np.isnan(cq),
            "Max_RFU": float(np.max(drn)) if len(drn) else np.nan,
            "End_RFU": float(drn[-1]) if len(drn) else np.nan,
            "Min_RFU": float(np.min(drn)) if len(drn) else np.nan,
            "ROX_Median": float(np.median(rox_amp)) if len(rox_amp) else np.nan,
            "Tm_C": tm_peak,
            "Melt_Peak_dFdT": melt_h,
            "cycs": cycs,
            "fls": drn,
            "tmps": tmps,
            "dflt": dflt,
        })

    return meta, wells


def parse_eds(eds_path: Path, default_temp: float = 62.0, thresholds=None) -> Tuple[Dict, List[Dict]]:
    """Extract metadata and per-well amplification/melt data from QuantStudio .eds (v1 or v2)."""
    with zipfile.ZipFile(eds_path, "r") as zf:
        names = set(zf.namelist())
        if "apldbio/sds/experiment.xml" in names:
            return _parse_eds_v1(zf, eds_path, default_temp=default_temp, thresholds=thresholds)
        if "summary.json" not in names:
            raise ValueError(f"Unsupported .eds version in {eds_path.name}")

        summary = json.loads(zf.read("summary.json"))
        run_sum = json.loads(zf.read("run/run_summary.json")) if "run/run_summary.json" in names else {}
        plate = json.loads(zf.read("setup/plate_setup.json")) if "setup/plate_setup.json" in names else {}
        analysis = json.loads(zf.read("primary/analysis_result.json")) if "primary/analysis_result.json" in names else {}
        multi = json.loads(zf.read("primary/multicomponent_data.json")) if "primary/multicomponent_data.json" in names else {}

    meta = {
        "source_type": "eds_v2",
        "experiment_id": summary.get("experimentName", eds_path.stem),
        "run_id": summary.get("runStatus", ""),
        "instrument": f"{summary.get('instrumentType', '')} ({summary.get('blockType', '')})".strip(),
        "date_made": str(run_sum.get("startTime", "")),
        "date_updated": str(run_sum.get("endTime", "")),
        "plate_format": summary.get("blockType", "384-well"),
        "software": "QuantStudio Design & Analysis v2",
        "bg_method": "QuantStudio Baseline",
        "cq_method": "Relative Threshold / Ct",
        "thermal_protocol": eds_path.name,
        "lid_temp_c": "105",
        "row_temp_map": {},
    }

    n_cols = 24 if "384" in meta["plate_format"] else 12
    setup_by_idx = {w["index"]: w for w in plate.get("wells", [])}
    bubble_by_idx = {w["wellIndex"]: w.get("bubbleFound", False) for w in multi.get("wellData", [])}

    wells: List[Dict] = []
    for wr in analysis.get("wellResults", []):
        idx = wr["wellIndex"]
        row_ch = chr(65 + idx // n_cols)
        col_idx = (idx % n_cols) + 1
        well = f"{row_ch}{col_idx}"
        sw = setup_by_idx.get(idx, {})
        sample = sw.get("sampleName", "Unknown")

        for rr in wr.get("reactionResults", []):
            target = rr.get("targetName", "Target")
            amp = rr.get("amplificationResult", {})
            melt = rr.get("meltResult", {})
            raw_cq = amp.get("cq", -1.0)
            cq = float(raw_cq) if (raw_cq is not None and float(raw_cq) > 0) else np.nan
            drn = np.array(amp.get("deltaRn", amp.get("rn", [])), dtype=float)
            cycs = np.arange(1, len(drn) + 1, dtype=float)
            tmps = np.array(melt.get("derivativeRnTemperatures", []), dtype=float)
            dflt = np.array(melt.get("derivativeRn", []), dtype=float)
            peaks = melt.get("peaks", [])
            tm_peak = float(peaks[0]["temperature"]) if peaks else (float(tmps[np.argmax(dflt)]) if len(dflt) else np.nan)

            wells.append({
                "Reaction_ID": idx + 1,
                "Well": well,
                "Row": row_ch,
                "Column": col_idx,
                "Oligo_Combination": target,
                "Annealing_Temp_C": default_temp,
                "Template": sample,
                "Cq": cq,
                "Cq_Adj": 45.0 if np.isnan(cq) else cq,
                "Amplified": not np.isnan(cq),
                "Max_RFU": float(np.max(drn)) if len(drn) else np.nan,
                "End_RFU": float(drn[-1]) if len(drn) else np.nan,
                "Min_RFU": float(np.min(drn)) if len(drn) else np.nan,
                "Tm_C": tm_peak,
                "Melt_Peak_dFdT": float(np.max(dflt)) if len(dflt) else np.nan,
                "Bubble_Found": bubble_by_idx.get(idx, False),
                "cycs": cycs,
                "fls": drn,
                "tmps": tmps,
                "dflt": dflt,
            })

    return meta, wells
