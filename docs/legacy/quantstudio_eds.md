> LEGACY, NOT AUTHORITATIVE. Describes an older, different workflow. Do not follow or implement anything here. See docs/formats.md.

> LEGACY, NOT AUTHORITATIVE. Describes an older, different workflow. Do not follow or implement anything here. See docs/formats.md.

# QuantStudio `.eds` Workflow Reference

Use this reference when analyzing Applied Biosystems QuantStudio `.eds` archives (optionally paired with `.rdml` and `.xlsx`/`.md`).

## 1. Default Modular Pipeline (`run_pipeline.py`)
When `run_pipeline.py` and `qpcr_pipeline/` exist in the workspace, run:
```powershell
python run_pipeline.py [--stage all|analyze|pptx|check] --eds "<run>.eds" [--rdml "<run>.rdml"] [--xlsx "<setup>.xlsx"] [--md "<notes>.md"] [--operator "<Name>"] [--output-dir "<dir>"] [--output "<deck>.pptx"] [--no-qslib] [--pdf]
```
- **EDS Spec v2.0.0 (D&A v2.x JSON)**: Parse `summary.json`, `run/run_summary.json`, `setup/run_method.json`, `setup/plate_setup.json`, `primary/analysis_result.json`, `primary/multicomponent_data.json`.
- **EDS Spec v1.3.2 (v1.x XML)**: Parse `apldbio/sds/` (`experiment.xml`, `plate_setup.xml`, `filterdata.xml`, `multicomponentdata.xml`, `meltcuve_result.txt`, `analysis_result.txt`).
- See [EDS Schema Reference](./eds_schemas.md) for JSON/XML field mappings.
- **Cross-validate against `.rdml`**: Verify reaction count and maximum `Cq` difference against `.eds`.

## 1b. Raw EDS v1.3.2 Alignment (When `FinalAnalysisCompleted = false`)
- **Linear-Regression Baseline (`ΔRn`)**: Normalize `Rn = Reporter / ROX`, detect exponential takeoff automatically (starting from cycle 3), and subtract a linear fit (`y = m·cycle + b`) over the pre-takeoff window rather than a flat mean, matching QuantStudio Design & Analysis (`thr = max(0.04, 10 * res_sd)`).
- **Continuous Melt Smoothing**: Apply moving-average smoothing (e.g., 11-point window) on high-density continuous melt curves (`len(tmps) > 100`, `0.05 °C/s`) before computing `-d(RFU)/dT`.
- **Reporter Dye**: Read `Detector/Reporter` from `apldbio/sds/plate_setup.xml` (e.g., `VIC` for HEX-on-VIC runs) rather than assuming `FAM`.

## 2. Optional `qslib` Telemetry Hook
- If `qslib` is installed, optionally call `Experiment.from_file(eds_path)` **solely** for `exp.temperatures`, `exp.stages` (`run/messages.log`), and `exp.filter_data` (`x1-m1`–`x5-m5`).
- Do **not** rely on `qslib` for primary qPCR analysis on EDS v2.0.0 (`analysis_result`, `amplification_data`, `plate_setup`, and `protocol` are incomplete/error on v2, and `multicomponent_data` drops `bubbleFound`). Wrap in `try/except ImportError` (or `--no-qslib`).

## 3. QuantStudio-Specific QC & Standard Curves
1. Check `multicomponent_data.json` for `bubbleFound` and abnormally low passive-reference `ROX` (which causes QuantStudio to omit `deltaRn` and `meltResult`; plot raw `FAM` with a diagnostic callout when omitted).
2. **Target Classification**:
   - Specific pass (`AMP` with valid `Cq` + expected `Tm`, clean NTC)
   - Pass with NTC background (`Cq` present in NTC replicates)
   - Weak/inconclusive (melt peak only without valid `Cq`)
   - Failed (`NO_AMP` / no target melt peak) or `Dispense/Optical Fail (Low ROX)`
3. **Standard Curves & MIQE Efficiency** (when `Standard` / `STANDARD` samples with concentration > 0 exist):
   - Regress $Cq$ vs $\log_{10}(\text{Quantity})$ (`slope`, `Y-intercept`, $R^2$, mean replicate SD/CV) and cross-check `extensions/am.sc/standard_curve_result.json`.
   - Compute $E = (10^{-1/\text{slope}} - 1) \times 100\%$ and check MIQE criteria (`90% ≤ E ≤ 110%`, slope `-3.59` to `-3.10`, $R^2 \ge 0.980$).
   - Export `qpcr_standard_curves.csv`, `qpcr_standard_curve_dilutions.csv`, and `target_*_std_curve.{png,svg}` / `standard_curves_comparison.{png,svg}`.

## 4. QuantStudio Slide & Plot Additions
- Include **PCR Cycle** diagram from `setup/run_method.json` and **Standard Curves & MIQE Efficiency** slides (`<= 4` curves/slide + individual linear fit slides) when present.
- Summary Comparison figure: two-panel chart comparing Positive Control (`Max ΔRn` + `Cq`) vs. Negative Control (`n/N` wells with Cq) across all targets.
- Individual target slides: side-by-side Amplification (`ΔRn` vs. Cycle) and Derivative Melt (`-dRn/dT` vs. °C) above per-well (`<= 8` wells) or grouped dilution (`> 8` wells) tables, followed by the final **QC & Diagnostics** slide.
