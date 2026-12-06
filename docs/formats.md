# Supported Run File Formats

> EDS v1 structure verified against example files on 2026-12-06, names only. No v2 example file was present locally; v2 structure below reflects the JSON members parsed by this pipeline.

## Applied Biosystems QuantStudio `.eds` (v1.3.x XML / text)

ZIP archive containing members under `apldbio/sds/`:

- `apldbio/sds/experiment.xml`
  - Elements: `Name`, `RunState`, `Operator`, `InstrumentTypeId`, `FinalAnalysisCompleted`, `RunStartTime`, `RunEndTime`, `CreatedTime`, `ModifiedTime` (epoch milliseconds).
- `apldbio/sds/plate_setup.xml`
  - Elements: `Rows`, `Columns`, `PlateKind/Name`, `PassiveReferenceDye`, `FeatureMap` (`Feature/Id` = `sample` or `detector-task`, `FeatureValue/Index`, `Sample/Name`, `Detector/Name`, `Detector/Reporter`).
- `apldbio/sds/tcprotocol.xml` (optional)
  - Elements: `ProtocolName`, `UserName`, `CoverTemperature`, `SampleVolume`, `TCStage` (`StageFlag`, `NumOfRepetitions`, `TCStep` with `CollectionFlag` and `Temperature`).
- `apldbio/sds/Manifest.mf` (optional)
  - Keys: `Specification-Version`, `Implementation-Title`, `Implementation-Version`.
- `apldbio/sds/multicomponentdata.xml`
  - Elements: `TCStageFlags` (JSON integer array), `SampleTemperatures` (space-separated floats), `DyeData` (`WellIndex` attribute, `DyeList`), `SignalData` (`WellIndex` attribute, `ChannelData` JSON arrays).
  - Heuristic amplification/melt analysis uses `EdsAnalysisParams.rox_dye_name`, `EdsAnalysisParams.rox_floor`, `EdsAnalysisParams.baseline_start_idx`, `EdsAnalysisParams.baseline_min_end_cycle`, `EdsAnalysisParams.baseline_scan_start_cycle`, `EdsAnalysisParams.baseline_consec_points`, `EdsAnalysisParams.baseline_min_res_sd`, `EdsAnalysisParams.baseline_step_min_delta`, `EdsAnalysisParams.baseline_step_sd_mult`, `EdsAnalysisParams.baseline_end_rise_min`, `EdsAnalysisParams.baseline_fallback_res_sd`, `EdsAnalysisParams.threshold_floor`, `EdsAnalysisParams.threshold_sd_mult`, `EdsAnalysisParams.min_peak_drn`, `EdsAnalysisParams.cq_search_back_cycles`, `EdsAnalysisParams.melt_smooth_min_points`, `EdsAnalysisParams.melt_smooth_window`, `EdsAnalysisParams.cq_crosscheck_tolerance`, `QCThresholds.undetermined_cq`, and `QCThresholds.melt_window_c`.
- `apldbio/sds/analysis_result.txt` (optional vendor Cq table)
  - Columns: `Well`, `Sample Name`, `Detector`, `Task`, `Ct`, `Avg Ct`, `Ct SD`, `Delta Ct`, `Qty`, `Avg Qty`, `Qty SD`, followed by `Rn values` and `Delta Rn values` rows.
- `apldbio/sds/meltcuve_result.txt` (optional vendor melt table)
  - Present in archive; used when `multicomponentdata.xml` is absent.
- `apldbio/sds/filterdata.xml`
  - Present in archive; not currently parsed.

## Applied Biosystems QuantStudio `.eds` (v2.0.0 JSON)

ZIP archive containing JSON members:

- `summary.json`: `specVersion`, `experimentName`, `runStatus`, `operator`, `instrumentType`, `blockType`, `softwareVersion`, `software`, `thermalProtocol`, `coverTemperature`.
- `run/run_summary.json` (optional): `startTime`, `endTime`, `operator`, `coverTemperature`.
- `setup/plate_setup.json` (optional): `rows`, `columns`, `wells[]` (`index`, `sampleName`).
- `primary/analysis_result.json` (optional): `baselineMethod`, `bgMethod`, `cqMethod`, `wellResults[]` (`wellIndex`, `reactionResults[]` with `targetName`, `amplificationResult` (`cq`, `deltaRn`, `rn`), `meltResult` (`derivativeRnTemperatures`, `derivativeRn`, `peaks[]`)).
- `primary/multicomponent_data.json` (optional): `wellData[]` (`wellIndex`, `bubbleFound`).

## Bio-Rad CFX384 `.rdml`

ZIP archive containing `rdml_data.xml` with `<dateMade>`, `<dateUpdated>`, `<experimenter>`, `<thermalCyclingConditions>` (`<lidTemperature>`, `<gradient>`), `<experiment>`, `<run>`, `<pcrFormat>` (`<rows>`, `<columns>`), and `<react>` elements (`<sample>`, `<data>`, `<cq>`, `<adp>`, `<mdp>`).
