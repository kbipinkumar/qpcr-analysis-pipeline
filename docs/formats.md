# Run File Formats & Data Extraction Guide

> Verified against local QuantStudio 5 (EDS Spec `2.0.0`), QuantStudio 6/7 (EDS Spec `1.3.0`), ViiA 7 (EDS Spec `1.3.0`), and Bio-Rad CFX384 `.rdml` archives.

This guide documents the internal structure, schemas, pipeline parser mappings, and extraction gotchas for all qPCR instrument run formats supported by `qpcr-analysis-pipeline`.

---

## 1. Archive Dispatch & Format Detection

All supported run files (`.eds`, `.rdml`) are standard **ZIP archives**. Never modify original run files; always read via `zipfile.ZipFile` or extract to a temporary working directory.

`qpcr_pipeline/eds_parser.py` (`parse_eds`) dispatches `.eds` archives by inspecting archive member names:

| Archive Signature Member | Format / Spec | Parser Module |
| :--- | :--- | :--- |
| `apldbio/sds/experiment.xml` | Applied Biosystems EDS Spec `1.3.x` (XML + TSV/INI) | `qpcr_pipeline/eds_v1_parser.py` |
| `summary.json` | Applied Biosystems EDS Spec `2.0.0` (JSON) | `qpcr_pipeline/eds_v2_parser.py` |
| `*.xml` (e.g., `rdml_data.xml`, namespace `{http://www.rdml.org}`) | Bio-Rad / Standard RDML | `qpcr_pipeline/rdml_parser.py` |

If neither `apldbio/sds/experiment.xml` nor `summary.json` is present in an `.eds` archive, `parse_eds` raises `ValueError`.

---

## 2. Applied Biosystems `.eds` — Spec `2.0.0` (JSON)

Observed on **QuantStudio 5 (`QS5`)** with `qPCR File API 2.10.2`. All data, metadata, and calibration files are plain text (JSON, INI, TSV/INI); no proprietary binary files are used.

### 2.1 Archive Layout

```text
<run>.eds (ZIP)
├── Manifest.mf                          # Spec & API version headers
├── checksum                             # Hex digest of archive contents
├── summary.json                         # Top-level run name, instrument, blockType, timestamps
├── setup/
│   ├── plate_setup.json                 # Block geometry, passiveReference, samples, targets, wells
│   └── run_method.json                  # Run mode, sampleVolume, coverTemperature, stages, filterSettings
├── run/
│   ├── run_summary.json                 # Serial numbers, firmware, startTime/endTime, runEvents
│   ├── filter_data.json                 # Raw per-collection-point, per-filter wellFluorescences
│   ├── saturated_wells.json             # List of saturated wells (if any)
│   ├── messages.log                     # Instrument execution log
│   └── quant/S*_C*_T*_P*_M*_X*_E*.quant # Per-cycle, per-filter raw quantitation TSV/INI tables
├── primary/
│   ├── analysis_result.json             # Vendor Rn, deltaRn, Cq, melt curves, peaks, replicate groups
│   ├── analysis_setting.json            # Ct/Crt/melt settings, baseline/threshold config, QC flags
│   └── multicomponent_data.json         # Dye-deconvoluted signals, temperatures, bubbleFound
├── extensions/am.sc/                    # Standard curve results/settings (if configured)
└── calibrations/*.ini                   # background.ini, puredye.ini, roi.ini, uniformity.ini
```

### 2.2 Key JSON Schemas & Pipeline Mapping

#### `Manifest.mf` & `summary.json`
- `Manifest.mf`: `Specification-Version` -> `meta["eds_spec_version"]`; `Implementation-Title` + `Implementation-Version` -> `meta["software"]`.
- `summary.json`:
  - `name` (or fallback `experimentName`) -> `meta["experiment_id"]`
  - `instrumentType` + `blockType` (e.g., `"QS5"`, `"BLOCK_384W"`) -> `meta["instrument"]`, `meta["plate_format"]`
  - `runStatus` (e.g., `"COMPLETED"`) -> `meta["run_id"]`
  - `createdTime`, `modifiedTime` (epoch ms) -> fallback for `meta["date_made"]` / `meta["date_updated"]` when `run/run_summary.json` lacks `startTime`/`endTime`.

#### `run/run_summary.json` (optional)
- `startTime`, `endTime` (epoch ms) -> `meta["date_made"]`, `meta["date_updated"]` (ISO-8601 UTC).
- `instrumentSerialNumber` -> `meta["instrument_serial"]`.
- `firmwareVersion` -> `meta["firmware"]`.

#### `setup/plate_setup.json`
- `blockType` (e.g., `"BLOCK_384W"`, `"BLOCK_96W"`) or `rows`/`columns` -> plate geometry (`_derive_v2_plate_geometry` raises `InputError` if neither is valid).
- `passiveReference` (e.g., `"ROX"`) -> `meta["passive_reference"]`.
- `targets[]`: `name`, `reporter` (dye), `quencher`, `color` -> maps `targetName` to `Fluor`.
- `samples[]`: `name`, `type` -> `Sample_Type` (duplicate sample names set `Sample_Type` to `None` plus an aggregated `WARNING`).
- `wells[]`: `index` (**0-based**, row-major), `sampleName`, `targetAssignments[]` (`targetName`, `task`, `quantity`) -> fallback for `Task` when `reactionResults[].task` is absent.

#### `setup/run_method.json` (optional)
- `coverTemperature` -> `meta["lid_temp_c"]`, `sampleVolume` -> `meta["sample_volume"]`.
- `runMode` (e.g., `"STANDARD"`) is a thermal ramp mode and **not** a sample type.
- `stages[]`: list of `{type, repeat, steps[]}`. Each step contains `ramp` (`temperature`, `rate`, `collectionProfile`) and `hold` (`duration`, `collectionProfile`).
  - Steps with `hold.collectionProfile.processing == "QUANT"` identify amplification collection temperatures; a single unique temperature populates `Annealing_Temp_C`, while multiple temperatures trigger a warning and set `Annealing_Temp_C` to `NaN`.
  - Steps with `ramp.collectionProfile.collectionMode == "CONTINUOUS"` identify melt stages.

#### `primary/analysis_result.json`
- `wellResults[]`:
  - `wellIndex` (0-based), `sampleName`, `reactionResults[]`:
    - `targetName` -> `Oligo_Combination`
    - `task` (`"NTC"`, `"POSITIVE_CONTROL"`, `"UNKNOWN"`, `"STANDARD"`) -> `Task`, `omitted`, `curveQCFailed`, `resultQCIssues`
    - `amplificationResult`:
      - `deltaRn` (preferred) or `rn` -> `fls` (cycle array `1..len(drn)` -> `cycs`, `n_cycles`)
      - `cq` -> `Cq` (values `<= 0`, such as `-1.0`, are treated as undetermined `NaN`)
      - Additional vendor fields: `cqConf`, `crtRaw`, `crtStart`, `ctThreshold`, `ctBaselineStart`, `ctBaselineEnd`, `ampScore`, `ampStatus`, `flags`
    - `meltResult`:
      - `derivativeRnTemperatures` -> `tmps`, `derivativeRn` -> `dflt`
      - `peaks[]` (`temperature`, `height`, `percentage`) -> `Tm_C` selects the peak with highest `percentage` (or `height`), falling back to `tmps[argmax(dflt)]` when `len(tmps) == len(dflt)`
      - Additional vendor fields: `meltTemperatures`, `rn`, `rnTemperatures`, `flags`
- `replicateGroupResults[]`: pre-aggregated vendor replicate stats (`sampleName`, `targetName`, `cqMean`, `cqSD`, `cqSE`).

#### `primary/multicomponent_data.json` & `run/filter_data.json`
- `primary/multicomponent_data.json`: `collectionPoints[]` (`{stage, step, cycle, point}`) and `wellData[]` (`wellIndex`, `dyeData`, `temperatures`, `bubbleFound` -> `Bubble_Found`).
- `run/filter_data.json`: raw, pre-deconvolution plate reads — list of `{collectionPoint, zoneTemperatures[], filterData[]}` where each `filterData` entry has `filterSet` (e.g., `"X5_M5"`), `exposure`, and `wellFluorescences[]` (length = total plate wells, e.g. 384).
  - **Parser note**: `eds_v2_parser.py` reads `primary/analysis_result.json` directly for `deltaRn`/`rn`/`cq`/`meltResult` and `primary/multicomponent_data.json` for `bubbleFound`; `run/filter_data.json`, `run/quant/*.quant`, and `primary/analysis_setting.json` are not parsed by the pipeline.

---

## 3. Applied Biosystems `.eds` — Spec `1.3.x` (XML / TSV)

Observed on **QuantStudio 6/7 (`1.2`)** and **ViiA 7 (`1.2`)**. All files reside under `apldbio/sds/` and are plain text (XML, TSV, INI).

### 3.1 Archive Layout

```text
<run>.eds (ZIP)
└── apldbio/sds/
    ├── Manifest.mf                      # Specification-Version (1.3.0), Implementation-Title/Version
    ├── instrumentdata.mf                # Instrument data version & timestamp
    ├── experiment.xml                   # Run metadata, state, timestamps, FinalAnalysisCompleted
    ├── plate_setup.xml                  # Rows, Columns, PassiveReferenceDye, sample & detector-task maps
    ├── tcprotocol.xml                   # Thermal cycling stages, steps, collection flags, temperatures
    ├── multicomponentdata.xml           # Per-well dye-deconvoluted arrays, TCStageFlags, SampleTemperatures
    ├── filterdata.xml                   # Raw per-cycle, per-filter 2D plate matrices (not parsed by pipeline)
    ├── analysis_result.txt              # Vendor Ct/Avg Ct/SD + Rn & Delta Rn series (TSV)
    ├── meltcuve_result.txt              # Vendor Tm + Sample Temperatures & Derivative series (TSV; vendor spelling)
    ├── analysis_protocol.xml            # Analysis settings XML
    ├── export_setting.xml / tools.xml   # Export & module metadata
    ├── normalizationmatrix.txt          # Dye normalization factors (INI)
    ├── puredyematrix.txt                # Pure dye spectral calibration matrix (INI)
    ├── messages.log                     # Instrument thermal/execution log
    ├── extensions/AssayDefinition/*     # Present on QuantStudio 6/7 DX/Pro runs
    ├── calibrations/*.ini               # background, normalization, puredye, rnasep, roi, uniformity
    └── quant/S*_C*_T*_P*_M*_X*_E*.quant # Per-cycle, per-filter raw quantitation TSV/INI tables
```

### 3.2 Key XML / TSV Schemas & Pipeline Mapping

#### `apldbio/sds/experiment.xml`
- `Name` -> `meta["experiment_id"]`, `RunState` -> `meta["run_id"]`, `Operator` -> `meta["experimenter_id"]` (may be empty -> `None`).
- `InstrumentTypeId` -> `meta["instrument"]`, `FinalAnalysisCompleted` (`"true"`/`"false"`).
- `RunStartTime`, `RunEndTime` (or fallback `CreatedTime`, `ModifiedTime`, epoch ms) -> `meta["date_made"]`, `meta["date_updated"]`.

#### `apldbio/sds/plate_setup.xml`
- `Rows`, `Columns`, `PlateKind/Name`, `PassiveReferenceDye`.
- `FeatureMap`:
  - `Feature/Id == "sample"` -> maps `FeatureValue/Index` (**0-based**) to `Sample/Name`. Verified on local v1 `.eds` files that `<Sample>` child tags are only `<Color>`, `<CustomProperty>`, and `<Name>` (no sample-type element), so `Sample_Type` is `None`.
  - `Feature/Id == "detector-task"` -> maps `FeatureValue/Index` to `Detector/Name` and `Detector/Reporter`.
- Note: `Task` for EDS v1 comes only from `apldbio/sds/analysis_result.txt#Task` when the vendor table is parsed (`None` otherwise).
  - **Multiplex note**: If a well has multiple `detector-task` assignments, `eds_v1_parser.py` logs an aggregated warning and retains the first detector.

#### `apldbio/sds/tcprotocol.xml` (optional)
- `ProtocolName`, `UserName`, `CoverTemperature`, `SampleVolume`.
- `TCStage` (`StageFlag`, `NumOfRepetitions`) -> `TCStep` (`CollectionFlag`, `Temperature`).
  - Collection points during PCR amplification (`StageFlag` for cycling) determine `Annealing_Temp_C` if unambiguous.

#### `apldbio/sds/multicomponentdata.xml`
- `WellCount`, `CycleCount`.
- `TCStageFlags`: JSON integer array mapping each collection point to its thermal stage (`2` = PCR amplification, `3` = melt curve).
- `SampleTemperatures`: space-separated floats (temperatures at each collection point).
- `DyeData` (`WellIndex` attribute, `DyeList`): ordered list of dyes per well.
- `SignalData` (`WellIndex` attribute, `ChannelData` JSON arrays): signal matrix aligned to `DyeList` and `TCStageFlags`.

#### `apldbio/sds/analysis_result.txt` & `apldbio/sds/meltcuve_result.txt` (optional vendor tables)
- `analysis_result.txt`: Tab-delimited table with header `Well`, `Sample Name`, `Detector`, `Task`, `Ct`, `Avg Ct`, `Ct SD`, `Delta Ct`, `Qty`, `Avg Qty`, `Qty SD`, followed by `Rn values` and `Delta Rn values` rows per well. Note: `Well` here is **1-based** (`1..384`).
- `meltcuve_result.txt` (note the vendor filename spelling `meltcuve`): Tab-delimited `Well`, `Sample Name`, `Detector`, `Task`, `Tm`, followed by `Sample Temperatures` and derivative melt series. Used as fallback when `multicomponentdata.xml` is absent.

#### v1 Cq Precedence (`--cq-source`) & Heuristic Parameters
- `--cq-source auto` (default): Uses vendor `Ct` from `analysis_result.txt` when `FinalAnalysisCompleted` is `"true"` in `experiment.xml`; otherwise falls back to the heuristic `multicomponentdata.xml` calculation.
- `--cq-source vendor`: Requires vendor `analysis_result.txt` values.
- `--cq-source heuristic`: Forces heuristic Cq calculation from `multicomponentdata.xml` using `EdsAnalysisParams` (`rox_dye_name`, `rox_floor`, `baseline_start_idx`, `baseline_min_end_cycle`, `baseline_scan_start_cycle`, `baseline_consec_points`, `baseline_min_res_sd`, `baseline_step_min_delta`, `baseline_step_sd_mult`, `baseline_end_rise_min`, `baseline_fallback_res_sd`, `threshold_floor`, `threshold_sd_mult`, `min_peak_drn`, `cq_search_back_cycles`, `melt_smooth_min_points`, `melt_smooth_window`, `cq_crosscheck_tolerance`), `QCThresholds.undetermined_cq`, and `QCThresholds.melt_window_c`.

---

## 4. Bio-Rad CFX384 `.rdml`

ZIP archive containing a single XML file (typically `rdml_data.xml`) in the `{http://www.rdml.org}` XML namespace.

### 4.1 XML Structure & Pipeline Mapping

- Root `<rdml version="...">`: `<dateMade>`, `<dateUpdated>`.
- `<experimenter id="...">`: `<labName>`.
- `<thermalCyclingConditions id="...">`:
  - `<lidTemperature>` -> `meta["lid_temp_c"]`.
  - `<step><gradient>`: `<highTemperature>`, `<lowTemperature>`, `<duration>` -> `meta["gradient_range"]`.
- `<experiment id="...">` -> `<run id="...">`:
  - `<instrument>`, `<dataCollectionSoftware>` (`<name>`, `<version>`), `<backgroundDeterminationMethod>`, `<cqDetectionMethod>`.
  - `<pcrFormat>` (`<rows>`, `<columns>`).
- `<sample id="...">`: `<type>` -> `Sample_Type` (`Task` is always `None`; RDML has no per-reaction task element).
- `<react id="...">` (**1-based** row-major well ID):
    - `<sample id="...">`, `<data>`: `<cq>`, `<adp>` (`<cyc>`, `<fluo>`), `<mdp>` (`<tmp>`, `<fluo>`).

### 4.2 Row-to-Temperature Mapping (`map_rows_to_temps`)

Populated rows are derived dynamically from `<react>` IDs and mapped to annealing temperatures in priority order:
1. **Companion `.md` temperatures**: If the count matches the sorted populated rows, higher row letters (closer to `A`) map to higher temperatures (`sorted(md_temps, reverse=True)`).
2. **RDML `<gradient>` interpolation**: Linearly interpolates across 16 rows (`A`..`P`) between `highTemperature` and `lowTemperature` (logs a `WARNING`).
3. **Default fallback**: Logs a `WARNING` and assigns `60.0` °C.

---

## 5. Data Extraction Gotchas & Validation Checklist

1. **Well Indexing (0-based vs 1-based)**:
   - EDS v1 `plate_setup.xml` / `multicomponentdata.xml` and EDS v2 `wellIndex` / `wells[].index` are **0-based** (`row = chr(65 + idx // n_cols)`, `col = (idx % n_cols) + 1`).
   - EDS v1 `analysis_result.txt` / `meltcuve_result.txt` `Well` column and RDML `<react id="...">` are **1-based**.
2. **Undetermined Cq Values**:
   - EDS v2 JSON uses `-1.0` (or `<= 0` / `null`); EDS v1 `analysis_result.txt` uses `"Undetermined"`. Internally mapped to `NaN` for `Cq` and `QCThresholds.undetermined_cq` for `Cq_Adj` (display-only).
3. **Raw Filter Data vs. Deconvoluted Data**:
   - `run/filter_data.json` (v2) and `apldbio/sds/filterdata.xml` (v1) store raw per-filter-set fluorescence (`X*_M*`) before dye deconvolution.
   - `primary/multicomponent_data.json` (v2) and `apldbio/sds/multicomponentdata.xml` (v1) store dye-deconvoluted signals across all collection points (both PCR and melt).
4. **Anti-Fabrication**:
   - Every metadata field in `meta` must come from a file, CLI/design doc, explicit derivation, or `None` + `WARNING`. Every field's origin is recorded in `meta["_sources"]` and persisted to `provenance.json`.
