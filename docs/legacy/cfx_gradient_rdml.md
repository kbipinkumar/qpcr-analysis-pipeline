> LEGACY, NOT AUTHORITATIVE. Describes an older, different workflow. Do not follow or implement anything here. See docs/formats.md.

> LEGACY, NOT AUTHORITATIVE. Describes an older, different workflow. Do not follow or implement anything here. See docs/formats.md.

# Bio-Rad CFX384 Gradient `.rdml` Workflow Reference

Use this reference when analyzing Bio-Rad CFX384 gradient qPCR experiments exported as `.rdml` (without `.eds`).

## 1. RDML Structure & Exposed Metrics
- `.rdml` is a ZIP archive containing `<Run Name>.xml` (`http://www.rdml.org`, RDML v1.1).
- **Metadata exposed**:
  - `<experimenter>` (`id`, `firstName`, `lastName`, `email`, `labName`) — typically defaults to `admin` / `BIO-RAD LABORATORIES`; fall back to `Operator: <Name>` in `<Run Name>.md`.
  - `<thermalCyclingConditions>` (`lidTemperature`, step-by-step temperatures, durations, `<gradient>` `highTemperature`/`lowTemperature`, loop repeats, melt `temperatureChange`).
  - `<run>` (`instrument` cycler/shuttle/optical head SNs & firmware, `dataCollectionSoftware`, `backgroundDeterminationMethod`, `cqDetectionMethod`, `pcrFormat`).
  - Multiple `<run>` blocks (e.g., `Amp Step 8_FAM` with `adp`/`mdp` + `cq`, and `GeneEx FAM` with `cq` for cross-check).
- **Per-well metrics extracted from `react`**:
  - `cq` (plus `Cq_Adj = 45.0` when `NA`/undetermined)
  - `adp` (`cyc`, `tmp`, `fluor`) → `Max_RFU`, `End_RFU`, `Min_RFU`, baseline drift/noise
  - `mdp` (`tmp`, `fluor`) → `-d(RFU)/dT = -np.gradient(mfls, tmps)`, `Tm_C` (peak within `70–92 °C` to avoid `60–62 °C` equilibration artifacts), `Melt_Peak_dFdT` height, and unrestricted peak check
- **Not exposed in CFX384 `.rdml`** (unlike QuantStudio `.eds`): passive reference `ROX` channel, `bubbleFound`, or block/cover telemetry logs.

## 2. Dynamic Plate & Gradient Mapping
1. Parse `pcrFormat` (`16x24` 384-well): `row_ch = chr(65 + (rid - 1) // 24)`, `col = (rid - 1) % 24 + 1`.
2. Dynamically identify populated rows from `.rdml` `react` IDs (do **not** hardcode `D`–`H`, as populated rows vary by run) and map each row to its documented annealing temperature in `<Run Name>.md`, cross-checked against `<thermalCyclingConditions>` `<gradient>` bounds.

## 3. Gradient Plots & Slide Layout
- **Overview Plot**: `Cq_Comparison.{png,svg}` grouped by oligo combination and annealing temperature across all samples (`Undetermined = 45.0` labeled `ND`).
- **Per-Condition Plots**: `<Oligo>_<Temp>C_Row<Row>_amp.{png,svg}` (`RFU` vs `Cycles`) and `_melt.{png,svg}` (`-d(RFU)/dT` vs `Temperature, Celsius`, `60–95 °C`), assigning a distinct color per sample (1 or more samples per oligo; starting with teal `#00897B`, blue `#1565C0`, etc.).
- **Individual Target + Temperature Slides**:
  - One slide per `(Oligo, Temp / Row)` titled `<Oligo> - <Temp>.0 °C (Row <Row>)`.
  - Top: side-by-side Amplification and Melt Peak plots + right-side color-coded rounded-pill legend badges (one per sample).
  - Bottom: well-wise table (`Well`, `Fluor`, `Target`, `Content`, `Sample`, `Cq`, `Melt Temperature`).
- **Final QC & Diagnostics Slide / Section**:
  - Summarize total wells, amplification success rate, non-amplifying baseline RFU noise floor, and call out any technical replicate sets with wide `Cq` variation (`SD_Cq >= 1.0` or outlier wells) or `Tm` shifts (`> 1.5 °C`).
