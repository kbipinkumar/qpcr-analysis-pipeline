# Usage Guide & Examples

This guide covers input conventions, companion file auto-discovery, output layout, and CLI examples for **Windows (PowerShell)** and **Linux (bash)**.

## 1. Input Naming & Companion File Auto-Discovery

Name your run file `<Date> - <Experiment Title>.rdml` or `<Date> - <Experiment Title>.eds` (for example, `14-12-2026 - Melt Curve Gradient.rdml`). The `<Date>` prefix must use `DD-MM-YYYY` format; the pipeline parses `<Date>` and `<Experiment Title>` from the filename stem for report headers and slide titles.

When you run `qpcr-analyze` (or `python -m qpcr_pipeline.cli`), it automatically looks in the same directory for companion files sharing the same stem:
- `<stem>.md`: Experiment design notes (operator, oligo combinations, gradient temperature mapping, optional specificity assessment request)
- `<stem>.xlsx`: Setup workbook (`Sheet1` reaction recipe and total reaction volume)
- `<stem>.pptx`: Optional PowerPoint template (qPCR mode only)

You can override any auto-discovered companion file with `--md`, `--xlsx`, or `--pptx`. Ready-to-copy companion markdown templates are provided under `docs/examples/`:
- qPCR (`.rdml` / `.eds`): [docs/examples/qpcr_design_notes.example.md](examples/qpcr_design_notes.example.md)
- qPCR Standard Curve & Multi-Matrix `Curve_ID`: [docs/examples/qpcr_standard_curve_notes.example.md](examples/qpcr_standard_curve_notes.example.md)
- Oligo fluorescence (`.eds`): [docs/examples/oligo_fluorescence_notes.example.md](examples/oligo_fluorescence_notes.example.md)

## 2. Output Directory Layout

Outputs are written next to the input file under `<stem>_rdml/` or `<stem>_eds/`:

```text
<stem>_eds/
├── csv/          # Well-level data, summary tables, comparison/QC CSVs, metadata JSON
├── png/          # 240-DPI PNG plots
├── svg/          # Inkscape-editable SVG plots (svg.fonttype = "none")
├── markdown/     # Markdown report
├── latex/        # LaTeX source (when --pdf-engine pdflatex is used)
├── typst/        # Typst source (when --pdf-engine typst or auto resolves to typst)
├── pdf/          # Compiled PDF report (when pdflatex or typst is installed)
├── pptx/         # 16:9 PowerPoint presentation
└── provenance.json
```

## 3. CLI Examples

### Basic qPCR Run (`.rdml` or `.eds`)

```powershell
# Windows (PowerShell)
qpcr-analyze "14-12-2026 - Melt Curve Gradient.rdml"
python -m qpcr_pipeline.cli "14-12-2026 - QuantStudio Assay.eds" --operator "Jane Doe"
```

```bash
# Linux (bash)
qpcr-analyze "14-12-2026 - Melt Curve Gradient.rdml"
python -m qpcr_pipeline.cli "14-12-2026 - QuantStudio Assay.eds" --operator "Jane Doe"
```

### Running Specific Stages (`--stage`)

Valid stages are `all` (default), `analyze`, `plots`, `reports`, and `pptx`. Use `--pdf-engine typst` (or `--pdf-engine auto` to prefer `typst` on `PATH` with fallback to `pdflatex`) to compile PDF reports with the upstream Typst CLI instead of `pdflatex` (default during migration):

```powershell
# Windows (PowerShell)
qpcr-analyze "14-12-2026 - QuantStudio Assay.eds" --stage analyze
qpcr-analyze "14-12-2026 - QuantStudio Assay.eds" --stage plots
```

```bash
# Linux (bash)
qpcr-analyze "14-12-2026 - QuantStudio Assay.eds" --stage analyze
qpcr-analyze "14-12-2026 - QuantStudio Assay.eds" --stage plots
```

### QC Controls, Classification, & Optional Diagnostics

```powershell
# Windows (PowerShell)
qpcr-analyze "14-12-2026 - QuantStudio Assay.eds" `
  --ntc-sample "NTC" --pc-sample "PosCtrl" `
  --classify --low-rox-fraction 0.5 `
  --control-chart --cycle-diagram --specificity
```

```bash
# Linux (bash)
qpcr-analyze "14-12-2026 - QuantStudio Assay.eds" \
  --ntc-sample "NTC" --pc-sample "PosCtrl" \
  --classify --low-rox-fraction 0.5 \
  --control-chart --cycle-diagram --specificity
```

- `--ntc-sample` and `--pc-sample` can be passed multiple times to tag multiple control sample names.
- `--classify` adds operational target classification labels (`NTC clean`, `Low ROX`, `Specific pass`, etc.); it does not verify amplicon sequence identity.

### EDS v1 Cq Source, `.rdml` Cross-Validation, & `qslib` Telemetry

```powershell
# Windows (PowerShell)
qpcr-analyze "14-12-2026 - Legacy V1 Run.eds" --cq-source heuristic
qpcr-analyze "14-12-2026 - Assay.eds" `
  --crossvalidate "14-12-2026 - Assay.rdml" --crossval-tol 1.0 `
  --telemetry on
```

```bash
# Linux (bash)
qpcr-analyze "14-12-2026 - Legacy V1 Run.eds" --cq-source heuristic
qpcr-analyze "14-12-2026 - Assay.eds" \
  --crossvalidate "14-12-2026 - Assay.rdml" --crossval-tol 1.0 \
  --telemetry on
```

- `--cq-source auto` (default) uses vendor `Ct` values in v1.3.x `.eds` files when `FinalAnalysisCompleted` is `"true"`, falling back to the heuristic algorithm otherwise. Use `--cq-source vendor` to require vendor values or `--cq-source heuristic` to force heuristic calculation.
- `--telemetry on` requires `pip install -e ".[telemetry]"`.

### Standard Curve, LoB, LoD, & LoQ Analysis

When an `.eds` or `.rdml` run contains at least 3 distinct standard concentration levels within a `(Oligo_Combination, Annealing_Temp_C, Curve_ID)` group (read from the run file, or from `## Sample Concentrations` in the companion `.md` when omitted from the run file), standard-curve OLS regression and CLSI EP17-A2 LoB/LoD/LoQ run automatically by default:

```powershell
# Windows (PowerShell)
qpcr-analyze "14-12-2026 - Standard Curve Assay.eds"
qpcr-analyze "14-12-2026 - Matrix Comparison.eds" --md "docs/examples/qpcr_standard_curve_notes.example.md"
qpcr-analyze "14-12-2026 - Exploratory LoD.eds" --lod-method probit
qpcr-analyze "14-12-2026 - Standard Curve Assay.eds" --lod-method none
qpcr-analyze "14-12-2026 - Standard Curve Assay.eds" --no-standard-curve
```

```bash
# Linux (bash)
qpcr-analyze "14-12-2026 - Standard Curve Assay.eds"
qpcr-analyze "14-12-2026 - Matrix Comparison.eds" --md "docs/examples/qpcr_standard_curve_notes.example.md"
qpcr-analyze "14-12-2026 - Exploratory LoD.eds" --lod-method probit
qpcr-analyze "14-12-2026 - Standard Curve Assay.eds" --lod-method none
qpcr-analyze "14-12-2026 - Standard Curve Assay.eds" --no-standard-curve
```

- **`Curve_ID` setup**: Use `## Sample Concentrations` with `Sample` (required) and optional `Concentration (<unit>)` (unit once in header, numeric cells like `1e7`), `Curve_ID`, and `Color` / `Colour` columns to separate dilution matrices (e.g., `Water` vs. `Buffer_X`) in the same run.
- **Custom sample colors**: Specify hex colors either in the `Color` / `Colour` column of `## Sample Concentrations` or as `[Sample Name] - [Color: #RRGGBB]` lines in the companion `.md`. Negative (`NTC`) samples default to red hues, and all other samples receive distinct colors automatically.
- **Outputs**: Writes `<stem>_standard_curve.csv` and `<stem>_lod_loq.csv` under `csv/`, `Cq_Comparison_By_Matrix`, `Standard_Curve_<Curve_ID>`, and `LoD_Probit_<Curve_ID>` PNG/SVG plots, and quantitative tables/slides before `QC & Diagnostics`.
- **Optional Probit extra**: `--lod-method probit` or `both` requires `pip install -e ".[probit]"`.

### Non-qPCR Oligo Fluorescence `.eds` Mode

Non-qPCR oligo hybridization / quenching `.eds` acquisitions are auto-detected under `--mode auto` (default), or can be selected explicitly with `--mode oligo-fluorescence`:

```powershell
# Windows (PowerShell)
qpcr-analyze "14-12-2026 - Oligo Hybridization.eds"
qpcr-analyze "14-12-2026 - Oligo Hybridization.eds" --mode oligo-fluorescence --md "docs/examples/oligo_fluorescence_notes.example.md" --xlsx "recipe.xlsx"
```

```bash
# Linux (bash)
qpcr-analyze "14-12-2026 - Oligo Hybridization.eds"
qpcr-analyze "14-12-2026 - Oligo Hybridization.eds" --mode oligo-fluorescence --md "docs/examples/oligo_fluorescence_notes.example.md" --xlsx "recipe.xlsx"
```

Key behavior in `oligo-fluorescence` mode:
- **Generated deliverables**: Annotated per-well CSV & metadata JSON, primary summary & `n=3` replicate-selected summary/comparison CSVs (when applicable), grouped-stage/quenching/plate-QC heatmap plots (PNG & SVG), 16:9 PowerPoint deck, and Markdown/LaTeX/PDF reports.
- **Unsupported flags**: `--pptx`, `--crossvalidate`, `--telemetry on`, and `--cq-source vendor` are rejected with `InputError` in `oligo-fluorescence` mode (and `--mode auto` will not route `--cq-source vendor` into `oligo-fluorescence`).
- **Partial completion**: If an archive yields 0 records or all assigned wells have missing/null fluorescence signals, well CSV and metadata JSON are still written, summary/plots/reports are skipped, and `provenance.json` records `status: "incomplete"` (`PartialOutput`).
