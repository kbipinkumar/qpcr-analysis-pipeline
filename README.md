# qpcr-analysis-pipeline

Unified qPCR and oligo-fluorescence analysis and multi-format reporting pipeline supporting:
- **Bio-Rad CFX384 Gradient `.rdml`** runs (dynamic row-to-temperature mapping, `-d(RFU)/dT` melt peaks, per-condition slides)
- **Applied Biosystems QuantStudio `.eds`** qPCR runs (EDS Spec v2.0.0 JSON & v1.3.2 XML, optional `.rdml` cross-check)
- **Non-qPCR Oligo Fluorescence `.eds`** acquisitions (multi-stage read extraction, plate QC, quenching & `n=3` replicate selection, dual PNG/SVG plots, PPTX, and Markdown/LaTeX/PDF reports)

## Dependencies

### Python (`>= 3.10`)
- **Core runtime** (installed automatically via `pip`): `numpy>=1.24`, `pandas>=2.0`, `openpyxl>=3.1`, `matplotlib>=3.7`, `python-pptx>=0.6.21`, `pypdfium2>=4.0`, `pillow>=10.0`, `scipy>=1.10`
- **Optional extras**:
  - `.[test]`: `pytest>=7.0`
  - `.[telemetry]`: `qslib>=0.15,<0.16` (for `--telemetry on`)
  - `.[probit]`: `statsmodels>=0.14` (for `--lod-method probit|both`)

### External Tools (Windows & Linux)
- **`pdflatex` (default PDF engine, optional)**:
  - **Windows**: MiKTeX or TeX Live
  - **Linux (Debian/Ubuntu)**: `texlive-latex-base` and `texlive-latex-extra`
  - If `pdflatex` is absent, all other deliverables (CSV, PNG/SVG, Markdown, LaTeX, PPTX) still generate and PDF compilation is skipped with a warning.
- **`typst` (opt-in PDF engine via `--pdf-engine typst|auto`)**:
  - Single-binary upstream Typst CLI (e.g. `winget install Typst.Typst` on Windows, `cargo install --locked typst-cli`, or OS package manager). No extra Python packages required.
- **`git`**: Used by `setuptools-scm` for package versioning and by `provenance.json` to record commit/dirty state.
- **Inkscape (optional)**: Generated `.svg` plots use `svg.fonttype = "none"` so text remains editable in Inkscape.

## Installation

Works on **Windows** and **Linux** (Python `>= 3.10`):

```powershell
# Windows (PowerShell)
pip install -e .
```

```bash
# Linux (bash)
pip install -e .
```

If dependencies are already installed in an offline environment, you can pass `--no-build-isolation --no-deps` to `pip install -e .`.

Pre-built release wheels (`.whl`), source distributions (`.tar.gz`), `SHA256SUMS.txt`, and `expected_release.json` are attached to every GitHub Release when a `vX.Y.Z` tag is pushed.

```bash
pip install https://github.com/kbipinkumar/qpcr-analysis-pipeline/releases/download/vX.Y.Z/qpcr_analysis_pipeline-X.Y.Z-py3-none-any.whl
```

Package versions are derived automatically from Git tags (`vX.Y.Z`) via `setuptools-scm` (generating `qpcr_pipeline/_version.py` on build) and live `git describe` in editable checkouts. Create and push a release tag with:

```powershell
git tag -a v0.2.0 -m "Release v0.2.0"
git push origin v0.2.0
```

## Usage

For the full guide—including companion file auto-discovery, output directory layout, and **PowerShell / bash** examples for qPCR and oligo-fluorescence workflows—see [docs/usage.md](docs/usage.md).

Quick start:

```powershell
# Windows (PowerShell)
qpcr-analyze "14-12-2026 - Experiment Title.rdml"
python -m qpcr_pipeline.cli "14-12-2026 - Experiment Title.eds"
```

```bash
# Linux (bash)
qpcr-analyze "14-12-2026 - Experiment Title.rdml"
python -m qpcr_pipeline.cli "14-12-2026 - Experiment Title.eds"
```

Optional overrides:
- `--md <notes.md>`: Companion experiment design markdown
- `--xlsx <setup.xlsx>`: Setup workbook (`Sheet1` reaction recipe)
- `--pptx <template.pptx>`: Template PowerPoint deck
- `--operator <Name>`: Operator override
- `--specificity`: Include `Specificity Assessment` column in summary tables
- `--stage all|analyze|plots|reports|pptx`: Run specific pipeline stage(s)
- `--cq-source auto|vendor|heuristic`: EDS v1 Cq source selection (default `auto`; see below)
- `--ntc-sample <Name>`: Sample name to treat as NTC (repeatable)
- `--pc-sample <Name>`: Sample name to treat as positive control (repeatable)
- `--classify`: Add operational target classification labels to summary outputs
- `--low-rox-fraction <F>`: Flag `Low ROX` when passive reference median `< F * plate median`
- `--control-chart`: Generate positive-vs-negative-control summary chart and slide
- `--cycle-diagram`: Generate schematic PCR thermal protocol diagram and slide
- `--crossvalidate <file.rdml>`: Explicit path to RDML export for cross-validation against `.eds`
- `--crossval-tol <X>`: Max `|ΔCq|` tolerance for `PASS`/`FAIL` cross-validation verdict
- `--telemetry off|on`: Extract optional `qslib` instrument telemetry from `.eds` (requires `pip install -e ".[telemetry]"`, default `off`)
- `--mode auto|qpcr|oligo-fluorescence`: Analysis mode (`auto` detects non-qPCR oligo fluorescence `.eds` acquisitions)
- `--lod-method ep17|probit|both|none`: LoB/LoD/LoQ method when standard curves are present (default `ep17`; `probit`/`both` require `pip install -e ".[probit]"`)
- `--no-standard-curve`: Disable automatic standard-curve and LoB/LoD/LoQ analysis
- `--pdf-engine pdflatex|typst|auto`: PDF report engine (default `pdflatex`; `auto` prefers `typst` on `PATH` and falls back to `pdflatex` with a warning)
- `--version`: Print resolved package version and `git describe` tag

## Target Assignments Matrix (Companion Markdown)

Add an optional `### Target Assignments` (or `#### Target Assignments`) subsection under `## Oligos Combinations Tested` (or `### Oligos Combinations Tested`) to keep the overview table concise for human readers while giving the pipeline a transposed `Component × Target` matrix.

- Supports both numbered (`Target 1`, `Target 2`, `T1`) and **custom `.eds`/`.rdml` target names** (`GAPDH`, `OSTN1_Mut`, `FAM_Assay_A`). Matching order: exact → case-insensitive/trimmed → `Target N` ↔ `TN` alias; unmatched targets stay raw with a warning.
- Supports both trailing parenthetical stock units (`Primer 1 (5 µM)`, `MgCl2 (25 mM)`, `ROX (50X )`, `Polymerase (5 U/µl)`) and leading multipliers/units (`2X SYBR`, `5X Kapa HS buffer`, `25 mM Mg`, `10 mM dNTP`, `50X ROX`).
- Uses exclusion-based classification so arbitrary oligo names work verbatim: standard PCR backbone/diluents (`water`, `template`, `buffer`, `premix`, `dNTP`, `ROX`, `polymerase`) stay in **Table A (Common) / Table B (Variable)** reaction setup recipes and are excluded from `Oligo_Set`, `Oligo_Combination`, and slide subtitles; additives/cofactors/salts (`MgCl2`, `DMSO`, `Betaine`, etc.) are excluded from `Oligo_Set` grouping keys when oligos are present (if a matrix has no oligo rows, active additives are used as the fallback grouping key).
- Emits `*_summary_enriched.csv` (long format for Excel PivotTables) and `*_component_pivot.csv` (wide flattened `<Sample>__<Metric>` columns), plus split Markdown/PDF tables (Table A + Table B, derived final concentrations, and `Oligo_Set` pivot sub-tables) and dynamic PowerPoint summary grids (`1x1`, `1x2`/`2x1`, `2+1`, `2x2`, `quant_per_set`, or flat fallback) with dynamic longest-label legend pills and side-by-side continuation slides for high-replicate dilutions (`> 10` replicates).

## EDS Support & Anti-Fabrication

- **Metadata**: Read strictly from verified archive members (`apldbio/sds/*.xml`, `Manifest.mf`, `summary.json`, `run/run_summary.json`, `setup/plate_setup.json`, `primary/analysis_result.json`). Missing or unrecorded fields are set to `None` (rendered as `"not recorded"` in reports/slides and `"not_recorded"` in `meta["_sources"]`) rather than guessed.
- **Annealing Temperature**: EDS wells use `NaN` (rendered as `"n/a"`) unless an unambiguous cycling collection temperature is present in `tcprotocol.xml`, a single distinct temperature is named in the companion `.md`, or a temperature is supplied explicitly.
- **Vendor-Cq Precedence (`--cq-source`, analysis-affecting)**: For v1.3.x `.eds` files, `--cq-source auto` (default) uses vendor `Ct` values from `apldbio/sds/analysis_result.txt` when `FinalAnalysisCompleted` is `"true"` in `experiment.xml`, and falls back to the heuristic `multicomponentdata.xml` algorithm otherwise. This can alter v1 Cq values relative to heuristic-only runs. Use `--cq-source vendor` to require vendor values or `--cq-source heuristic` to force the heuristic.
- **Vendor QC Flags (v2, analysis-affecting)**: For EDS v2 runs, `Vendor_Amp_Status`, `Vendor_Omitted`, `Vendor_Flags`, `Task`, `Sample_Type`, `Control_Role`, `Control_Role_Source`, `Control_Role_Basis`, and `Vendor_Task` (deprecated alias: `Task` if not `None`, else `Sample_Type`) are recorded in the per-well CSV (`None` renders as an empty cell). Wells with `omitted=true` stay in the CSV but are **excluded from summary statistics** (`Amp %`, mean/SD `Cq`, mean/SD `Tm_C`, and `ΔCq`; excluded count recorded in `provenance.json` `derived.omitted_wells_excluded`). Additional QC flags are emitted for `AMP` without `Cq`, `INCONCLUSIVE` with `Cq`, `bubbleFound=true`, and `NTC` wells with `Cq`.
- **Target Classification (`--classify`, `--low-rox-fraction`)**: Opt-in operational classification (`NTC amplified`, `NTC clean`, `Low ROX`, `Failed`, `Weak / inconclusive`, `Pass with NTC background`, `Specific pass`, `Pass (NTC not assessed)`). Note: classification is **operational only** and does **not** verify product identity (no expected `Tm` is supplied).
- **Heuristic v1 Cq Disclaimer**: The v1 multicomponent baseline/threshold Cq calculation (`EdsAnalysisParams`) is a heuristic re-implementation carried over from commit `70cd665` without a documented derivation and is **not validated against instrument software**.
- See [docs/formats.md](docs/formats.md) for verified archive structures and [docs/NOT_IMPLEMENTED.md](docs/NOT_IMPLEMENTED.md) for out-of-scope features from older notes.

## Provenance

Each run preflights existing stage outputs for file locks (failing fast with `InputError` before overwriting outputs), writes `<output_dir>/provenance.json` provisionally with `status: "incomplete"`, and updates it on completion to `status: "complete"` (or `status: "failed"` with `error` details if an exception occurs; oligo-fluorescence runs that skip summary/report generation due to zero records or missing/null assigned signals also record `status: "incomplete"` with `PartialOutput`). `provenance.json` (`schema_version: 8`) records the pipeline `version`, `source` tree SHA-256 over `qpcr_pipeline/*.py` (excluding generated `_version.py`), `git_tag`/`git_describe`/commit/dirty/`git_diff_sha256` state (logging a `WARNING` on dirty trees), Python/package environment, CLI arguments, SHA-256 hashes and sizes of all inputs (`inputs.run_file_metadata_sources`) and generated outputs, `assumptions` (metadata fields whose source is `cli`, `design_doc`, `assumed`, or `assumed:*`), `derived_fields` (metadata fields with `derived:*` sources), `derived` run parameters (`n_cycles`, `delta_cq_bound_basis`, `cq_source_counts` for `.eds` runs, and `omitted_wells_excluded` for v2 `.eds` runs), active `QCThresholds`, `analysis_params` (`EdsAnalysisParams` for `.eds` runs), deduplicated `warnings`, and any pre-existing `stale_files` left untouched in the output folder. A matching one-line provenance stamp (`Generated by <name> v<version> (<commit7>[-dirty]) — src <tree_sha256[:8]> — input SHA-256 <first 12> — see provenance.json`) is also added to the Markdown/LaTeX reports and the final PowerPoint slide's speaker notes.

## Tests

Install the optional test dependency and run the offline test suite (uses synthetic fixtures generated in `tmp_path`, requires neither `pdflatex` nor network access; example run files are intentionally kept out of the repository):

```powershell
pip install -e ".[test]"
python -m pytest -v
```

To also run the opt-in structural real-data tests against a local directory containing `.eds` files, set `QPCR_EXAMPLE_DATA_DIR`:

```powershell
# Windows (PowerShell)
$env:QPCR_EXAMPLE_DATA_DIR = "C:\path\to\local\eds-dir"
python -m pytest -v tests/test_real_data_optin.py
```

```bash
# Linux (bash)
QPCR_EXAMPLE_DATA_DIR="/path/to/local/eds-dir" python -m pytest -v tests/test_real_data_optin.py
```

Guard tests (`test_eds_characterisation.py`, `test_eds_blank_canary.py`, `test_eds_sentinel_propagation.py`, `test_eds_parameters_wired.py`, `test_no_fabricated_literals.py`, `test_eds_vendor_cq.py`, `test_docs_match_code.py`, `test_check_test_delta.py`) enforce anti-fabrication invariants, parameter wiring, and documentation consistency. GitHub Actions CI (`.github/workflows/tests.yml`) runs `pytest`, skill lint/unit tests, and `scripts/check_test_delta.py` on pull requests, and `.github/CODEOWNERS` assigns review on core parser/QC/test/skill files. Note: `CODEOWNERS` only takes effect when branch protection requiring code-owner review is enabled in GitHub repository settings (alongside CI checks; it cannot be enforced from the repo alone).

## Agent Skills

Two companion agent skills are shipped under `.agents/skills/`:
- **`.agents/skills/qpcr-analysis/` (operator):** Runs the installed `qpcr_pipeline.cli` on `.eds`/`.rdml` files, verifies package integrity via `scripts/verify_unmodified.py`, and reports outputs without modifying code.
- **`.agents/skills/qpcr-pipeline-dev/` (developer):** Guides code/test changes in the repository using `AGENTS.md` and `docs/formats.md`.

### Using the Skills
- **Repo-local discovery:** Cloning the repository exposes `.agents/skills/` automatically to Agents-spec tools.
- **Pure-operator global install:** Copy `.agents/skills/qpcr-analysis/` into your global skills directory (e.g. `~/.agents/skills/qpcr-analysis/` or `~/.gemini/config/skills/qpcr-analysis/`) so you can run analyses from data folders without opening the dev repository.
- **Local configuration (gitignored):** Copy `LOCAL_CONFIG.example.md` to `LOCAL_CONFIG.md` (and `expected_release.example.json` to `expected_release.json` in `qpcr-analysis/`) and fill in your venv Python path and release hash (or download `expected_release.json` from the corresponding GitHub Release). See `.agents/skills/qpcr-analysis/SETUP_NOTES.md` for full instructions.

## LLM Disclosure

LLM-based coding assistants were used to help author, refactor, and document parts of this repository (including tests and the companion agent skills under `.agents/skills/`). The analysis pipeline itself (`qpcr_pipeline`) is entirely deterministic, offline Python and makes no LLM calls at runtime; all code, analytical behavior, and deliverables remain subject to human review, the automated guard/unit test suite, and `provenance.json` tracking.

## Subdirectories & System Boundaries
- `qpcr_pipeline`: [./AGENTS.md#package-layout](./AGENTS.md#package-layout) - Core offline qPCR (`.rdml`, `.eds`) and oligo-fluorescence (`.eds`) parsers, QC/classification/cross-validation metrics, PNG/SVG plotting, 16:9 PPTX assembly, Markdown/LaTeX/PDF reporting, and provenance tracking.
- `scripts`: [./scripts/check_test_delta.py](./scripts/check_test_delta.py) - CI/maintenance utilities (`check_test_delta.py`) enforcing test updates alongside watched parser, parameter, and QC changes.

## Global Invariants
- **Anti-Fabrication & Metadata Provenance**: Metadata fields missing from run archives remain `None` (`"not_recorded"` / `"not_parsed"` in `_sources`), `Task` and `Sample_Type` are never overwritten by CLI role overrides, and heuristic parameters remain isolated in frozen `EdsAnalysisParams` / `QCThresholds` dataclasses (`[qpcr_pipeline/eds_v1_vendor.py:_finalize_sources]`, `[qpcr_pipeline/control_roles.py:apply_cli_control_overrides]`, `[qpcr_pipeline/thresholds.py:QCThresholds]`).
- **Mode & Flag Compatibility**: Oligo-fluorescence mode explicitly rejects `--cq-source vendor`, `--pptx`, `--crossvalidate`, and `--telemetry on` with `InputError`, and `--mode auto` will not bypass `--cq-source vendor` (`[qpcr_pipeline/cli.py:_run]`).
- **Atomic Output & Provenance Lifecycle**: `preflight_output_dirs()` checks for file locks before writing; outputs are written via `atomic_write_text()`, and `provenance.json` (`schema_version=8`) is written provisionally as `"incomplete"` and finalized last as `"complete"`, `"incomplete"` (`PartialOutput`), or `"failed"` (`[qpcr_pipeline/io_utils.py:preflight_output_dirs]`, `[qpcr_pipeline/cli.py:_run]`).
- **Inkscape-Editable Plots**: All plotting modules use the `Agg` backend and `svg.fonttype = "none"` (`[qpcr_pipeline/plotting.py:save_dual]`, `[qpcr_pipeline/oligo_fluor_plotting.py:plt.rcParams]`).

## Global Side Effects
- **Output Artifacts**: Creates `<stem>_rdml/` or `<stem>_eds/` subdirectories (`csv/`, `png/`, `svg/`, `markdown/`, `latex/`, `pdf/`, `pptx/`) and `provenance.json` next to the input file (`[qpcr_pipeline/cli.py:output_dir_for]`, `[qpcr_pipeline/cli.py:_run]`).
- **External Subprocesses**: Invokes `git` for repository version/dirty-state provenance and `pdflatex` (when available) for PDF report compilation (`[qpcr_pipeline/provenance.py:get_pipeline_info]`, `[qpcr_pipeline/report_sections.py:compile_tex_to_pdf]`).

## System Verification
- Run: `pytest`
