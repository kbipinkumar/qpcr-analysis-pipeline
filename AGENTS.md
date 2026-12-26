# AGENTS.md — Guide for AI Agents Maintaining `qpcr-analysis-pipeline`

This repository provides a modular, offline Python pipeline for analyzing Bio-Rad CFX384 gradient `.rdml` and Applied Biosystems QuantStudio `.eds` qPCR runs (as well as non-qPCR oligo fluorescence `.eds` acquisitions) and generating CSV, Markdown, LaTeX, PDF, PNG/SVG, and PowerPoint deliverables.

See [docs/formats.md](docs/formats.md) for the verified `.eds` (v1.3.x XML/TSV & v2.0.0 JSON) and `.rdml` archive schemas, pipeline parser mappings, and extraction gotchas.

## Package Layout

```text
qpcr_pipeline/
├── cli.py            # Entry point (`qpcr-analyze` / `python -m qpcr_pipeline.cli`), auto-discovery, stage dispatch
├── cli_args.py       # Argument parser (`build_arg_parser`) and logging helpers
├── design_parser.py  # Parses `<Date> - <Experiment Title>.md` and `.xlsx` Sheet1 setup recipes
├── rdml_parser.py    # Bio-Rad CFX384 .rdml XML parser, dynamic row-to-temp mapping, -d(RFU)/dT melt peaks
├── eds_parser.py     # QuantStudio / ViiA7 .eds entry-point dispatcher (Spec v2.0.0 & v1.3.x)
├── eds_params.py     # Frozen `EdsAnalysisParams` dataclass and `DEFAULT_EDS_PARAMS`
├── eds_v1_parser.py  # QuantStudio / SDS v1.3.x .eds parser
├── eds_v1_vendor.py  # v1.3.x vendor table parsers (`analysis_result.txt`, `meltcuve_result.txt`)
├── eds_v1_heuristic.py # v1.3.x heuristic Cq and melt peak extraction
├── eds_v2_parser.py  # QuantStudio v2.0.0 JSON .eds parser
├── oligo_fluor_parser.py    # Non-qPCR oligo fluorescence .eds dispatcher & v2 JSON parser
├── oligo_fluor_v2_helpers.py # v2 container validation, classification, and read-stage helpers
├── oligo_fluor_v1_parser.py # Non-qPCR oligo fluorescence v1.3.x XML parser
├── oligo_fluor_metrics.py   # Oligo fluorescence QC, replicate stats, quenching, n=3 selection
├── oligo_fluor_plotting.py  # Oligo fluorescence dual PNG/SVG plots & QC heatmaps
├── oligo_fluor_pptx.py      # Oligo fluorescence 16:9 PowerPoint deck builder
├── oligo_fluor_reports.py   # Oligo fluorescence Markdown, LaTeX, and PDF report builder
├── oligo_fluor_pipeline.py  # End-to-end orchestration for oligo fluorescence mode
├── control_roles.py  # Control role mapping (`ntc`, `positive`, `standard`, `sample`, `unknown`) & CLI overrides
├── qc_metrics.py     # Cq_Adj, Amp %, ΔCq, summary aggregation, replicate variation QC flags
├── standard_curve.py # Standard-curve concentration merging, Curve_ID resolution, OLS & back-calculation
├── lod_loq.py        # CLSI EP17-A2 LoB/LoD/LoQ and optional Probit LoD
├── quant_plotting.py # Standard-curve and LoD/hit-rate dual PNG/SVG plots
├── quant_sections.py # Quantitative Markdown, LaTeX, and PPTX table/figure sections
├── classification.py # Opt-in operational target classification (`--classify`, `--low-rox-fraction`)
├── plotting.py       # Dual 240-DPI PNG and Inkscape-editable SVG (`svg.fonttype = "none"`) plots
├── control_chart.py  # Opt-in positive-vs-negative-control summary chart (`--control-chart`)
├── protocol_model.py # Thermal protocol model extraction for `.eds` and `.rdml`
├── cycle_diagram.py  # Default-enabled schematic PCR cycle diagram (opt out with `--no-cycle-diagram`)
├── crossvalidation.py# Opt-in EDS-vs-RDML cross-validation (`--crossvalidate`, `--crossval-tol`)
├── telemetry.py      # Opt-in `qslib` instrument telemetry (`--telemetry on`)
├── layout_params.py  # Cosmetic-only `LayoutParams` frozen dataclass
├── report_sections.py# Markdown/LaTeX section helpers and `pdflatex` compilation
├── report_writer.py  # Markdown, LaTeX, and `pdflatex` PDF generation
├── pptx_helpers.py   # PowerPoint slide helpers and well/summary table builders
├── pptx_builder.py   # Standardized 16:9 PowerPoint deck builder
├── thresholds.py     # Frozen `QCThresholds` dataclass and `DEFAULT_THRESHOLDS`
├── errors.py         # `InputError` exception for user-fixable input/output errors
├── io_utils.py       # Atomic file writing and preflight writability checks
└── provenance.py     # Run provenance hashing, source-tree hash, and `provenance.json`
```

## Design Invariants (Do Not Break)

1. **No Hardcoded Plate Rows or Sample Counts**:
   - Populated rows vary by run; `rdml_parser.py` must derive populated rows dynamically from `react` IDs and map them to annealing temperatures from `.md` or `<gradient>` bounds.
   - Support 1 or more samples per oligo/target using `get_sample_color_map()` (not hardcoded two-allele assumptions).
2. **Dynamic Setup Recipe**:
   - Extract `Sheet1` from the companion `.xlsx` dynamically, including the total reaction volume (do not hardcode `10 µL`).
3. **Summary Table Columns**:
   - Default 6 columns: `Oligo`, `Temp`, `Template`, `Amp %`, `Cq (Mean ± SD)`, `Melt Curve Analysis`.
   - Include `Specificity Assessment` **only** when `--specificity` is passed or explicitly requested in `.md`.
4. **Slide & Report Structure**:
   - **Title Slide**: Parse `<Date> - <Experiment Title>` from the filename stem; `<Experiment Title>` is the main title and `<Date>` is the sub-header (no footer on Slide 1).
   - **Slide 2**: Structured full-height 2-column cards (`Run & Assay Metadata`, `Oligo Combinations & Temperature` with tight `0.36"` header row; `Temperature (gradient)` for multi-temp runs; 2-column list inside the right card at `≥ 8.5 pt` when `> 16` targets) + bottom summary banner.
   - **Slide 3 (`Thermal Protocol & Detection Settings`)**: Schematic PCR cycle diagram (generated by default; opt out with `--no-cycle-diagram`) paired with the `Thermal & Detection Settings` table (or the settings table alone when no diagram is present).
   - **Individual Target + Temp Slides**: `<Oligo> - <Temp>.0 °C (Row <Row>)` for gradient non-quantitative runs (`is_gradient and not quant_active`), or `<Oligo> - <Temp>.0 °C` for non-gradient and quantitative runs, with side-by-side Amplification & Melt Peak (`60–95 °C`) and right-side rounded-pill legend badges (compacted to 2 columns above `y = 4.15"` when `> 4` templates). Non-quantitative runs (`≤ 15` replicates) show the well-wise replicate table; quantitative runs (or `> 15` replicates) show a concise 6-column overview table (`Sample`, `Role`, `Amp (n/N)`, `Mean Cq ± SD`, `%CV`, `Melt Peak (Tm °C)`) followed by dedicated per-sample detail slides with individual amp/melt curves and replicate tables.
   - **Final Slide & Final Report Section (`QC & Diagnostics`)**: Summarize call rate and explicitly call out wide replicate variation (`SD_Cq >= 1.0`, `CV >= 5%`, `Tm SD > 1.5 °C`, or partial dropouts) with well IDs.
   - **Footers (Slides 2+)**: Left = `<Date>`, Center = `Operator: <Name>`, Right = Slide Number.
5. **Inkscape SVG & LaTeX Margins**:
   - Keep `plt.rcParams["svg.fonttype"] = "none"` so SVGs remain text-editable in Inkscape.
   - Wrap long LaTeX metadata values with `p{...}` and use `\footnotesize` + `@{}l...{}` on recipe tables to prevent margin overflow.
6. **Hardening & Provenance**:
   - No silent fallbacks: every fallback logs a WARNING and is recorded in provenance.
   - All QC thresholds live in `thresholds.py`.
   - ΔCq lower bounds use the run's cycle count; `undetermined_cq` is display-only.
   - Preflight writability before generating outputs; provenance status is incomplete, complete or failed.
   - Provenance includes a source-tree hash.
   - Example data and instrument run files are never committed.
   - Never include proprietary or run-specific information (actual oligo/primer/probe names, proprietary reagent/buffer/mix names, sample IDs, or run filenames) in PR titles, PR descriptions, commit messages, or review replies; always substitute generic placeholders (e.g., `Primer 1 (5 µM)`, `2X Master Mix`, `5X Buffer`, `Additive (25 mM)`).
   - Every run writes `provenance.json` last.
7. **Anti-Fabrication & Parameter Hygiene**:
   - **No invented data.** Every metadata value is read from the file, supplied by the user, derived (formula recorded in `_sources`) or `None` plus a WARNING; plausible defaults are never allowed; missing required structure raises `InputError`.
   - `Task` and `Sample_Type` are raw file labels: never defaulted, never overwritten by CLI; `Control_Role` is the normalised interpretation.
   - Analysis constants live in `EdsAnalysisParams` / `QCThresholds`; descriptive strings are generated from them; never tune constants against example data.
   - Constants are never copied from documents or notes into code without a documented derivation or reference.
   - Do not read or implement from `docs/legacy/`.
   - Do not remove or rename helpers, metadata keys or tests without listing them in the commit message.
   - Parser changes must include test changes; run the full suite before every commit.
   - The only supported entry points are `python -m qpcr_pipeline.cli` and `qpcr-analyze`; do not add alternative scripts.
   - Before finishing, report every literal and default you introduced (value, reason, source).

## Development & Verification (Windows)

- Editable install: `pip install -e . --no-build-isolation --no-deps`
- Versioning: Git tags (`vX.Y.Z`) via `setuptools-scm` (`_version.py`, gitignored) + live `git describe` in `provenance.py`.
- Test CLI: `python -m qpcr_pipeline.cli "<path-to-run>.rdml"`
- Visually verify generated PDF pages with `pypdfium2` + image inspection after layout changes.
- Keep modules focused and under ~350 lines each.

## CodeGraph

This project has a CodeGraph MCP server configured. CodeGraph is a tree-sitter
knowledge graph of every symbol, edge, and file in the workspace. Reads are
sub-millisecond and return structural information grep cannot.

### When to prefer codegraph

Use codegraph for **structural** questions — what calls what, what would
break, where is X defined, what is X's signature. Use native grep/read only
for literal text queries.

| Question | Tool |
|---|---|
| "Where is X defined?" | `codegraph_search` |
| "What calls Y?" | `codegraph_callers` |
| "What does Y call?" | `codegraph_callees` |
| "What would break if I changed Z?" | `codegraph_impact` |
| "Show me Y's signature / source" | `codegraph_node` |
| "Give me focused context for a task" | `codegraph_context` |
| "What files exist under path/" | `codegraph_files` |
| "Is the index healthy?" | `codegraph_status` |

### Rules of thumb

- **Trust codegraph results.** They come from a full AST parse. Do NOT
  re-verify with grep.
- **Don't grep first** when looking up a symbol by name.
- **`codegraph_context` is one call** — don't chain search + node yourself.