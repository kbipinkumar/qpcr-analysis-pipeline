# qpcr-analysis-pipeline

Unified qPCR analysis and multi-format reporting pipeline supporting:
- **Bio-Rad CFX384 Gradient `.rdml`** runs (dynamic row-to-temperature mapping, `-d(RFU)/dT` melt peaks, per-condition slides)
- **Applied Biosystems QuantStudio `.eds`** runs (EDS Spec v2.0.0 JSON & v1.3.2 XML, optional `.rdml` cross-check)

## Installation

```powershell
pip install -e .
```

## Usage

```powershell
python -m qpcr_pipeline.cli "<Date> - <Experiment Title>.rdml"
# or, if Scripts is on PATH:
qpcr-analyze "<Date> - <Experiment Title>.rdml"
```

Optional overrides:
- `--md <notes.md>`: Companion experiment design markdown
- `--xlsx <setup.xlsx>`: Setup workbook (`Sheet1` reaction recipe)
- `--pptx <template.pptx>`: Template PowerPoint deck
- `--operator <Name>`: Operator override
- `--specificity`: Include `Specificity Assessment` column in summary tables
- `--stage all|analyze|plots|reports|pptx`: Run specific pipeline stage(s)

## Provenance

Each run preflights existing stage outputs for file locks, writes `<output_dir>/provenance.json` provisionally with `status: "incomplete"`, and updates it on completion to `status: "complete"` (or `status: "failed"` with `error` details if an exception occurs). `provenance.json` (`schema_version: 2`) records the pipeline version and git state, Python/package environment, CLI arguments, SHA-256 hashes and sizes of all inputs and generated outputs, `derived` run parameters (`n_cycles` and `delta_cq_bound_basis`), active `QCThresholds`, collected warnings, and any pre-existing stale files left untouched in the output folder. A matching one-line provenance stamp is also added to the Markdown/LaTeX reports and the final PowerPoint slide's speaker notes.

## Tests

Install the optional test dependency and run the offline test suite (uses synthetic fixtures generated in `tmp_path`, requires neither `pdflatex` nor network access; example run files are intentionally kept out of the repository):

```powershell
pip install -e ".[test]"
python -m pytest -v
```

To also run the opt-in structural real-data tests against a local directory containing `.eds` files, set `QPCR_EXAMPLE_DATA_DIR`:

```powershell
$env:QPCR_EXAMPLE_DATA_DIR = "C:\path\to\local\eds-dir"
python -m pytest -v tests/test_real_data_optin.py
```
