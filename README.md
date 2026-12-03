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
