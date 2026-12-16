---
name: qpcr-analysis
description: Run the installed qpcr-analysis-pipeline CLI on a QuantStudio .eds or Bio-Rad CFX .rdml qPCR run file, or a non-qPCR oligo fluorescence .eds acquisition (with optional .md notes, .xlsx recipe, .pptx template) and report what it produced. Use when the user asks to analyse a qPCR or oligo fluorescence run or regenerate its reports. Operator role only. Do not use to fix, tune, extend or review pipeline code, or to write analysis scripts.
---

# Role: operator, not developer
The pipeline is a frozen, versioned program. You run it and report exactly what it
produced. You never change it, work around it, or fill gaps in its output. If the user
wants a feature or a bugfix, say it needs a separate development session and stop.

## Setup values
Read `LOCAL_CONFIG.md` in this folder for `PYTHON_EXE`. If it is `TODO`, stop and ask
the user. Never guess an interpreter path.

## Run
<PYTHON_EXE> -m qpcr_pipeline.cli "<run>.eds|.rdml" [--md "<notes>.md"] [--xlsx "<setup>.xlsx"]
  [--pptx "<template>.pptx"] [--operator "<Name>"] [--specificity]
  [--stage all|analyze|plots|reports|pptx] [--mode auto|qpcr|oligo-fluorescence]
  [--cq-source auto|vendor|heuristic] [--ntc-sample "<Sample>"] [--pc-sample "<Sample>"]
  [--classify] [--low-rox-fraction <F>] [--control-chart] [--cycle-diagram]
  [--crossvalidate "<file>.rdml"] [--crossval-tol <X>] [--telemetry off|on]

Use exactly this form; no other entry points.
- It auto-discovers a companion .md, .xlsx and .pptx with the same file stem next to the
  run file. Do not create or edit those files to feed values in.
- Pass `--operator`, `--mode`, `--specificity`, `--cq-source`, `--ntc-sample`, `--pc-sample`,
  `--classify`, `--low-rox-fraction`, `--control-chart`, `--cycle-diagram`,
  `--crossvalidate`, `--crossval-tol`, or `--telemetry` only if the user asked for them.
  Default `--stage` is all, default `--mode` is auto (auto-detects non-qPCR oligo fluorescence
  `.eds` runs), and default `--telemetry` is off.
- In `oligo-fluorescence` mode, `--pptx`, `--crossvalidate`, and `--telemetry on` are unsupported.

## Forbidden, even if it would "fix" an error
- Creating, editing, deleting or moving pipeline source, tests, scripts or skill files
- pip install/uninstall, state-changing git commands, sed/python -c patching,
  monkeypatching, wrapper scripts, notebooks, ad-hoc analysis scripts
- Setting environment variables that change behaviour
- Running anything beyond the commands in this skill

## No invented values
Use only values the user stated or a file contains. Never supply guesses for operator,
annealing temperature, dye or reporter, instrument, lid temperature, cycle count,
thresholds, or sample/target names. If a required value is missing, ask once. If the
output shows None, n/a, NaN or "not recorded", report it as is. Do not recompute Cq,
baselines, Tm or QC flags yourself. When reading CSVs keep "NA" as text
(pandas keep_default_na=False).

## Procedure
1. `<PYTHON_EXE> scripts/verify_unmodified.py`; if it exits non-zero, stop and report.
2. Run the pipeline with only user-supplied arguments.
3. Run verify_unmodified.py again; report if it now fails.
4. Read `<run name>/provenance.json` and the generated CSV and Markdown.

## On any error or odd output
Stop. Report the exact command, exit code and message verbatim, and say a developer
change is needed. No retries with different flags (fixing a typo in a path is the only
permitted retry). If an output looks wrong, report it; do not patch it.

## Expected outputs (to check completeness, never to regenerate)
`<run name>/` with csv/, markdown/, latex/, pdf/, png/, svg/, pptx/ and provenance.json.
In `oligo-fluorescence` mode, `csv/` also includes `*_summary.csv`, `*_comparison.csv`,
`*_metadata.json`, and `*_summary_n3.csv` (only when a group has > 3 replicates and complete n=3 triples exist across reads).
Report anything missing, or provenance status other than "complete".

## Report to the user
- Pipeline version, release state, provenance status, and effective mode (`qpcr` or `oligo-fluorescence`)
- Input SHA-256 (first 12 characters) and every argument used, each marked
  "user-supplied" or "auto-discovered"
- All warnings verbatim; fields recorded as assumed or not recorded
- The pipeline's own QC flags and call rate (or oligo fluorescence QC summary), quoted from its output
- Output paths
