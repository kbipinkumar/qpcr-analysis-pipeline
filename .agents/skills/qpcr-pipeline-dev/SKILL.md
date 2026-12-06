---
name: qpcr-pipeline-dev
description: Only when the user explicitly asks to change, fix, extend or review the qpcr-analysis-pipeline source code. Not for running analyses.
---

# `qpcr-analysis-pipeline` Development Guide

Read `AGENTS.md` and `docs/formats.md` in the repository first; they are the single source of truth for layout, algorithms, and file formats. Obtain the repository path from `LOCAL_CONFIG.md` in this folder.

## Rules
- **No invented data:** Every metadata value comes from the file, the user, a documented derivation, or `None` plus a `WARNING`.
- **Parameter hygiene:** Analysis constants live in `EdsAnalysisParams` / `QCThresholds`. Never copy constants from skills, notes, or `docs/legacy/`, and never tune against example data.
- **Tests & commits:** Parser changes require test changes. Run the full test suite (`python -m pytest -q`) before every commit.
- **Repository hygiene:** Never commit `Example data/`, `*.eds`, `*.rdml`, or derived outputs.
- **Git safety:** Never create, move, or push tags. Push only when the user explicitly says so in this session.
- **Transparency:** Do not remove or rename helpers, metadata keys, or tests without listing them. In your final report, list every literal or default you introduced.
- **Scope:** Do not run analyses on real runs as part of development unless asked; use synthetic fixtures.
