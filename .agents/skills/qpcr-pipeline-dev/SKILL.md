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
- **No proprietary info in git/PRs:** Never include proprietary or run-specific information (actual oligo/primer/probe names, proprietary reagent/buffer/mix names, sample IDs, or run filenames) in PR titles, PR descriptions, commit messages, or review replies; always substitute generic placeholders (e.g., `Primer 1 (5 µM)`, `2X Master Mix`, `5X Buffer`, `Additive (25 mM)`).
- **Git safety:** Never create, move, or push tags. Push only when the user explicitly says so in this session.
- **Transparency:** Do not remove or rename helpers, metadata keys, or tests without listing them. In your final report, list every literal or default you introduced.
- **Oligo fluorescence workflow:** Non-qPCR `.eds` acquisitions are handled by `oligo_fluor_*.py` (`--mode auto|qpcr|oligo-fluorescence`). Keep the same no-invention rules (no fallback baseline if `"Oligo"` is absent, no cross-well dye fallback, negative quencher descriptions excluded), keep modules `<= ~350` lines, and preserve Inkscape-editable SVG output.
- **Skills:** Run `.agents/skills/qpcr-analysis/scripts/lint_skills.py` after any skill update.
- **Scope:** Do not run analyses on real runs as part of development unless asked; use synthetic fixtures.
