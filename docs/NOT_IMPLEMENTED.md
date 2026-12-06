# Features Not Implemented

The following features were described in older notes, are not part of this pipeline, and are not to be implemented without an explicit request:

- `qslib` telemetry hook
- Standard curves and MIQE efficiency calculations
- Target classification labels (e.g. `"Specific pass"`, `"NTC background"`, `"Low ROX"`)
- PCR Cycle diagram slide
- RDML cross-validation
- Positive-vs-negative-control summary chart
- `--stage check` CLI stage
- `run_pipeline.py` entrypoint with `--eds`, `--rdml`, `--output-dir`, `--no-qslib`, or `--pdf` flags
