> LEGACY, NOT AUTHORITATIVE. Describes an older, different workflow. Do not follow or implement anything here. See docs/formats.md.

> LEGACY, NOT AUTHORITATIVE. Describes an older, different workflow. Do not follow or implement anything here. See docs/formats.md.

# QuantStudio `.eds` & `.rdml` Schema Quick Reference

## 1. EDS Spec v2.0.0 (Design & Analysis v2.x — JSON)
- `summary.json`: Experiment name, `instrumentType`, `blockType`, `runStatus`.
- `run/run_summary.json`: Serial numbers, firmware, `startTime`/`endTime` (epoch ms).
- `setup/run_method.json`: `sampleVolume`, `coverTemperature`, `stages[]` (Hold / PCR `repeat` / Melt `CONTINUOUS` ramp rate & `collectionProfile`).
- `setup/plate_setup.json`: `passiveReference`, `samples[]`, `targets[]`, `wells[]` (`index`, `sampleName`, `targetAssignments[]`). Well index mapping on 384-well plate: `row = chr(65 + idx // 24)`, `col = (idx % 24) + 1`.
- `primary/analysis_result.json`: `wellResults[]` -> `reactionResults[]` -> `amplificationResult` (`rn`, `deltaRn`, `cq`, `ctThreshold`, `ampStatus`, `ampScore`, `cqConf`, `flags`) & `meltResult` (`meltTemperatures`, `derivativeRn`, `derivativeRnTemperatures`, `peaks`). Negative `cq` (`-1.0`) means `Undetermined`.
- `primary/multicomponent_data.json`: `wellData[]` -> `wellIndex`, `bubbleFound`, `dyeData[]` (`dyeName`: reporter/`ROX`, `fluorescences[]`).
- `extensions/am.sc/standard_curve_result.json` (optional secondary analysis): `standardCurves[]` (`targetName`, `dye`, `slope`, `yIntercept`, `r2`, `efficiency`, `quantities`).

## 2. EDS Spec v1.3.2 (v1.x — XML/TXT under `apldbio/sds/`)
- `experiment.xml`, `tcprotocol.xml`, `plate_setup.xml`, `filterdata.xml`, `multicomponentdata.xml`, `meltcuve_result.txt`, `analysis_result.txt`.

## 3. RDML (`rdml_data.xml`)
- Namespace: `http://www.rdml.org`.
- Each `<react id="N">` (1-based well index) contains `<sample id="..."/>` and `<data>` with `<tar id="..."/>`, `<cq>`, `<adp>` (`<cyc>`, `<fluor>`), and `<mdp>` (`<tmp>`, `<fluor>`).
