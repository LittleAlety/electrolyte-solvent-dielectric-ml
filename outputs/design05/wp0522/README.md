# WP0522 — New frozen candidate predictions

## Task
Preserve DESIGN-04 frozen candidates; freeze a new pool (external new-DOI protic 4; internal aprotic low-risk 3; protic exp-assisted 2; strong challenge 1) before validation, with model version, intervals, measurement plan and decision rule.

## Inputs
docs/design05/FROZEN_PREDICTIONS.csv; outputs/design05/predictions/FROZEN_PREDICTIONS.csv

## Run
All results are produced by deterministic scripts under `scripts/design05/` (see docs/design05/DESIGN05_REPRODUCIBILITY.md).

## Outputs in this directory
- `README.md`
- `evidence.csv`
- `limitations.md`
- `result_summary.json`

## Key result
10 new candidates (4 external new-DOI + 6 internal); probability calibration NOT_CALIBRATED; measurement plan for 1-point RK1; freeze file written before validation.

## Required files
README.md, result_summary.json, evidence.csv, limitations.md (all present).
