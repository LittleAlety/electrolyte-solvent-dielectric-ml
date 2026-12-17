# WP0520 — Experiment-assisted multiproperty design program

## Task
Extend design program with measurement budget/cost, EVSI for epsilon/viscosity measurement site, calibrated-probability flag, explicit states, recommended next measurement, AD and rejection reason.

## Inputs
scripts/design05/design05_design.py; outputs/design05/wp0520/demo_assisted.json

## Run
All results are produced by deterministic scripts under `scripts/design05/` (see docs/design05/DESIGN05_REPRODUCIBILITY.md).

## Outputs in this directory
- `README.md`
- `demo_assisted.json`
- `evidence.csv`
- `limitations.md`
- `result_summary.json`

## Key result
CLI/API runs; returns raw probability with NOT_CALIBRATED flag, EVSI-ranked next measurement (property/x/cost), states; demo aprotic matched system INFORMATION_SUFFICIENT with EIV ~2.3e-6; no arbitrary weighted score.

## Required files
README.md, result_summary.json, evidence.csv, limitations.md (all present).
