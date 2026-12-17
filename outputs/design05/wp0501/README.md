# WP0501 — Historical formula-error impact tracking and corrected tables

## Task
Trace every DESIGN-03 file/figure/conclusion/gate affected by the x/phi derivative error; produce corrected precision/design/gate tables without modifying historical files.

## Inputs
outputs/design04/audit/*; outputs/design04/error_theory/corrected_*; outputs/design01/*

## Run
All results are produced by deterministic scripts under `scripts/design05/` (see docs/design05/DESIGN05_REPRODUCIBILITY.md).

## Outputs in this directory
- `HISTORICAL_FORMULA_IMPACT_MAP.csv`
- `README.md`
- `corrected_design_results.csv`
- `corrected_gate_comparison.csv`
- `corrected_task_precision_requirements.csv`
- `evidence.csv`
- `limitations.md`
- `result_summary.json`

## Key result
19 impact rows (8 critical); 8,685 corrected precision rows; 5,211 corrected design rows; 0 historical statuses changed.

## Required files
README.md, result_summary.json, evidence.csv, limitations.md (all present).
