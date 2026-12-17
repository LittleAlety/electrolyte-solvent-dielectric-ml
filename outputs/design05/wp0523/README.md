# WP0523 — Independent validation of frozen candidates (0 vs 1 point)

## Task
Score frozen candidates on new external DOI curves and historical matched systems; compare 0-point vs 1-point experiment-assisted design; report evidence grade.

## Inputs
docs/design05/INDEPENDENT_VALIDATION_RESULTS.csv

## Run
All results are produced by deterministic scripts under `scripts/design05/` (see docs/design05/DESIGN05_REPRODUCIBILITY.md).

## Outputs in this directory
- `README.md`
- `evidence.csv`
- `limitations.md`
- `result_summary.json`
- `validation_results.csv`

## Key result
External new DOI (4 candidates): 0-pt hit 0.00, 1-pt hit 0.50; mean |eps error| 2.44 -> 0.80. Internal (6): 0-pt hit_both 0.50, 1-pt 0.667. D5-G8 PASS; D5-G9 PARTIAL (new external evidence, not prospective).

## Required files
README.md, result_summary.json, evidence.csv, limitations.md (all present).
