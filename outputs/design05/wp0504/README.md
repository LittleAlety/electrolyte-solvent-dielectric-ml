# WP0504 — External independent validation manifests

## Task
Freeze development/calibration/external manifests and audit DOI overlap before new model fitting; never call the historical test set a fresh confirmation set.

## Inputs
design01 dev/test/new; local 165-XML parsed dielectric rows

## Run
All results are produced by deterministic scripts under `scripts/design05/` (see docs/design05/DESIGN05_REPRODUCIBILITY.md).

## Outputs in this directory
- `README.md`
- `development_and_calibration_manifest.csv`
- `evidence.csv`
- `external_candidate_systems.csv`
- `external_curves.csv`
- `external_test_manifest.csv`
- `limitations.md`
- `overlap_audit.json`
- `result_summary.json`

## Key result
13 external systems (5 pairs, 2 DOI; 124 points) from unused DOIs; 0 DOI overlap with historical dev/test/new; calibration uses 4 historical holdout DOIs (not fresh).

## Required files
README.md, result_summary.json, evidence.csv, limitations.md (all present).
