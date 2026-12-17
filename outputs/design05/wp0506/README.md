# WP0506 — Effective information dimension

## Task
SVD/fPCA low-rank curve analysis with independent test/external verification; evaluate reconstruction rather than training variance only.

## Inputs
outputs/design05/wp0505/result_summary.json; wp0506/*

## Run
All results are produced by deterministic scripts under `scripts/design05/` (see docs/design05/DESIGN05_REPRODUCIBILITY.md).

## Outputs in this directory
- `README.md`
- `effective_dimension.csv`
- `evidence.csv`
- `limitations.md`
- `result_summary.json`
- `svd_variance.csv`

## Key result
Dev K1 97.7%; test reconstruction with dev K=3 R2 vs mean 0.9985; external 0.844; effective rank <=3.

## Required files
README.md, result_summary.json, evidence.csv, limitations.md (all present).
