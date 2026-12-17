# WP0518 — Distribution shift and probability calibration

## Task
Decompose prior/covariate/conditional shift; compare raw, Platt, isotonic, stratified, prior-reweight, domain-weighted Platt, weighted conformal and distribution-robust intervals using dev/calibration only.

## Inputs
outputs/design05/wp0518/*

## Run
All results are produced by deterministic scripts under `scripts/design05/` (see docs/design05/DESIGN05_REPRODUCIBILITY.md).

## Outputs in this directory
- `README.md`
- `calibration_methods.csv`
- `evidence.csv`
- `limitations.md`
- `result_summary.json`
- `shift_decomposition.json`
- `weighted_conformal.csv`

## Key result
dev fail rate 0.144 vs test 0.443; domain classifier AUC 0.785; raw Brier 0.205, Platt 0.203 ECE 0.199; isotonic Brier 0.184 ECE 0.153; weighted Platt worse (Brier 0.297); no method meets Brier<=0.20 & ECE<=0.10 & slope; weighted conformal under-covers 0.50/0.57 at nominal 0.9/0.8; worst-DOI quantile over-covers with huge width.

## Required files
README.md, result_summary.json, evidence.csv, limitations.md (all present).
