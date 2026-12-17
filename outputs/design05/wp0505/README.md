# WP0505 — Amplitude-shape decomposition

## Task
E=eps_mix-F_ref; try A*s(x) with fixed symmetric, RK, low-rank, family-shared, independent shapes; compare quality and same-budget identifiability.

## Inputs
dev 149 curves; test 205 curves; external 12 curves; outputs/design05/wp0505/*

## Run
All results are produced by deterministic scripts under `scripts/design05/` (see docs/design05/DESIGN05_REPRODUCIBILITY.md).

## Outputs in this directory
- `README.md`
- `amplitude_shape_benchmark.csv`
- `amplitude_shape_summary.csv`
- `evidence.csv`
- `limitations.md`
- `result_summary.json`
- `shape_vs_classical_contrasts.csv`
- `shape_vs_rk_contrasts.csv`

## Key result
Reference rule on dev = vol_linear; dev SVD mode1 explains 97.7% variance; K=3 test R2=0.998. Same-budget: shape_global worse than RK1 (+123% RMSE at 1pt) and RK3 (+7.7% at 3pt), CIs exclude 0. D5-G1 PARTIAL (low-dim yes, same-budget improvement no).

## Required files
README.md, result_summary.json, evidence.csv, limitations.md (all present).
