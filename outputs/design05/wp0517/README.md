# WP0517 — Cross-scale information-level ablation

## Task
L0 structure, L1 static electronic, L2 polarization, L3 legal local coordination, L4 pair interactions, L5 thermodynamics (not identifiable), L6 single measurement, L7 converged liquid simulation (blocked); common systems/folds/models.

## Inputs
outputs/design05/wp0517/*; outputs/design05/wp0509/*

## Run
All results are produced by deterministic scripts under `scripts/design05/` (see docs/design05/DESIGN05_REPRODUCIBILITY.md).

## Outputs in this directory
- `README.md`
- `cross_scale_contrasts.csv`
- `cross_scale_mixture_benchmark.csv`
- `evidence.csv`
- `limitations.md`
- `result_summary.json`

## Key result
Amplitude A1 test Ridge R2: L0 -0.036, L1 -0.208, L2 -0.524, L3 -0.420, L4 -1.169; L4 vs L0 MAE +8.00 CI [4.05,11.60]; pair descriptors worsen zero-shot amplitude. L5/L7 blocked; L6 midpoint adequate.

## Required files
README.md, result_summary.json, evidence.csv, limitations.md (all present).
