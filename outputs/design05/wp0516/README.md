# WP0516 — Temperature transfer

## Task
Epsilon amplitude T dependence, viscosity Arrhenius activation, shape vs amplitude T dependence; separate same-system T interpolation from new-system extrapolation.

## Inputs
outputs/design05/wp0516/*; WP0509 pair_model_dataset; design04 joint data

## Run
All results are produced by deterministic scripts under `scripts/design05/` (see docs/design05/DESIGN05_REPRODUCIBILITY.md).

## Outputs in this directory
- `README.md`
- `amplitude_temperature_transfer.csv`
- `amplitude_temperature_transfer_3T.csv`
- `epsilon_amplitude_T_slopes.csv`
- `evidence.csv`
- `limitations.md`
- `result_summary.json`
- `viscosity_activation_T.csv`

## Key result
181 held-out multi-T curve cases: same-system interpolation MAE 0.262 vs new-system global T model 7.43; epsilon amplitude T slopes and viscosity Ea/ R for multi-T pairs.

## Required files
README.md, result_summary.json, evidence.csv, limitations.md (all present).
