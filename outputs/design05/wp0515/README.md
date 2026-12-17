# WP0515 — Viscosity and excess activation free energy

## Task
Compare log-linear, G-N, Eyring-type and ML viscosity models; define excess activation free energy with unified V_m/T; test link to dielectric non-ideality.

## Inputs
design04 viscosity benchmark; joint_property_dataset; outputs/design05/wp0515/*

## Run
All results are produced by deterministic scripts under `scripts/design05/` (see docs/design05/DESIGN05_REPRODUCIBILITY.md).

## Outputs in this directory
- `README.md`
- `evidence.csv`
- `excess_activation_vs_dielectric_correlation.csv`
- `limitations.md`
- `result_summary.json`
- `viscosity_model_benchmark.csv`

## Key result
Matched Tier A/B 24 systems; held-out log-MAE GBM 0.068 / RF 0.074 / Arrhenius 0.166; excess activation correlation overall 0.108 CI [-0.17,0.89], stratum-centered -0.142 CI [-0.30,0.76] -> H506 NOT_SUPPORTED; only 3 DOI clusters.

## Required files
README.md, result_summary.json, evidence.csv, limitations.md (all present).
