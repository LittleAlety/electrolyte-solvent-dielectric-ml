# WP0519 — Information insufficiency and abstention decision states

## Task
Explicit states INFORMATION_SUFFICIENT, ADDITIONAL_MEASUREMENT_REQUIRED, MODEL_OUT_OF_DOMAIN, TARGET_UNREACHABLE, INSUFFICIENT_INFORMATION; report coverage and reliability.

## Inputs
outputs/design05/wp0519/*; design04 task_uncertainty

## Run
All results are produced by deterministic scripts under `scripts/design05/` (see docs/design05/DESIGN05_REPRODUCIBILITY.md).

## Outputs in this directory
- `README.md`
- `evidence.csv`
- `limitations.md`
- `result_summary.json`
- `state_summary.csv`
- `task_states.csv`
- `threshold_sweep.csv`

## Key result
Budget 0: 43.3% INFORMATION_SUFFICIENT but hit 0.645; budget 1: 74.6% sufficient hit 0.934 (passes 50% coverage/90% hit); budget 3: 74.6% hit 1.000; TARGET_UNREACHABLE 15.5%; OOD 9.8%.

## Required files
README.md, result_summary.json, evidence.csv, limitations.md (all present).
