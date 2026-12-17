# WP0507 — Single-point measurement identifiability

## Task
Under E=A s(x) + noise, Var(Ahat)=sigma^2/s(x_m)^2; extend to multi-parameter, heteroscedastic, endpoint-error and model/shape uncertainty; compare midpoint/fixed grid/D-optimal/target-loss.

## Inputs
outputs/design05/wp0517/*; wp0507/*

## Run
All results are produced by deterministic scripts under `scripts/design05/` (see docs/design05/DESIGN05_REPRODUCIBILITY.md).

## Outputs in this directory
- `README.md`
- `endpoint_error_robustness.csv`
- `evidence.csv`
- `identifiability_profiles.csv`
- `limitations.md`
- `midpoint_vs_optimal.csv`
- `multipoint_design.csv`
- `multipoint_design_summary.csv`
- `result_summary.json`
- `single_point_scan.csv`
- `single_point_scan_summary.csv`

## Key result
Dev s1 argmax x=0.35 vs midpoint 0.5: midpoint test mean RMSE 0.7525 vs opt 0.7766, delta +0.024 CI [0.001,0.054] -> midpoint equivalent/better; D5-G2 PASS_NEGATIVE_EQUIVALENT. 3-point D-opt [0.15,0.5,0.85] mean RMSE 0.0987 vs fixed 0.1239 (test; exploratory, no CI).

## Required files
README.md, result_summary.json, evidence.csv, limitations.md (all present).
