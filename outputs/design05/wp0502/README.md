# WP0502 — Numerical and software audit of mixing rules

## Task
Independent reference implementation + finite-difference, limits, symmetry, units, phi, non-monotone/multi-root, unreachable/boundary and excess-volume checks.

## Inputs
scripts/design05/mix_reference.py; tests/design05

## Run
All results are produced by deterministic scripts under `scripts/design05/` (see docs/design05/DESIGN05_REPRODUCIBILITY.md).

## Outputs in this directory
- `README.md`
- `evidence.csv`
- `limitations.md`
- `result_summary.json`

## Key result
Independent reference module exists; tests cover derivatives, pure limits, exchange symmetry, multiple roots, boundary/unreachable and nominal vs actual phi with V^E.

## Required files
README.md, result_summary.json, evidence.csv, limitations.md (all present).
