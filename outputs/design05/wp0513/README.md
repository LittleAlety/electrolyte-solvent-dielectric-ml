# WP0513 — Excess thermodynamics database

## Task
Recover H^E, V^E, G^E/activity, phase equilibrium; match to dielectric by identity/T/P/composition with explicit match tiers.

## Inputs
outputs/design05/wp0513/*; parsed ThermoML

## Run
All results are produced by deterministic scripts under `scripts/design05/` (see docs/design05/DESIGN05_REPRODUCIBILITY.md).

## Outputs in this directory
- `README.md`
- `evidence.csv`
- `excess_and_thermo_binary_rows.csv`
- `excess_thermo_database_summary.csv`
- `limitations.md`
- `matched_thermo_dielectric_exact.csv`
- `matched_thermo_dielectric_pairT_diffDOI.csv`
- `neutral_binary_thermo_summary.csv`
- `result_summary.json`
- `thermo_dielectric_matches.csv`

## Key result
H^E 412 rows/2 DOI/12 pairs; V^E 130/1 DOI/2 pairs; activity 234/2 DOI/3 pairs; RI 2,219 neutral rows; exact DOI/pair/T excess matches to dielectric: 0; B-tier H^E 2; RI exact 41.

## Required files
README.md, result_summary.json, evidence.csv, limitations.md (all present).
