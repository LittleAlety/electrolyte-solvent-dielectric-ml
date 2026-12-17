# WP0503 — Unified property database

## Task
Recover static permittivity, refractive index, density, viscosity, H^E, V^E, activity, phase/melting/boiling, T/P; distinguish measured/parsed/predicted/simulated and count unique pairs/DOIs.

## Inputs
local 165 ThermoML XMLs; data/dielectric_v04.csv; data/viscosity_v02.csv; data/density_v01.csv; design01-04 derived tables

## Run
All results are produced by deterministic scripts under `scripts/design05/` (see docs/design05/DESIGN05_REPRODUCIBILITY.md).

## Outputs in this directory
- `README.md`
- `dielectric_mixture_binary_rows.csv`
- `evidence.csv`
- `limitations.md`
- `result_summary.json`
- `thermoml_rows_selected.csv.gz`
- `unified_property_catalog.csv`
- `unified_property_summary.json`

## Key result
43,758 parsed rows / 165 XML files; 40,289 selected rows; binary dielectric 4,183 rows / 47 zero-freq DOIs; H^E 412, V^E 130, activity 234, RI 2,482+704 binary rows.

## Required files
README.md, result_summary.json, evidence.csv, limitations.md (all present).
