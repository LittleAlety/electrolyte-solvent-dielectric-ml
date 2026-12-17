# WP0510 — Molecular-pair xTB pilot

## Task
6 systems x AA/AB/BB x 2 rigid orientations; RDKit ETKDG/MMFF geometries; GFN2-xTB single points on HPC; interaction energy = dimer - monomers.

## Inputs
outputs/design05/wp0510/*; HPC job 5180807/5180839

## Run
All results are produced by deterministic scripts under `scripts/design05/` (see docs/design05/DESIGN05_REPRODUCIBILITY.md).

## Outputs in this directory
- `README.md`
- `d05xtb.tgz`
- `evidence.csv`
- `limitations.md`
- `result_summary.json`
- `run_xtb_pilot.sh`
- `xtb_interaction_results.csv`
- `xtb_interaction_summary.csv`
- `xtb_job_manifest.csv`
- `xtb_results.csv`

## Key result
6 systems, 60 xTB single points completed (ORCA7/xTB6.7.1/HPC available); rigid orientation pilot has strained/repulsive artifacts; AB vs A1 correlation -0.977 driven by a geometry outlier, not interpretable.

## Required files
README.md, result_summary.json, evidence.csv, limitations.md (all present).
