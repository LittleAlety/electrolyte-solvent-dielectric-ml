# WP0521 — Polarizable MD technical recovery

## Task
Audit OpenMM/GROMACS/Tinker/AMOEBA/Drude, parameter tools, licenses, HPC; validate one neutral pure liquid only if criteria met; do not substitute unvalidated force fields.

## Inputs
outputs/design05/wp0521/md_feasibility_audit.json; HPC/software probes

## Run
All results are produced by deterministic scripts under `scripts/design05/` (see docs/design05/DESIGN05_REPRODUCIBILITY.md).

## Outputs in this directory
- `README.md`
- `evidence.csv`
- `limitations.md`
- `md_feasibility_audit.json`
- `result_summary.json`

## Key result
BLOCKED_ENVIRONMENT_INCOMPLETE: OpenMM 8.6.1 local, AM1-BCC unavailable, no polarizable/AMOEBA/Drude FF, prior fixed-charge MD dielectric gate failed; GROMACS 2025/ORCA7/xTB6.7.1 available on HPC but no polarizable parameters.

## Required files
README.md, result_summary.json, evidence.csv, limitations.md (all present).
