# WP0509 — Low-cost molecular-pair descriptors

## Task
HBD/HBA match, dipole/polarizability, size, charge/ESP proxies, flexibility, contact capability; all generated without target mixture epsilon.

## Inputs
RDKit descriptors/Gasteiger charges; Repo-A union360 GFN2/ORCA descriptors

## Run
All results are produced by deterministic scripts under `scripts/design05/` (see docs/design05/DESIGN05_REPRODUCIBILITY.md).

## Outputs in this directory
- `README.md`
- `evidence.csv`
- `limitations.md`
- `pair_descriptors.csv`
- `pair_model_dataset.csv`
- `result_summary.json`

## Key result
Pair descriptor table for 366 curve rows; GFN2 dipole coverage 84/366, polarizability 52/366, legal-Li 236/366; coverage-limited.

## Required files
README.md, result_summary.json, evidence.csv, limitations.md (all present).
