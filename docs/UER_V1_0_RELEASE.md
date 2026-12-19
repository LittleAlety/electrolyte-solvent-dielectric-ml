# UER v1.0 — Reproducible Software Research Version

Date: 2026-12-19. Branch: `research/uer-v1.0` (base `86dd0e14`).

This document describes the **reproducible software/research version** built in
the unified repository. It is **not** a claim that all scientific questions are
closed: independent validation, wet-lab experiments and liquid-state MD remain
open (see `registry/status/RESEARCH_STATE.json` and the gate table).

## What is in the release

### Unified infrastructure (`src/uer/`)
| Module | Purpose |
| --- | --- |
| `paths.py`, `backends.py` | workspace-relative asset resolution + lazy adapters (unchanged) |
| `classification.py` | WP-free scientific classification; historical migrated layers exempt (rule 4.1) |
| `registry.py` | minimal relational asset registry (CSV: ASSET / DATA_LINEAGE / WP_ASSET_LINKS) |
| `contracts.py` | physical contracts: identity, electronic state parity, units, composition, conditions, admission |
| `lineage.py` | lineage DAG: topo order, descendants, invalidation propagation |
| `interfaces.py` | unified adapters: quantum/MD/feature-panel/ML/uncertainty |
| `hpc.py` | HPC job ledger: input-sha dedupe, restart chain, 12 required fields |

### Registries (`registry/`)
- `work_packages/` — 130-WP register + dependency graph (acyclic), mirrored from
  `00_project_management/work_packages/`.
- `ASSET_REGISTRY.csv` — 79 assets (A v1.0/v1.1 exports, frozen handoff,
  normalized ThermoML/identity layers, ORCA calculation state, OPEN RESEARCH 2.4
  evidence, UER evidence). 0 canonical-path errors, 0 hash mismatches.
- `DATA_LINEAGE.csv`, `WP_ASSET_LINKS.csv`.
- `status/` — RESEARCH_STATE, ACTIVE/BLOCKED tasks, budgets, risk, gates,
  decisions (lightweight mirror of `00_project_management/`).

### Data layers (external workspace)
- `06_data/02_标准化数据/thermoml/` — normalized dielectric/viscosity/density
  (admission: liquid + static + 293.15–303.15 K + non-null).
- `06_data/02_标准化数据/molecular_identity/` — 364 molecules / 401 microstates /
  556 source-map rows (A23 isolated, NMA separated).
- `06_data/04_冻结研究面板/panel_dielectric_static_293_303K_v1.csv` — 100 molecules.
- `07_runs/00_作业索引/CALCULATION_STATE_ORCA.csv` — 178 ORCA ledger rows.

### Zero-compute analyses (scripts/unified/)
Inventory, method comparison, gap redundancy, source/family mix, physical
information bundle, decision bundle, environment bundle, independent-validation
audit, liquid bundle, theory integration, model/error inventory, sufficiency/cost.

### Evidence (external workspace)
`08_evidence/06_独立审计与历史复验/UER_v1/` — 33 files + `EVIDENCE_REGISTER.csv`
(32 entries UER-EV-001..032).

## Verification

```shell
python -m pytest tests/unified -q -p no:cacheprovider   # 148 passed
```

Historical re-acceptance: `UER_HISTORICAL_FIX_AUDIT.json` 11/11 checks pass.
Contract validation on A v1.0 export: 401 microstates 0 errors, 70 features 0
target-contaminated, 6975 eligible all QC-A.

## Status boundaries (do not overclaim)

- CR-H1 NOT_ESTIMABLE; H801 FAIL; H804 PARTIAL; Li specificity and many-body
  NOT_IDENTIFIABLE; reduction axis NOT_ESTABLISHED.
- Independent validation NOT_TESTED; wet-lab BLOCKED_RESOURCE; liquid MD
  BLOCKED_RESOURCE (no qualifying force field); high-cost calculations not
  authorized.
- UER v1.0 is a reproducible software research version; Q1–Q5 remain open.
