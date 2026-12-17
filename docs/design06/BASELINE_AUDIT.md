# DESIGN-06 BASELINE AUDIT (WP01-WP05)

## 1. DESIGN-05 external validation reproduction

- Recomputed `D05-EXT-01..04` from `docs/design05/FROZEN_PREDICTIONS.csv`, `INDEPENDENT_VALIDATION_RESULTS.csv`, external curves:
  - hit 0-point: 0/4 -> 1-point: 2/4; mean |eps-target| 2.4426 -> 0.7965; reproduces 0/4->2/4 and 2.44->0.80: True, True.
  - Per-task supports/calibration-in-support/extrapolation in `outputs/design06/audit/d05_external_recompute.csv`; eta recorded NA (not False).
  - Pool: 13 external systems; only 4 pre-set candidates selected; unselected reasons recorded (pre-set pool size; not outcome-dependent; glycerol/water different stratum + endpoint dT=5K). Targets = round(0.5*(ea+eb),2); tol = max(1.0,0.05*target), primary 1.0.
- Leakage findings in `scripts/design05/design05_design.py`: `_amp_var_prior` (global dev), `_visc_excess_var_prior` and `_visc_log_sigma` (test matched residuals) are not fold-specific; global caches not training-hash keyed; old `wp0522_freeze_validate.py` would overwrite frozen files if rerun (not rerun). DESIGN-06 uses per-fold training-only contexts, no global test cache, no measured mixture phi in zero-point models.

## 2. Old shape benchmark reproduction and method audit

- Stored test means: RK1 b1 0.3371, shape_global b1 0.7525, RK3 b3 0.1151, shape_global b3 0.1239. Independent old-style replication RK1 0.3361, RK3 0.1152 (grid interpolation/mean rounding explains small difference).
- Audit findings: PCHIP `extrapolate=True`; 168 test curves and 355 of 3895 grid points outside measured x range; calibration at grid indices nearest 0.25/0.5/0.75 (mean deviation from nearest measured x 0.030, max 0.150); scoring on interpolated grid, not raw unmeasured points. Calibration indices excluded from scoring in old code, but calibration compositions are not necessarily measured.
- DESIGN-06 main fixes: raw unmeasured original measured point targets; calibration = nearest measured interior point to 0.5/0.25/0.75 excluding target; PCHIP continuous replay uses held-out measured points only, no extrapolation; old gates unchanged. SVD full-curve reconstruction in D05 was an information upper bound, not predictive advantage.

## 3. Identifiability diagnostics (M19-M24)

| model | status | rank_b1 | rank_b2 | rank_b3 | cond_9 | param_err_3 |
|---|---|---:|---:|---:|---:|---:|
| M19 | NOT_IDENTIFIABLE_AT_B<=3_NOISY_RECOVERY | 1 | 1 | 1 | 1.00 | 0.510 |
| M20 | NOT_IDENTIFIABLE_AT_B<=3_RANK_DEFICIENT | 1 | 2 | 3 | 72.48 | 0.622 |
| M21 | NOT_IDENTIFIABLE_AT_B<=3_RANK_DEFICIENT | 1 | 2 | 2 | 12.68 | 0.010 |
| M22 | NOT_IDENTIFIABLE_AT_B<=3_RANK_DEFICIENT | 0 | 0 | 0 | inf | 0.400 |
| M23 | NOT_IDENTIFIABLE_AT_B<=3_RANK_DEFICIENT | 1 | 2 | 3 | 36.00 | 2.488 |
| M24 | NOT_IDENTIFIABLE_AT_B<=3_RANK_DEFICIENT | 0 | 1 | 1 | 1.00 | 0.091 |

- PSD is a constraint only: M20 rank 1 at b=1, 2 at b=2, full at b=3 but 62% parameter error with noise; M22 rank 0; M23 noisy; M19/M21/M24 only run where identifiable (M24 b>=2; M21 b>=2; M19 b>=1). Equations, units, limits, parameter counts, sources/DOIs in `models/association.py` and `MODEL_REGISTRY.csv`.
- Freeze integrity: design04 frozen SHA ok=True, design05 frozen SHA ok=True; historical files untouched.

## 4. Data/split audit

- 368 curves / 124 pairs / 37 DOIs / 5,190 points; duplicate (curve,x) rows 0; interior>=4 all 368; 4,323 main tasks. Graph components 36; fold curve counts [75, 73, 73, 74, 73]; no DOI/pair overlap across folds.
- Secondary folds: {'LODO': 34, 'leave_family': 9, 'leave_pair': 88, 'leave_single_component': 15, 'same_pair_cross_temperature': 330}; pair-disjoint except same-pair cross-T diagnostic.
- Family coverage (aproptic electrolyte-relevant): carbonate 10 curves/2 pairs/1 DOI; ether 142/37/16; nitrile 0/0/0; sulfone 17/10/4.
