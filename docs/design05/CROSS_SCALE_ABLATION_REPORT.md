# CROSS-SCALE ABLATION REPORT (WP0517)

- Date 2026-12-17; script `scripts/design05/wp0509_pair_crossscale.py`.
- Common samples = 366 curve systems (dev 149, test 205, external 12); common targets = shape amplitude coefficients A1-A3; common models Ridge and Random Forest; dev train, historical test and new external evaluation; no target mixture information in features.

## 1. Information levels

| level | information | status |
|---|---|---|
| L0 structure | RDKit molecular descriptors (MW/TPSA/HBD/HBA/RotB/rings/Fsp3/LogP/heavy), stratum, T, endpoint contrast | evaluated |
| L1 static electronic | L0 + GFN2/ORCA dipole, HOMO/LUMO gap | evaluated (coverage limited) |
| L2 polarization | L1 + GFN2/ORCA polarizability | evaluated (coverage limited) |
| L3 legal local coordination | L2 + neutral-donor Li D_orb/D_IP/environment amplitude (156 subset) | evaluated (coverage limited; no salt/ion) |
| L4 pair interactions | L3 + H-bond complementarity, dipole/polarizability products, size/logP/charge contrast | evaluated |
| L5 excess thermodynamics | H^E/V^E/activity | **NOT_IDENTIFIABLE** (WP0513: 0 exact matches) |
| L6 few target measurements | one measured midpoint amplitude | evaluated in WP0507: adequate (D5-G2) |
| L7 converged liquid simulation | MD dielectric/viscosity | **BLOCKED** (WP0521) |

## 2. Results (target A1, test split)

| level | Ridge MAE | Ridge R2 | RF R2 |
|---|---:|---:|---:|
| L0_structure | 9.063 | -0.036 | -0.835 |
| L1_static_electronic | 9.953 | -0.208 | -0.826 |
| L2_polarization | 12.349 | -0.524 | -0.792 |
| L3_coordination | 11.177 | -0.420 | -0.419 |
| L4_pair_interactions | 17.060 | -1.169 | -0.326 |

- All zero-shot R2 are negative; dev/test distribution shift and limited descriptor coverage dominate.
- L4 vs L0 (test, Ridge, A1): ΔMAE = +8.00, 95% CI [4.05, 11.60] (worse). L2 vs L0: +3.29 [1.86, 4.49] (worse); L3 vs L2: -1.17 [-2.10, -0.17] (slight improvement over L2 but still far worse than L0); L1 vs L0: +0.89 [0.34, 1.53] (worse).
- RF shows the same pattern (L4 R2 -0.326, still negative).
- **D5-G3/H508 = FAIL**; pair descriptors and partial electronic descriptors do not add independent value on the mixture target; consistent with DESIGN-04 D4-G5 FAIL.
- L5/L7 are blocked, not estimated with surrogate data; L6 is a measurement budget, not a zero-measurement level.

## 3. Connection to pure-component results

DESIGN-04 A0-A6 pure-component results (D4-G5 FAIL; A6 worse than A0) remain the reference for pure-limit prediction; they are not recomputed here. The mixture-level L0-L4 ablation does not repair that negative result.

## 4. Limits

- Descriptor missingness (dipole 84/366, polarizability 52/366, legal-Li 236/366) and dev/test covariate/prior shift; no new independent data.
- L1/L2 split is operational given available descriptors; a clean DFT/polarizability hierarchy would require converged calculations for all pairs.
- No claim of a universal "higher information is always better" ordering: L0 beats higher levels empirically here.
