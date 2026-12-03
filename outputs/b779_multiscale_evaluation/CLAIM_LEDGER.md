# B779 CLAIM LEDGER — v7.7 round 1

Grades: `CONFIRMED` / `SUPPORTED` / `EXPLORATORY` / `UNRESOLVED` / `NOT_TESTABLE`

| # | Claim | Grade | Evidence |
|---|---|---|---|
| 1 | 22/22 explicit-ion historical geometries had interpenetrating inputs | CONFIRMED | `b770/chemical_integrity_audit.csv` (initial ratio 0.13–0.57) |
| 2 | All 213 source-graph bond changes are intra-fragment; 0 proton transfers | CONFIRMED | `b770/integrity_summary.json` bond_scope_totals |
| 3 | v7.5.1 dipole-arm MAE 18.106 is retracted (broken input) | CONFIRMED | `b773/b773_summary.json` |
| 4 | Historical dipole is 2–3× smaller than corrected (median 2.45×) | SUPPORTED (n=3 salts) | `b773/descriptor_shift.csv` |
| 5 | emim ethylsulfate dipole is ~5× more conformer-sensitive than BF4/PF6 | EXPLORATORY (n=3) | `b774` dipole_sensitivity_S_mu |
| 6 | Static epsilon is NOT the sum of resolved relaxations for longer chains (deficit 0→54%, C2→C8) | EXPLORATORY (n=11, 1 T, 1 team) | `b775/nakamura_relaxation.csv` |
| 7 | Fast relaxation tau1 ≈ 21 ps, near-universal across 11 salts | EXPLORATORY | `b775/b775_relaxation_summary.json` |
| 8 | Slow relaxation tau2 tracks viscosity (r=0.824) | EXPLORATORY (n=11) | `b776/b776_summary.json` |
| 9 | Bennett 1–18 GHz window does not cover a full relaxation (Δε, τ NOT identifiable) | CONFIRMED | `b775/b775_summary.json` coverage |
| 10 | Nernst-Einstein H_sigma | NOT_TESTABLE | no self-diffusion in the panel |
| 11 | Interaction energy / deformation / non-additive polarizability | NOT_TESTABLE | no monomer calculations yet |
| 12 | Multi-layer information gain (L0–L5 ablation) | NOT_TESTABLE | only 3 salts have L2/L3 corrected features |
| 13 | Polarizable MD dielectric | BLOCKED | no polarizable force field installed |

**Rule enforced**: no claim above is upgraded by merging layers; each is scored on its
own matched sample. Nothing here is a final v7.7 acceptance.
