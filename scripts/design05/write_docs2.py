from pathlib import Path
D = Path("docs/design05"); D.mkdir(parents=True, exist_ok=True)

inter = """# INTERMOLECULAR CORRELATION REPORT (WP0509-WP0512)

- Date 2026-12-17; scripts `scripts/design05/wp0509_pair_crossscale.py`, `wp0510_xtb_pilot.py`, tests `tests/design05`.
- Goal T2: determine whether molecular-scale information (cheap pair descriptors, xTB dimers, DFT/trimers) adds independent predictive value for mixture excess dielectric response beyond structure/classical features.

## 1. Low-cost pair descriptors (WP0509)

`outputs/design05/wp0509/pair_descriptors.csv` contains pair-level descriptors for all dev/test/external curve systems (366 curves):
- composition/size: MW, TPSA, HBD, HBA, RotB, rings, Fsp3, LogP, heavy atoms (mean/diff per pair);
- charge/ESP proxies: RDKit Gasteiger q_absmax, q_rms, positive/negative charge sums, charge polarity difference;
- electronic/polarization from Repo-A union (GFN2-xTB / ORCA single points): dipole, polarizability, HOMO/LUMO/gap;
- legal Li local-coordination descriptors only (156 neutral donor subset; no salt/ion use);
- pair interaction proxies: H-bond complementarity HBD_a*HBA_b + HBD_b*HBA_a, dipole product, polarizability product, size ratio, logP difference.
All descriptors are generated without any target-mixture epsilon; coverage: GFN2 dipole 84/366, polarizability 52/366, legal-Li 236/366 (missingness flagged/imputed with dev medians).

Prediction of curve amplitude A1 (dev shape mode) from pair descriptors (train dev 149, test 205):
- test Ridge R2 for A1 is negative for all information levels (L0 -0.036, L1 -0.208, L2 -0.524, L3 -0.420, L4 -1.169);
- adding pair descriptors L4 worsens MAE vs L0 by +8.00 (95% DOI-bootstrap CI [4.05, 11.60]);
- random forest test R2 also negative (-0.33 to -0.84).
**D5-G3 = FAIL; H504 FAIL.** This is consistent with DESIGN-04 D4-G5 FAIL: no stable independent gain from physical descriptors on the mixture response.

## 2. xTB dimer pilot (WP0510)

- 6 systems: nitromethane/2-butoxyethanol (strong protic), methanol/toluene, ethanol/toluene, propan-1-ol/toluene (protic external), exo-THDCPD/octane, 2,4-dimethylhexane/exo-THDCPD (aprotic).
- Geometry: RDKit ETKDGv3 5 conformers, MMFF94 optimized, rigid random rotations, minimum contact push-out >=1.4 A. GFN2-xTB single points for monomers and AA/AB/BA/BB dimers x 2 orientations (60 jobs) on WHU-HPC (`hpxg`, job 5180807/5180839; xTB 6.7.1). All 60 energies returned finite; interaction energies = E(dimer) - E(monomers) * 627.509 kcal/mol.
- Result: rigid random geometries generate strained/repulsive contacts (e.g. AB range -3.08 to +38.31 kcal/mol for nitromethane/2-butoxyethanol; positive repulsion up to +48.85 for BB). The apparent AB-vs-A1 correlation (-0.977 Pearson, n=6) is driven by this geometry artifact and is NOT interpretable as a physical mechanism.
- **Status: pilot completed but NOT usable for mechanism inference**; the xTB job ledger (HPC verbosity) is in `HPC_RESOURCE_LEDGER.csv`. No solvation, counterpoise, optimization, conformational ensemble, or liquid average.

## 3. DFT (WP0511) and many-body non-additivity (WP0512)

- **WP0511: NOT RUN / BLOCKED after pilot.** ORCA7 and r2SCAN-3c are available on HPC, but geometries/reference-state protocol need optimisation and method uncertainty; no converged DFT dimer energies, H-bond/charge-transfer/induced-dipole decomposition, or method benchmark are claimed.
- **WP0512: NOT RUN / NOT_IDENTIFIABLE.** Without reliable dimer geometries/energies, AAB/ABB trimer non-additivity cannot be separated from method/geometry error. No trimer results.
- No fabricated energies, no substituted unverified force fields, no cluster-to-macroscopic extrapolation claims.

## 4. Verdict T2

- Cheap pair descriptors: no independent gain (D5-G3 FAIL).
- xTB/DFT/trimers: pilot only / not run; T2 not established; the bridge from isolated-molecule information to liquid intermolecular correlations remains unvalidated (H511 BLOCKED/pilot only).
- If T2 is pursued, the minimum next step is optimized, conformer-averaged dimer/trimer energies with BSSE/counterpoise and method error budgets before any liquid model; otherwise report the bridge as NOT_IDENTIFIABLE rather than implying success.
"""
(D / "INTERMOLECULAR_CORRELATION_REPORT.md").write_text(inter, encoding="utf-8")

thermo = """# EXCESS THERMODYNAMICS REPORT (WP0513/WP0514)

- Date 2026-12-17; scripts `scripts/design05/extract_unified_data.py`, `wp0513_0516_thermo_transport.py`, `wp0501_0504_state.py`.

## 1. Database recovered from the local 165 ThermoML XML archive

`outputs/design05/wp0503/unified_property_summary.json`: 165 XML files, 43,758 parsed rows, 40,289 selected rows. Selected binary/neutral excess and thermo rows (`wp0513/excess_and_thermo_binary_rows.csv`, 3,962 rows):

| property | rows | DOIs | pairs | notes |
|---|---:|---:|---:|---|
| Refractive index (Na D) | 2,219 neutral rows (2,482 incl. all) | 19-24 | 74-82 | 41 exact DOI/pair/T matches to dielectric |
| H^E (molar excess enthalpy) | 412 | 2 | 12 | 298.15-318.15 K, mole fraction |
| V^E (molar excess volume) | 130 | 1 | 2 | 566.30-586.30 K only, mole fraction |
| Mean ionic activity coefficient | 234 | 2 | 3 | ionic; excluded from neutral analysis |
| other wavelengths RI | 704 | - | - | auxiliary only |

All rows carry flags is_water/is_gas/is_salt_like/inchi_has_charge and composition basis; unit metadata is retained. Curated design01-04 tables contained none of H^E/V^E/activity/RI.

## 2. Matching to binary dielectric data

`wp0513/thermo_dielectric_matches.csv` (720 rows) classifies matches:
- Tier A = same DOI + same pair + same T: 41 rows, ALL refractive index (Na D); **0 exact matches for H^E, V^E, or activity**.
- Tier B = same pair/T, different DOI: H^E 2 pair-T, V^E 0; Tier D no match: H^E 25, V^E 10, activity 3.
- `matched_thermo_dielectric_exact.csv`: 41 RI rows; `matched_thermo_dielectric_pairT_diffDOI.csv`: 2 H^E rows.
RI is an auxiliary optical property (not excess thermodynamics); it is retained as a matched auxiliary variable, not used as a thermodynamic predictor.

## 3. Thermodynamics-assisted dielectric models B0-B7 (WP0514)

`outputs/design05/wp0514/model_comparison_B0_B7.csv`:
- B0 classical on dev M1 vol_linear test RMSE 3.355 overall / 3.895 protic; other classical rules test RMSE M0 5.788, M2 4.622, M3 3.773, M4 7.054.
- B1 M5 (Lichtenecker+logRK1, dev-selected by design04) test RMSE 4.385 / 4.117.
- B2 M6/M7 history: test RMSE 3.715 / 4.152; failed D4-G2 CI.
- B3 pair descriptors: no gain (WP0509/WP0517; A1 test R2 -1.169, MAE worsened).
- **B4 excess-thermo-assisted: NOT_IDENTIFIABLE** (0 exact H^E/V^E matches at same DOI/pair/T; using different-T or different-DOI thermodynamics would confound conditions).
- B5 amplitude-shape 1pt: test excess-grid RMSE 0.337 (RK1/shape_sym) vs 0.753 (shape_global); RK3 0.115 (3pt).
- B6 pair+thermo joint: NOT_IDENTIFIABLE.
- B7 single-point: midpoint adequate (D5-G2 negative-equivalent); single-point improves excess-grid RMSE vs zero-point classical 2.134 -> 0.337.

**D5-G4 = NOT_IDENTIFIABLE; H505 = NOT_IDENTIFIABLE.** The failure is a data-coverage failure, not a negative claim that thermodynamics is useless. Any future test must first acquire same-DOI/pair/T H^E/V^E/activity and binary static permittivity on >=10 systems, pre-register the model and budget, and only then fit B4/B6.

## 4. Limits

- Local archive is not the full ThermoML 2020 database; no new measurements.
- High-T V^E (566-586 K) does not match room-temperature dielectric data.
- RI exact matches (41) are at same conditions but are auxiliary; not used to claim thermo-assisted dielectric prediction.
- Different-tier matches are never mixed into regression; all exploratory counts are separated in output tables.
"""
(D / "EXCESS_THERMODYNAMICS_REPORT.md").write_text(thermo, encoding="utf-8")

visc = """# VISCOSITY AND TRANSPORT REPORT (WP0515/WP0516)

- Date 2026-12-17; script `scripts/design05/wp0513_0516_thermo_transport.py`.

## 1. Viscosity models and independent matched evidence (WP0515)

Matched Tier A/B joint dataset: 24 (DOI,pair,T) systems, 240 point rows; held-out interior viscosity benchmark (`outputs/design05/wp0515/viscosity_model_benchmark.csv`, n=174 points / 24 systems):

| model | log MAE | relative MAE | CI95 |
|---|---:|---:|---|
| gradient_boosting | 0.068 | 0.066 | [0.036, 0.133] |
| random_forest | 0.074 | 0.074 | [0.041, 0.110] |
| ridge | 0.135 | 0.128 | [0.075, 0.275] |
| arrhenius | 0.166 | 0.147 | [0.058, 0.411] |
| Grunberg-Nissan G0 | 0.166 | 0.147 | [0.058, 0.411] |
| eyring_ideal | 0.190 | 0.160 | [0.058, 0.504] |
| physics_hbd_contrast | 0.182 | 0.173 | [0.035, 0.380] |

No new independent matched systems were recovered beyond design04's 24; the strict D5-G5 threshold of >=30 systems is not met. Design04 D4-G4 remains PARTIAL; **D5-G5 = PARTIAL** on the existing 24-system evidence plus the new transport analyses, not PASS.

## 2. Excess activation free energy link

Define viscosity excess relative to log-linear (Arrhenius-type) ideal mixing, and excess activation Gibbs energy `dG_excess = R T ln(eta_mix/eta_ideal) = R T * viscosity_excess` using ideal V_m (no matched H^E/V^E available; pure molar volumes cancel in the ideal reference). Correlations with dielectric excess (n=240, 3 DOI clusters; DOI-cluster bootstrap 500):
- overall Pearson 0.108, 95% CI [-0.172, 0.891];
- stratum-centered Pearson -0.142, 95% CI [-0.297, 0.756].
**H506 = NOT_SUPPORTED** (positive shared-mechanism claim not supported; CI covers zero/negative; only 3 DOI clusters). This reproduces DESIGN-04 H403 NOT_SUPPORTED.

## 3. Temperature transfer (WP0516)

- Epsilon amplitude A1 vs T: 181 held-out leave-one-T-out cases for pairs with >=3 T (test+external); same-system linear T interpolation mean |error| 0.262 vs new-system global T model (fit on dev) 7.434 (28x worse). The temperature dependence is learnable within a system but does not transfer as a new-system temperature extrapolation with the current global model.
- Viscosity Arrhenius Ea/R for 7 multi-T pairs (`viscosity_activation_T.csv`); dielectric amplitude T slopes (`epsilon_amplitude_T_slopes.csv`).
- Shape vs amplitude: temperature mostly changes amplitude; shape modes are nearly invariant within a system (K1 ~97.7% dev variance).
- **D5-G5/WP0516 conclusion**: separate same-system interpolation (good) from new-system extrapolation (poor); do not pool them.

## 4. Limits

- 3 DOI clusters and 24 matched systems; no new independent data beyond design04; ideal V_m in Eyring excess; viscosity data do not cover external alcohol+toluene systems; T sampling biased; 2-T pairs cannot support per-system slopes.
"""
(D / "VISCOSITY_AND_TRANSPORT_REPORT.md").write_text(visc, encoding="utf-8")

cross = """# CROSS-SCALE ABLATION REPORT (WP0517)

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
"""
(D / "CROSS_SCALE_ABLATION_REPORT.md").write_text(cross, encoding="utf-8")
print("chunk2 docs written")
