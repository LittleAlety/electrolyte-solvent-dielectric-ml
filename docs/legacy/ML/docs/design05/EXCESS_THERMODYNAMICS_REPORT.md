# EXCESS THERMODYNAMICS REPORT (WP0513/WP0514)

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
