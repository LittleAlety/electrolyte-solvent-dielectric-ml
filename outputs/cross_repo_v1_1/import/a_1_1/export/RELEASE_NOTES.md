# RELEASE NOTES — CROSS-REPO 1.1 (A side increment)

- Date: 2026-12-18; branch `research/cross-repo-1.1a`; contract v1.0.0
  (SHA256 `cc4990709d5aa6f6b23bd37c324d58181f62f60e2012eba258261bfc58529942`); parent v1.0 package release `23149a307be304539b5921cf008c8077bfa94a62`,
  manifest SHA256 `6fde87c380aa4b4eefd667abe29c5b33c6a2e375712259d1b987376ec084acc8`.
- Source for the new material: OPEN RESEARCH 2.4 at fixed commit
  `8346572029fe95539c7c11b5160cc2e9f558d593` (read-only; `git show`). 2.5 results are NOT in this increment.
- v1.0 export is read-only; this is an independent increment (never overwrites old IDs).

## New features (allowed analysis)

- 4 new features for 6 neutral single molecules (DMC, DME, AN, DMF, TMP, HEX):
  `p24.alpha_iso_gas_au`, `p24.alpha_iso_water_au`,
  `p24.anisotropy_ratio_gas`, `p24.anisotropy_ratio_water`.
- 24 new feature values (`FV-24-0001..0024`) / 24 new observations
  (`OBS-24-0001..0024`); source commit `8346572029fe95539c7c11b5160cc2e9f558d593`; source files
  `wp2423_polarizability_panel.csv` (SHA256 `0de4282343eb0f748b65467b1f80bcee7f7c0dd86d995ed8770ea303d7efa687`) and
  `wp2425_polarizability_anisotropy.csv` (SHA256 `675adf7417aa32d834c842d76b60e69422ad7639df92e5a93b281a65282cb7fc`).
- All 24 values are QC-A, eligible=true, action=KEEP; context gas / SMD(water).
  `p24.alpha_iso_gas_au` is a separate ORCA run from `core.orca_sp_polarizability_au`
  (same method/geometry but different run; do not average; keep separate contexts).
- No new identities (identity/microstate deltas header-only); all IDs reference the
  parent v1.0 master/microstates; foreign keys closed.

## 2.4 split

- All 35 new 2.4 ORCA jobs (33 ok, 2 failed) are captured as QC evidence in
  `outputs/cross_repo_v1_1/audits/TWO_POINT_FOUR_VERDICTS.csv` with four independent
  columns: normal exit, numeric convergence, wavefunction stability, target physical state.
- Forbidden training items (not published as features): K+ ion complexes, explicit
  water-containing Li+ clusters, AN/DME water anions, DEC LiMR+ search, DMC-only 3D
  finite-field, and all 2.4 diagnostic/audit outputs. See `TWO_POINT_FOUR_SPLIT.csv`.
- KEY: DMC SMD-water EA +0.741 eV is only for that model; AN/DME SCF converged but
  STAB-unstable (5/5); DEC r2SCAN-3c local minimum is +0.0186 eV higher at
  wB97X-D4/def2-TZVP SP than the -61.36 cm-1 saddle; deep-core closure is not proof
  of a mechanism.

## Selection / exclusions / coverage

- `CONTEXT_SELECTION.csv`: 11597 rows (v1.0 11573 + new 24);
  KEEP/REVIEW/EXCLUDE with rule version `v1.1-selection-1.0`; no multiple KEEP keys.
- `QC_EXCLUSIONS.csv`: 4598 rows (v1.0 exclusions; no new exclusions).
- `CORE_PROVENANCE.csv`: the 17 v1.0 Core features (core.*), as qualified in batch A1.
- `COVERAGE.csv`: per-feature n_rows / n_keep / n_review / n_exclude / missing.

## Not included / blockers

- A23 23/27 column version, DEC 0.852 D / EA 2.557 D audit values, raw xTB Li Mulliken
  output, geometry hashes for CORE/W21/A23, A23-only structures PS/SN/THTO/ES, NMA
  tautomer conflict, L6/L8 broader coverage: see batch A1 `BLOCKERS.csv`.
- No new 2.5 results; no new HPC jobs (zero new quantum calculations in this increment).
