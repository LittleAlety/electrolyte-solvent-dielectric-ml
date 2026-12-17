# DESIGN-05 DATA PROVENANCE

- Date 2026-12-17; branch `design05` from `design04` `f0fde1d`.
- Refs/commits: main `3f45f34`; design02 `617be6c`; design03 `0e048bc`; design04 `f0fde1d`; Repo A OPEN RESEARCH 2.1 `0fcac62`; Repo A local HEAD observed `7ec6a02` (read-only; advanced from user-stated `c21d441`). Remote fetch failed transiently; no unseen remote update is assumed.

## 1. Inputs (read-only, historical)

- Local ThermoML archive: 165 XML files under `data/raw/thermoml_full/_work/xml/`, parsed with `src/electrolyte_ml/thermoml.py::parse_thermoml_bytes`; 43,758 rows, 165 DOIs. This is a local subset, not the full ThermoML 2020 archive.
- Design01 dev mixture: `outputs/b750_completion/mixtures/mixture_cm_corrected.csv` (2,278 pts; 13 DOI; 36 pairs; 31 molecules) copied into `outputs/design04/common/dev_mixture.csv`.
- Historical independent test: `outputs/design01/independent_mixture_testset.csv` (2,788 pts; 22 DOI; 83 pairs; 205 groups; 59 molecules) copied into `outputs/design04/common/test_mixture.csv`.
- Innovation3 new mixtures: `outputs/innovation/innov3_new_mixtures/new_mixture_predictions.csv` (294 pts; 6 DOI; 20 pairs).
- Design tasks: `outputs/design01/inverse_design_tasks.csv` (1,737 base x 3 budgets = 5,211).
- Pure properties: `data/dielectric_v04.csv` (248 rows/247 IK); `data/viscosity_v02.csv` (42,941 rows/1,228 IK); `data/density_v01.csv` (182,154 rows); binary viscosity candidates `outputs/design02/binary_viscosity_candidates.csv`.
- Repo A handoff: read-only copies in `data/design04/repoA_handoff/` (360 identity union, core239, w21_246, 81 provenance, 8 AD); hashes in design04 `cross_repo_audit.json`; Repo A not modified.
- DESIGN-04 corrected audit/error_theory/risk/nonideal/viscosity/acquisition/cross-repo/multiproperty outputs; DESIGN-04 frozen candidates `docs/design04/FROZEN_CANDIDATE_FORMULATIONS.csv` (SHA verified, unchanged).

## 2. New DESIGN-05 derived data

- `data/design05/manifests/unified_property_manifest.csv`: SHA256 hashes/roles for raw archive, parsed files, curated tables, Repo-A handoff.
- `outputs/design05/wp0503/unified_property_catalog.csv`, `unified_property_summary.json`, `thermoml_rows_selected.csv.gz` (40,289 rows), `dielectric_mixture_binary_rows.csv` (4,183 rows; 47 zero-freq DOIs; includes gas/water/salt flags, composition basis, conversion notes).
- `outputs/design05/wp0504/external_candidate_systems.csv` (21 candidate systems; complete_curve only for selected after endpoints) and `external_curves.csv`/`external_test_manifest.csv`: 13 systems, 5 pairs, 2 DOI, 124 points. All external DOIs are disjoint from historical dev/test/innov3 (`overlap_audit.json`: empty overlap). External composition basis includes volume_fraction_converted/mole_fraction (flagged); pure endpoints: same-DOI x=1 for toluene; missing x=0 alcohol from same-DOI pure rows at same T; toluene pure x=0 from other-DOI pure rows at nearest T within 10 K (temperature offset recorded in endpoint_b_source). This is weaker endpoint provenance than a same-DOI complete curve.
- `outputs/design05/wp0513/excess_and_thermo_binary_rows.csv` (3,962 rows; RI 2,482/704 other wavelength, H^E 412, activity 234, V^E 130), `thermo_dielectric_matches.csv` (720 rows; Tier A/B/D), all with source DOI/XML and flags.
- H^E/V^E/activity/refractive-index rows were NOT in curated design01-04 mixture tables; they are new parsed data and are tagged by match tier (A same DOI/pair/T; B same pair/T different DOI; D no match).
- xTB pilot: `outputs/design05/wp0510/*` (60 xTB results from HPC jobs 5180807/5180839; geometries generated locally; raw inputs in repo small; no large trajectories).
- Frozen predictions/validation: `docs/design05/FROZEN_PREDICTIONS.csv`, `INDEPENDENT_VALIDATION_RESULTS.csv` (copies in `outputs/design05/predictions`, `wp0523`).

## 3. Licensing, privacy, scale

- All data are public literature-derived ThermoML/curated tables or program outputs; no credentials, private data, or unlicensed full database committed. Large raw quantum outputs/trajectories are not stored; only small geometries/energies/manifests; external paths/hashes recorded.
- Historical files untouched; new outputs stored under `outputs/design05`, `docs/design05`, `scripts/design05`, `tests/design05`, `data/design05`.

## 4. Evidence grades

- 1-2: prospective experiment (none in DESIGN-05; D5-G9 cannot PASS).
- 3: new external DOI retrospective validation (external 13 systems, 4 frozen external candidates).
- 4: new raw calculation not independently validated (xTB pilot; flagged not interpretable).
- 5: retrospective internal matched data (internal candidates; historical test).
