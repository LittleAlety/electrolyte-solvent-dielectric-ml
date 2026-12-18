# DESIGN-06 PREREGISTRATION (frozen 2026-12-17T17:03:50Z)

## 0. Handoff and scope

- Base: `origin/design05` commit `cdf8f7eb1f600240edf0e7b17d5a137f13cb59ac`; branch `design06` created from it. No merge to main; Repo A untouched (read-only optional reference; 802bb9a noted, not required).
- Historical D01–D05 labels are ALL treated as already viewed: only retrospective development / stress testing. No new untouched DOI was available in this batch (local 165-XML archive parsed in D05); therefore blind new-DOI validation is **NOT_TESTED** (`--stage blind` verifies the frozen manifest and does not unblind). Nothing seen is renamed blind.
- No prospective experiment, no new wet-lab measurements, no new HPC MD jobs are part of this preregistration. Existing xTB geometries with high repulsion are not used for mechanism inference.

## 1. Questions

1. Given pure endpoints and **zero mixture measurement** (b=0), which information predicts non-ideal response across sources? Endpoint-only models are ranked separately from any model using paid mixture points.
2. Given **one mixture measurement** (b=1), can any model beat "nearest midpoint + single-parameter RK1", especially off-midpoint, strongly asymmetric, and unseen chemical families? When is a second point worth paying for?
3. Under pre-specified target and tolerance, which method gives a reliable composition with the fewest measurements? When must we abstain? Electrolyte-relevant aprotic family coverage (carbonate, ether, nitrile, sulfone) is reported; missing data are gaps. Neutral binary results do not extrapolate to salted electrolytes or battery performance.

## 2. Frozen data and splits

- Assembled from `outputs/design04/common/dev_mixture.csv`, `test_mixture.csv`, `outputs/design05/wp0504/external_curves.csv`, `outputs/design05/wp0504/external_test_manifest.csv`, `outputs/design04/viscosity/joint_property_dataset.csv`; hashes in `prereg_freeze.json` and `DATA_LINEAGE.csv`.
- 368 curves / 124 pairs / 37 DOIs / 5,190 deduplicated points; 4,323 raw interior points form the common main task set (curves with >=4 interior points); all models share tasks and calibration points.
- Main split: connected components of the DOI--unordered-pair bipartite graph (36 components), greedily balanced into 5 folds (75/73/73/74/73 curves); no DOI or pair shared between train and test. Secondary: LODO (34 folds), leave-pair (88), leave-family (9), leave-single-component (15), same-pair-cross-temperature (330; diagnostic only); secondary splits evaluated only for pre-registered finalists {M02,M04,M09,M11,M41,M47} with pair-disjoint training except cross-temperature (other T of same pair retained by design).
- Measured mixture density/phi is NOT an input to zero-point models; phi = x V_a /(x V_a + (1-x)V_b) with pure molar volumes; dphi/dx = V_a V_b / denom^2. Endpoint provenance and volume/mass-fraction conversions remain as recorded in D05 data lineage.

## 3. Frozen inputs, budgets, costs, seeds

- Input levels: I0 structure+T; I1 +pure endpoints & molar volume; I2 +independent pure density/viscosity; I3 +computed molecular/pair features (GFN2/ORCA/charges/H-bond complements; legal Li only); I4 +independent mixture auxiliary (RI, viscosity, H^E, V^E, activity; availability flags); I5 paid mixture measurements, explicitly layered on I1 for physical models and on I0-I4 for ML models; I6 full-curve oracle upper bound only (not deployable).
- Budgets b=0,1,2,3 = distinct mixture compositions with measured epsilon per (pair,T); sequential design points nearest 0.5, then nearest 0.25, then nearest 0.75; target query point excluded; nearest unused measured point used; deviations dx recorded; insufficient points are failures, not dropped silently.
- Costs (relative units): epsilon point 1.0, eta point 1.0, joint epsilon+eta 1.5; no monetary vendor service.
- Seeds: headline 20261218; random-model 3-seed stability {20261218,20261219,20261220}; finalist expansion to 10 seeds {20261218..20261227}. Seeds are replicate runs, not samples.
- Models: 50 registered configurations in `configs/design06/models.yaml`; no duplicate algorithm under another name; M49/M50 reported separately as strategies; model-specific max inner hyperparameter settings <=12 (fixed headline settings here; no test tuning).

## 4. Frozen gates (see `configs/design06/gates.yaml`)

- **D6-G1 (main)**: at b=1, M47 vs RK1 (M09) paired RMSE relative reduction >=10% and 95% cluster-bootstrap CI upper bound <0; cluster = graph component (36 >=10); if <10 clusters descriptive only. Common tasks; failed predictions imputed with M02 fallback for RMSE and failure rate reported.
- **D6-G2**: M47 vs inner-fold-selected strongest same-budget baseline from shortlist {M01..M16,M41 available at b=1}; same 10%/CI criterion.
- **D6-G3**: calibration per budget: Brier<=0.20 AND ECE<=0.10 AND slope in [0.7,1.3]; primary b=1; PASS if b=1 meets all and no budget Brier>0.25; PARTIAL if some; FAIL otherwise.
- **D6-G4**: abstention/reliability: at b>=1 accepted coverage>=50% and observed hit>=90%; PASS only with calibrated probabilities; PARTIAL if uncalibrated but reliability criterion met.
- **D6-G5**: sequential next-measurement/cost policy improves hit per cost or reduces cost at same reliability vs fixed b=1 by >=10% with cluster CI excluding 0; else report cost upper bound.
- **D6-G6**: real-grid inverse replay at primary tolerance 1.0, b=1, M47: acceptance rate>=0.50 and accepted hit>=0.80 (CI lower>=0.70 for PASS; PARTIAL if coverage<0.50 or hit 0.70-0.80; FAIL otherwise).
- **D6-G7**: continuous replay (no extrapolation), b=1, M47: same acceptance/hit/CI rule as D6-G6.
- **D6-G8**: independent new DOI: PASS only untouched DOI data frozen before unblinding; local archive is already viewed → expected NOT_TESTED; no renaming.
- **D6-G9**: prospective experiment grade 1-2: PASS only timestamped prediction before real new measurement; otherwise NOT_TESTED/NOT_ACHIEVED.
- **D6-G10**: parity identity, Jacobian rank/condition/profile/synthetic recovery and identifiability statuses for M08/M17-M24, negative results preserved.
- **D6-G11**: CLI stages smoke/all/audit/blind, deterministic tests, cross-process reproducibility, hashes; tests/design05 + tests/design06 pass (record any timeouts/unrun).
- Multiple secondary superiority tests (M47 vs pre-registered secondary baselines at b=1) use Holm correction within family; non-significance is NOT equivalence; no best-of-50 selection on test with ordinary CI.

## 5. Identifiability and model status policy

- M19, M21, M24 run only where calibration makes the parameter identifiable (M19 b>=1; M21, M24 b>=2; M24 has zero derivative at x=0.5 so b=1 midpoint NOT_IDENTIFIABLE).
- M20 (PSD g matrix), M22 (AB equilibrium), M23 (self-association competition) are run through Jacobian rank/condition/profile/synthetic recovery diagnostics at b<=3; rank deficiency/noisy recovery -> NOT_IDENTIFIABLE and excluded from point leaderboard with reason recorded.
- M25-M27 thermodynamic auxiliary: strict same DOI/pair/T matches absent in local archive (0 for H^E/V^E/activity) -> NOT_IDENTIFIABLE, not fitted across conditions. M28-M30 RI/viscosity/multi-aux use only available strict matches with missing indicators and M02 fallback, reported with availability coverage.
- PSD is a constraint only, not extra observations; total epsilon alone cannot invert AA/AB/BB at b=1/2 (rank deficiency), and noisy recovery fails at b=3 in diagnostics.

## 6. Evaluation protocol

- Main task: b=1 prediction of epsilon at an unmeasured original interior point; target is the original measured point not used in calibration. Per-curve MSE over its target points; hierarchical equal-weight average over temperature, pair and DOI, then sqrt. Micro RMSE, MAE, failure rate, interval coverage/width reported. Failed predictions use M02 fallback in primary RMSE (no hard-case deletion) and are also reported success-only/failure-rate.
- Inverse design: targets eps_b + frac*(eps_a-eps_b), frac in {0.25,0.50,0.75}; primary tolerance 1.0, secondary 0.5; feasible x in [0.05,0.95]. Real-grid replay selects from unmeasured measured-composition grid after locking; continuous replay evaluated by PCHIP of held-out measured points excluding calibration, no extrapolation; multi-root/unreachable/boundary/flat/abstention checked; <1 remaining point -> NOT_EVALUABLE.
- Eta in Pa.s and natural log; joint hit requires measured epsilon and measured viscosity at the same condition; old strict matched systems reported alongside pairs and DOIs; 24 Tier A/B vs 41 total joint systems both reported; no extrapolation to salted electrolytes.
- Blind stage validates frozen manifest; default `--stage all` does not unblind; no prospective experiment.

## 7. Frozen file hashes

- `configs/design06/budgets.yaml`: `e140acb94de05ee821af4d408454fc0cee89f512efb42d5c0e200db3f5ca71d0`
- `configs/design06/gates.yaml`: `7260ff646ac249024b9e5c36228c19514b0d5f6648806b88fbdd348943a35ee1`
- `configs/design06/models.yaml`: `94a7d7208900953e185e94f28fa36b31ba871b1ab31c6b53f82b3ec8803d4ce3`
- `configs/design06/splits.yaml`: `5ad7dddd4b7451cdc244825a8c1f073a4c9d7fb74520b30d5ee69c11c3242133`
- `outputs/design06/data/aux_rows.csv`: `7e269f3e3365bfe26aacf57a3f71080f7825b58115d3d9fb7d1c79378b50b2a3`
- `outputs/design06/data/curves.csv`: `a010d1d2a175c3c35444e9bb0bfeb9e27edd481fc8100f01f70550d45950981c`
- `outputs/design06/data/data_diagnostics.json`: `58d634d9309e4cd5920c017e563df73c0947c018f97cce0f1fdd2e6177b02e51`
- `outputs/design06/data/main_tasks.csv.gz`: `e20d5942b1d5703012e0662a8a502fbc23574a5b1c7bad6e69a1b291bafe1fd3`
- `outputs/design06/data/points.csv.gz`: `c5a012838fbe324615456fc08e52026a5cb61bc8fbcc69091ab972c99652df3a`
- `outputs/design06/data/viscosity_aux_rows.csv`: `5181db8989551fb99e47f6e606004ed8c2f2be0e852fa94c59987aef55224cc4`
- `outputs/design06/folds/main_folds.csv`: `6c94283a79070996b8546d18e3e421bb4f4ae42e4e3a319489a3f20af7247f5d`
- `outputs/design06/folds/secondary_folds.json`: `bd0cecbcbcfba0fc5c624a8125e53d89b24f428f0bb1f6d20792fe234aeb26b9`
- `outputs/design06/folds/secondary_folds_summary.csv`: `5c927ce6feb76e74c707d6bc1c7ee275d94a200c1fe202b7d0dd857869cfc389`
- `outputs/design06/folds/split_diagnostics.json`: `f377e40a0fd9d39400e9251390a0d3b02dbb9a20f0e48e593905f4f4724fd975`

Full file list with SHA256 is in `outputs/design06/prereg_freeze.json`.
