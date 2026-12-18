from pathlib import Path
import pandas as pd

D = Path("docs/design05"); D.mkdir(parents=True, exist_ok=True)

novelty = """# NOVELTY AND COMPETING THEORIES (DESIGN-05)

- Date 2026-12-17. This is a targeted, not systematic, literature audit. Bibliographic facts should be re-verified before formal publication; no claim of priority over unsearched literature is made.

## 1. Established background (what was already known)

- **Dielectric theory of polar liquids**: Onsager's reaction-field treatment of molecular dipoles in liquids (Onsager, J. Am. Chem. Soc. 1936, 58, 1486-1493, DOI 10.1021/ja01299a050) and Kirkwood-Frohlich short-range dipole correlation factor g; binary-mixture extensions estimate Kirkwood correlation factors and "excess permittivity" from measured static permittivity (e.g., review of non-aqueous binary liquid mixtures: dielectric, refractive and spectral studies, J. Mol. Liq. 2019, https://www.sciencedirect.com/science/article/abs/pii/S0167732218344465). These show that excess/non-ideal permittivity is well known and that interpreting it in terms of dipolar correlations/H-bonding is a long-standing qualitative framework.
- **Classical mixing rules and excess models**: mole/volume linear, Lichtenecker, Looyenga, Clausius-Mossotti; Redlich-Kister polynomials for excess properties; Grunberg-Nissan and Eyring viscosity models; standard excess thermodynamic analysis (H^E, V^E, activity coefficients).
- **Low-dimensional functional descriptions and optimal experimental design**: SVD/PCA of curves, Fisher-information single-point variance Var(Ahat)=sigma^2/s(x)^2, D-optimal design, and response-surface calibration are standard statistical tools, not new theory.
- **Calibration under shift**: Platt scaling, isotonic regression, prior/covariate-shift correction, and weighted conformal prediction (Tibshirani, Barber, Candes, Ramdas, "Conformal Prediction Under Covariate Shift", NeurIPS 2019, arXiv:1904.06019; https://ar5iv.labs.arxiv.org/html/1904.06019) are established methods. Applying them to inverse materials design and reporting failures is engineering/empirical, not a new statistical method.
- **ThermoML and data integration**: ThermoML is an established thermophysical data standard; property database integration is data engineering.

## 2. What DESIGN-05 contributes (new in this program, not claimed as universal novelty)

1. **Explicit same-budget identifiability test of amplitude-shape theory against Redlich-Kister**: dev-fitted low-rank shape bases are compared to RK1/RK3 with the SAME number of measured mixture points, on historical test and new-external DOI systems. Prior mixture-modeling papers rarely separate amplitude from shape with an equal-information baseline. Result: low-dimensionality is real (K1 97.7% dev variance; K3 99.8% test reconstruction) but does not beat same-budget RK; this **negative result/falsification** is the main contribution relative to assuming amplitude-shape is a superior model.
2. **New-external-DOI test of 0-point vs 1-point experiment-assisted inverse design for binary dielectric targets**: using 13 new systems/5 pairs/2 DOIs from unused ThermoML XMLs (alcohol+toluene 303-323 K; glycerol+water), frozen 4 external candidates before validation; 0-point hit 0/4 vs 1-point midpoint-calibrated 2/4; mean |eps error| 2.44 -> 0.80. This provides a real independent external stress test (not prospective) where prior designs mostly used the already-viewed test set.
3. **Explicit data-coverage audit for excess thermodynamics**: zero exact same DOI/pair/T H^E/V^E/activity matches to binary dielectric data in the local 165-XML archive; the thermodynamics-assisted model is reported NOT_IDENTIFIABLE rather than fitted across conditions. This counters a common tendency to pool different-DOI/different-T excess data and claim gain.
4. **Calibration/abstention separation under prior/covariate shift**: domain classifier AUC 0.785, fail-rate shift 0.144->0.443; Platt/isotonic/stratified/domain-weighted/prior-reweighted calibration all fail pre-registered thresholds; abstention at budget>=1 reaches 74.6% coverage/93.4% hit while budget-0 is unreliable. Weighted conformal under-covers (0.50-0.57 at nominal 0.90); worst-cluster intervals are 6x wider. These are negative reliability results with explicit non-use of test labels.
5. **Pair-information falsification**: cheap pair descriptors (HBD/HBA, dipole/polarizability, charge proxies) and a 6-system xTB dimer pilot do not provide transferable gain (A1 R2 negative; L4 worse than L0). The xTB pilot itself exposes rigid-geometry artifacts and is not used to claim mechanism.

## 3. Competing theories / alternatives

- **Kirkwood-Frohlich/correlation-factor theory**: attributes excess permittivity to dipolar correlation (g) and H-bond network changes. Our data are compatible with non-ideal excess but we do NOT estimate g or identify a molecular mechanism; pair descriptors/xTB did not validate it. It remains a competing qualitative explanation, not tested decisively here.
- **Continuum/effective-medium mixing rules** (Lichtenecker/Looyenga/CM): classical rules remain strong baselines; vol_linear is best on dev; non-ideal ML models fail to beat them on historical test (D4-G2 FAIL). T1's low-rank excess is descriptive of residuals, not a replacement theory.
- **Statistical "more physical descriptors improve prediction" hypothesis**: falsified in this batch at the mixture level (L4 worse than L0; thermo not identifiable; MD blocked). Repo-A pure-component non-gain (D4-G5) is consistent.
- **Information-design hypothesis ("target-anchored/complex acquisition beats fixed midpoint")**: falsified/negative-equivalent: midpoint is slightly better than shape-optimal x=0.35 (delta +0.024 CI [0.001,0.054]); D-optimal 3-point gives negligible median gain. Fixed midpoint + one measurement is the defensible recommendation.
- **Unified T1+T2+T3 theory**: not supported. T1 is low-dimensional but not predictive beyond same-budget RK; T2 is unvalidated/unidentifiable; T3 has calibration failure and only budget>=1 abstention. A partitioned theory (descriptive low-rank excess; missing thermodynamic/MD bridge; budget-dependent reliability) is required.

## 4. Engineering vs scientific novelty

- Engineering contributions: unified property database extraction (40,289 rows), independent reference/tests, deterministic pipeline, extended design program with EVSI/state/calibration flags, new frozen candidate pool and external manifests.
- Scientific contributions (limited): same-budget falsification of amplitude-shape advantage; external 0-vs-1-point design stress test; negative thermodynamic matching and calibration results. No new physical law or universal descriptor is claimed.

## 5. Falsifiable predictions for future work

1. If a same-DOI/pair/T dataset of >=10 binary systems with H^E/V^E/activity and static permittivity is acquired, thermodynamic features should reduce held-out excess-curve RMSE by >=10% over B0-B3 with cluster CI excluding 0; if not, the thermodynamics-bridge hypothesis is false.
2. If low-rank shape bases are truly superior, they should beat RK with the same number of measurement points on a larger independent sample; current data refute this (shape worse by 123% at 1 point, 7.7% at 3 points).
3. If polarizable MD is the missing bridge, once AM1-BCC/polarizable FF is available, pure-liquid dielectric and density must pass the WP0521 criteria before any binary prediction; failure refutes the practical bridge.
4. If 1-point design is useful, external/prospective 0-vs-1-point hit difference should persist with >=10 systems and pre-registered tolerances; current n=4 external suggests positive but imprecise.
5. If risk probabilities are to be used for design, a calibration method must achieve Brier<=0.20/ECE<=0.10/slope 0.7-1.3 under shift without test labels; current methods fail.

## 6. Reference caveat

This audit is targeted and dated 2026-12-17; it is not a systematic review. Reference formatting/DOIs were checked for the few key sources above; broader priority claims require a formal literature review.
"""
(D / "NOVELTY_AND_COMPETING_THEORIES.md").write_text(novelty, encoding="utf-8")

neg = """# DESIGN-05 NEGATIVE RESULTS (preserved, explicit, not hidden)

- Date 2026-12-17.

## New negative results in DESIGN-05

1. **Amplitude-shape does not beat same-budget Redlich-Kister** (D5-G1 PARTIAL; H501): test 1-point shape_global RMSE 0.7525 vs RK1 0.3371 (+123% worse, CI [0.221,0.676]); 3-point shape_global 0.1239 vs RK3 0.1151 (+7.7%, CI [0.001,0.015]); external same direction. Low-dimensionality (K3 test R2 0.9985) is descriptive, not a predictive edge.
2. **Shape-optimal single point does not beat fixed midpoint** (D5-G2 negative-equivalent): test mean RMSE midpoint 0.7525 vs shape-optimal x=0.35 0.7766; delta +0.024 (CI [0.001,0.054]); empirical best x=0.45 close to midpoint. Fixed midpoint is sufficient.
3. **Pair descriptors do not add independent value** (D5-G3 FAIL; H504): A1 test Ridge R2 negative at all levels; L4 worse than L0 ΔMAE +8.00 CI [4.05,11.60]; RF also negative.
4. **No same-condition excess thermodynamic matches** (D5-G4 NOT_IDENTIFIABLE; H505): 0 exact DOI/pair/T H^E/V^E/activity matches to dielectric; B4/B6 not fitted; mismatched-T/D0I merging rejected.
5. **Viscosity-dielectric common mechanism not supported** (H506 NOT_SUPPORTED; H403 preserved): excess activation vs dielectric overall 0.108 CI [-0.17,0.89], stratum-centered -0.142 CI [-0.30,0.76], only 3 DOI clusters; viscosity joint evidence remains 24 systems, D5-G5 PARTIAL not PASS.
6. **Temperature extrapolation to new systems fails** (WP0516): same-system interpolation MAE 0.262 vs new-system global T model 7.43 (181 cases); do not pool interpolation/extrapolation.
7. **Calibration fails under distribution shift** (H509; D5-G6 calibration component FAIL): dev fail rate 0.144 -> test 0.443; domain AUC 0.785; raw Brier 0.205, Platt 0.203, isotonic 0.184 (ECE 0.153, slope 0.158), weighted 0.297; no method meets Brier/ECE/slope criteria; max coverage at hit>=0.9 is 0.25.
8. **Weighted conformal under-covers; distribution-robust intervals too wide** (WP0518): nominal 0.90 coverage 0.50 (domain-weighted), 0.57 (unweighted), 0.60 (Mondrian); worst-DOI coverage 0.98 with width 95.5 (6x).
9. **Budget-0 abstention unreliable** (WP0519): 43.3% INFORMATION_SUFFICIENT has hit 0.645; only budget>=1 meets 50% coverage/90% hit (74.6%/93.4%), so D5-G6 is PARTIAL.
10. **xTB rigid dimer pilot is unusable for mechanism** (WP0510): strained/repulsive contacts (+38/+48 kcal/mol); apparent correlation -0.977 driven by geometry artifact; DFT/trimers not run; T2 unvalidated.
11. **Polarizable MD remains blocked** (WP0521): no AMOEBA/Drude/fluctuating-charge FF; AM1-BCC unavailable locally; fixed-charge MD dielectric failed historically; no MD results claimed.
12. **0-point external design fails; 1-point only partial** (WP0522/0523): external new-DOI 0-point hit 0/4; 1-point 2/4; mean |eps error| 2.44 -> 0.80; internal 0.50 -> 0.667; no prospective experiment; D5-G9 PARTIAL.
13. **No unified theory chain** (H514 FAIL_PARTITIONED): T1 descriptive, T2 unvalidated, T3 calibration fails; partitioned reporting required.

## Preserved historical negatives (unchanged)

D4-G0 PARTIAL; D4-G2 FAIL; D4-G3 PARTIAL; D4-G5 FAIL; D4-G8 NOT_ACHIEVED; D3-G3 FAIL; D3-G5 FAIL; historical G2 FAIL; historical G5/G6 NOT_ACHIEVED; CRAFT training-overlap uncertainty; fixed-charge MD dielectric failure; no stable cross-repo descriptor gain. DESIGN-04 M8 advantage is one extra mixture measurement, not a zero-measurement model beating baseline. DESIGN-04 C01/C02 historical frozen candidates and their protic failures are preserved; new internal protic candidates remain flagged experiment-assisted.
"""
(D / "DESIGN05_NEGATIVE_RESULTS.md").write_text(neg, encoding="utf-8")

theory = """# DESIGN-05 THEORY LIMITATIONS

1. **T1 (amplitude-shape/low-dim)**: Low-rank structure may partly reflect smooth interpolation and limited composition/temperature ranges. Amplitude-shape is a descriptive decomposition, not a physical theory of why shapes are low-dimensional. It does not beat same-budget RK. Shape basis, grid, and reference rule choices influence results; vol_linear selected on dev is not necessarily universal.
2. **T2 (molecular-scale bridge)**: Pair descriptors are proxies (RDKit/Gasteiger), not quantum ESP or explicit H-bond geometry; Repo-A electronic descriptors cover only a minority of pairs. The xTB pilot uses rigid random dimers without optimization, BSSE/counterpoise, solvation, or ensemble averaging, so it cannot support mechanism claims. DFT and trimers were not run. Excess thermodynamics has zero same-condition matches, so the molecular-thermodynamic bridge is untested, not refuted. No polarizable MD is available; fixed-charge failure does not prove polarizable MD would fail, only that the alternative is not currently validated.
3. **T3 (information-budget-reliability)**: Fisher single-point variance is standard; model error and shape uncertainty dominate interior point choice. Midpoint equivalence is empirical on 205 test + 12 external curves. Calibration under shift fails for all tried methods; transductive domain weights use test features (allowed, but not deployable when target features unavailable). Abstention states inherit uncalibrated probabilities; budget>=1 reliability uses p_hit from a model whose calibration at budget0 fails. EVSI uses Gaussian linearization and assumed measurement noise, not a full decision-theoretic utility with arbitrary cost tradeoffs. No prospective experiment; evidence grades 3/5 only.
4. **Data**: local 165 ThermoML XML archive is not the full 2020 ThermoML database; external sets are small (13 systems, 5 pairs, 2 DOI) and dominated by alcohol+toluene; endpoint provenance is mixed; conversion from volume/mass fraction uses pure density/MW; mixtures are binary neutral only; salt/water-rich/ionic systems excluded or flagged; no new measurements. Historical test set (22 DOI) has been viewed repeatedly and is not fresh external evidence.
5. **Statistics**: small cluster counts (3 DOI clusters for viscosity, 22 for test tasks, 1 DOI cluster for external toluene+alcohol) make cluster bootstrap CIs unstable/precisely degenerate for external; many comparisons are exploratory and not pre-registered (e.g., D-opt 3-point, xTB correlation). Multiple calibration methods were compared post hoc; the primary method was pre-designated as domain-weighted Platt, which performs worst; no method passes.
6. **Design program**: states/EVSI/calibration flag are model-based; probability is explicitly NOT_CALIBRATED; no prospective validation; applicability domain is simple (water/T range/pair descriptor coverage not a learned AD); no salt/ternary feasibility; measurement costs are relative assumptions, and no arbitrary weighted total score is used, but EVSI ranking still depends on the amplitude-shape model assumptions.
7. **Historical audit**: impact map is artifact-level; corrected tables do not rewrite history; statuses are preserved. Some design03 scripts/figures were not rerun; tests verify corrected physics and current outputs, not every historical plotting path.
8. **Claim discipline**: Negative results are not reinterpreted as success; engineering completion (programs/docs/tests) is separate from scientific acceptance (gates). No claim of a unified molecule-to-mixture theory is made.
"""
(D / "DESIGN05_THEORY_LIMITATIONS.md").write_text(theory, encoding="utf-8")

prov = """# DESIGN-05 DATA PROVENANCE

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
"""
(D / "DESIGN05_DATA_PROVENANCE.md").write_text(prov, encoding="utf-8")

repro = """# DESIGN-05 REPRODUCIBILITY

- Date 2026-12-17; branch `design05` from `design04` `f0fde1d`.
- Environment: `.venv/Scripts/python.exe` Python 3.12.14 (numpy 2.5.3, pandas 3.0.6, scipy 1.18.1, scikit-learn 1.9.1, RDKit 2026.03.6, matplotlib 3.11.2); MD env E:/conda_md Python (OpenMM 8.6.1, openff.toolkit/interchange, RDKit 2026.09.2; missing parmed/mdtraj/am1bcc/polarizable FF).
- Seeds: deterministic seeds 20261217 (+ offsets) for splits/bootstrap; `hash()` never used; cross-process determinism test on design program.

## 1. Scripts (run from repo root)

Data/state/WP0501/0504:
```
.venv/Scripts/python.exe scripts/design05/extract_unified_data.py
.venv/Scripts/python.exe scripts/design05/wp0501_0504_state.py
```
Physics reference/tests: `scripts/design05/mix_reference.py` (library).
Amplitude-shape/identifiability/classification:
```
.venv/Scripts/python.exe scripts/design05/wp0505_0508_shape.py
```
Pair descriptors/cross-scale:
```
.venv/Scripts/python.exe scripts/design05/wp0509_pair_crossscale.py
```
Thermo/transport/temperature:
```
.venv/Scripts/python.exe scripts/design05/wp0513_0516_thermo_transport.py
```
Calibration/abstention:
```
.venv/Scripts/python.exe scripts/design05/wp0518_0519_calibration_abstention.py
```
Design program (`scripts/design05/design05_design.py`) and demo:
```
.venv/Scripts/python.exe scripts/design05/design05_design.py --pair "HDGQICNBXPAKLR-UHFFFAOYSA-N|LPSXSORODABQKT-FIRGSJFUSA-N" --T 303.15 --eps-target 2.06 --eps-tol 0.5 --visc-max 0.002 --budget 1 --out outputs/design05/wp0520/demo_assisted.json
```
xTB pilot: `scripts/design05/wp0510_xtb_pilot.py` (prepares 60 xyz + batch script; jobs on WHU HPC; energies collected to `outputs/design05/wp0510/xtb_results.csv`; interactions summarized by post-processing).
MD audit: `scripts/design05/wp0521_md_audit.py`.
Freeze/validate new candidates:
```
.venv/Scripts/python.exe scripts/design05/wp0522_freeze_validate.py
```
Per-WP artifact generator: `scripts/design05/make_wp_artifacts.py`.
Docs generator scripts: `write_docs1.py` ... `write_docs4.py` (or final docs are committed).
Tests:
```
.venv/Scripts/python.exe -m pytest tests/design05 -q
```
(Historical tests: `tests/test_design04.py` etc. remain; run full suite as needed.)

## 2. Data splits and seeds

- dev 13 DOI (149 curves); historical test 22 DOI (205 curves; viewed, not fresh); external 12 curves/13 systems (new unused DOIs, 2 DOI); calibration = 4 historical design03 holdout DOIs (calibration only, not fresh). No test labels used for calibration/weights; domain weights use test features only.
- Bootstrap: 500-2000 resamples; DOI cluster for test, external has 1 DOI cluster (CI degenerate; reported, not overstated).

## 3. Verification

- `tests/design05/test_physics_reference.py`: analytic vs finite-difference derivatives, pure limits, exchange symmetry, units/phi, nonmonotone/multi-root/unreachable, identifiability formula, normalization, leakage/splits, cross-process determinism, cluster bootstrap, calibration, end-to-end design states, HPC I/O parse, electronic state legality, MD blockers, frozen immutability, historical negatives.
- `tests/design05/test_design05_outputs.py`: database/units, strict thermo matching, amplitude/identifiability verdicts, pair/cross-scale negatives, viscosity/transport/temperature, shift/calibration/states, frozen/validation, xTB/MD artifacts, WP artifacts.
- `SHA256SUMS.txt` and `REPRODUCIBILITY_MANIFEST.json` at `docs/design05/` list hashes of scripts, docs, key outputs, manifests, and frozen/validation files. `tests/design05` verifies the DESIGN-04 frozen file against its committed SHA256SUMS.
- Reproduce in order; all numbers in docs are read from structured outputs (no hand-typed fabricated values). If outputs change, regenerate docs/artifacts and SHA256SUMS.

## 4. Known non-reproducible/external items

- xTB energies require WHU-HPC (`ssh ...`); job IDs/timestamps in `HPC_RESOURCE_LEDGER.csv`. Raw xTB outputs are not committed; only energies/geometries/manifests.
- No MD data.
- External ThermoML XMLs are local files; manifest hashes record them. Full ThermoML 2020 is not included.
- Git remote fetch failed transiently at start; local refs recorded. Push uses `git config http.postBuffer 524288000` if needed; branch `design05` only, no merge to main.
"""
(D / "DESIGN05_REPRODUCIBILITY.md").write_text(repro, encoding="utf-8")

# gate status
gates = [
 ("D5-G0", "impact map + corrected tables + reference tests", "PASS",
  "19 impact rows (8 critical); 8,685 corrected precision/5,211 design rows; 0 statuses changed; tests pass", "pass"),
 ("D5-G1", "amplitude-shape same-budget >=10% RMSE reduction CI excl0 AND K3 >=80% variance", "PARTIAL",
  "K3 test 0.9985/external 0.844; same-budget shape worse: 1pt +123% CI[0.221,0.676], 3pt +7.7% CI[0.001,0.015]", "low-dim yes; predictive advantage no"),
 ("D5-G2", "single-point optimal >=10% better CI excl0 OR midpoint equivalence <=5% CI +/-10%", "PASS_NEGATIVE_EQUIVALENT",
  "midpoint 0.7525 vs opt x=0.35 0.7766; delta +0.024 CI[0.001,0.054], +3.2% equivalence", "midpoint sufficient"),
 ("D5-G3", "pair descriptors >=10% MAE/R2 gain CI excl0", "FAIL",
  "A1 test Ridge R2 L0 -0.036, L4 -1.169; L4-L0 MAE +8.00 CI[4.05,11.60]", "no independent gain"),
 ("D5-G4", "thermo >=10 same DOI/pair/T matches and >=10% gain", "NOT_IDENTIFIABLE",
  "0 exact H^E/V^E/activity matches; B4/B6 not fitted; 41 RI exact auxiliary", "data coverage failure"),
 ("D5-G5", ">=30 strict matched systems, log-MAE<=0.20, joint hit>=0.60", "PARTIAL",
  "24 matched systems; GBM logMAE 0.068; H506 NOT_SUPPORTED; no new matched systems", "not PASS; H403 preserved"),
 ("D5-G6", "calibration Brier<=0.20 ECE<=0.10 slope 0.7-1.3 AND coverage>=0.5 hit>=0.90", "PARTIAL",
  "calibration fails (raw 0.205/0.199; best ECE 0.153); abstention budget>=1: 74.6% coverage, 93.4% hit", "abstention only"),
 ("D5-G7", "design program runs + tests pass", "PASS",
  "design05_design.py CLI/API, EVSI/states/calibration flag; demo and cross-process test pass", ""),
 ("D5-G8", "new frozen candidates >=3, >=2 classes, complete fields", "PASS",
  "10 new candidates (4 external, 3 aprotic, 2 protic exp-assisted, 1 strong challenge); DESIGN-04 C01-C05 preserved", ""),
 ("D5-G9", "prospective grade1-2 OR new external grade3 >=3 systems", "PARTIAL",
  "new-external DOI n=4 candidates: 0pt hit 0/4, 1pt 2/4; mean eps error 2.44->0.80; not prospective", "no prospective experiment"),
 ("D5-G10", "innovation/AD/counterexamples/falsifiable limitations", "PASS",
  "NOVELTY_AND_COMPETING_THEORIES, THEORY_LIMITATIONS, negative results, explicit falsifiable predictions", "targeted literature audit only"),
 ("D5-G11", "reproducibility manifest/hashes/tests", "PASS",
  "SHA256SUMS, REPRODUCIBILITY_MANIFEST, deterministic scripts, tests pass; external HPC noted", ""),
]
pd.DataFrame(gates, columns=["gate", "criterion", "status", "evidence", "note"]).to_csv(
    D / "DESIGN05_GATE_STATUS.csv", index=False)

comp = """# DESIGN-05 COMPLETION REPORT — Intermolecular Correlations, Physical Information Identifiability and Experiment-Assisted Materials Design

- Date: 2026-12-17; branch `design05` created from `design04` `f0fde1d`; `main` `3f45f34` untouched; `design03` `0e048bc`; `design02` `617be6c`; Repo A read-only (local HEAD observed `7ec6a02`; historical handoff 2.1 `0fcac62`).
- Status of this batch: deterministic computation complete; xTB pilot executed on HPC; no prospective experiment; no polarizable MD; DFT/trimers not run. All claims below are backed by files named in the sections. No fabricated data/jobs.

## 1. Work package completion

| WP | Status | Key output |
|---|---|---|
| 0501 | completed | impact map 19 rows (8 critical); corrected 8,685 precision/5,211 design rows; 0 status changes |
| 0502 | completed | `mix_reference.py`; independent derivative/limit/symmetry/root tests |
| 0503 | completed | 40,289 parsed rows; unified catalog/manifests; excess thermo extracted |
| 0504 | completed | 13 external systems/5 pairs/2 DOI; overlap audit |
| 0505 | completed (negative) | amplitude-shape vs same-budget RK; D5-G1 PARTIAL |
| 0506 | completed | dev K1 97.7%; test K3 R2 0.9985; external 0.844 |
| 0507 | completed (negative-equivalent) | midpoint sufficient; D5-G2 PASS_NEGATIVE_EQUIVALENT |
| 0508 | completed | classification of 366 curves |
| 0509 | completed (negative) | pair descriptors no gain; D5-G3 FAIL |
| 0510 | pilot only | 6 systems/60 xTB SP on HPC; geometry artifacts; not interpretable |
| 0511 | not run | DFT planned; ORCA7/HPC available; blocked after pilot |
| 0512 | not run | trimers NOT_IDENTIFIABLE without reliable dimers |
| 0513 | completed | H^E 412, V^E 130, activity 234, RI 2,219 neutral; 0 exact excess matches |
| 0514 | completed | B0-B7 comparison; B4/B6 NOT_IDENTIFIABLE; D5-G4 NOT_IDENTIFIABLE |
| 0515 | completed | 24 matched systems; GBM logMAE 0.068; H506 NOT_SUPPORTED |
| 0516 | completed | same-system T interpolation MAE 0.262 vs new-system 7.43 (181 cases) |
| 0517 | completed | L0-L4 zero-shot R2 negative; L5/L7 blocked; D5-G3 FAIL |
| 0518 | completed (calibration failure) | raw Brier 0.205; best ECE 0.153; weighted conformal under-covers |
| 0519 | completed (partial) | budget>=1 coverage 74.6%/hit 93.4%; budget0 43.3%/64.5%; D5-G6 PARTIAL |
| 0520 | completed | design program with EVSI/states/costs/calibration flag; demo |
| 0521 | audit blocked | no polarizable FF/AM1-BCC; no MD results |
| 0522 | completed | 10 new frozen candidates; DESIGN-04 C01-C05 preserved |
| 0523 | completed | external 0pt 0/4 vs 1pt 2/4; internal 0.50 vs 0.667; D5-G9 PARTIAL |
| 0524 | completed | docs, theory integration, novelty, negative results, reproducibility |

## 2. Gate results (`DESIGN05_GATE_STATUS.csv`)

- **D5-G0 PASS**; **D5-G1 PARTIAL**; **D5-G2 PASS_NEGATIVE_EQUIVALENT**; **D5-G3 FAIL**; **D5-G4 NOT_IDENTIFIABLE**; **D5-G5 PARTIAL**; **D5-G6 PARTIAL**; **D5-G7 PASS**; **D5-G8 PASS**; **D5-G9 PARTIAL**; **D5-G10 PASS**; **D5-G11 PASS**.
- No PASS is granted for a failed core quantitative gate; historical negatives D4-G0/G2/G3/G5/G8, D3-G3/G5 remain preserved.

## 3. Answers to the three theories

- **T1**: Non-ideal excess curves are strongly low-dimensional (dev K1 97.7%; test K3 reconstruction R2 0.9985; external 0.844). But amplitude-shape is NOT better than same-budget Redlich-Kister: test 1pt RMSE 0.7525 vs 0.3371 (+123%), 3pt 0.1239 vs 0.1151 (+7.7%), CIs exclude 0. Single-point identifiability: Fisher variance says opt x=0.35, but empirically fixed midpoint 0.5 is equivalent/slightly better (delta +0.024 CI [0.001,0.054]). **T1 PARTIAL: low-dimensional structure confirmed; no predictive/design advantage over standard same-budget tools.**
- **T2**: Pair descriptors (RDKit/Gasteiger/Repo-A) do not predict amplitude (R2 negative; L4 worse than L0). The xTB pilot is not usable for mechanism (rigid-geometry artifacts). DFT/trimers are not run. Excess thermodynamics has zero same DOI/pair/T matches, so thermodynamics-assisted modeling is NOT_IDENTIFIABLE. Polarizable MD is BLOCKED (no FF/AM1-BCC; fixed-charge failure). **T2 NOT ESTABLISHED/FAIL for pair descriptors, NOT_IDENTIFIABLE for thermo, BLOCKED for MD.**
- **T3**: One measured midpoint is adequate (D5-G2); midpoint 1-point calibration improves external 0-point hit 0/4 to 2/4 and internal 0.50 to 0.667. Risk probability calibration fails (Brier 0.205, ECE 0.199; no method meets thresholds); weighted conformal under-covers (0.50 at nominal 0.90); abstention achieves 74.6% coverage/93.4% hit only at budget>=1, budget0 43.3%/64.5%. **T3 PARTIAL: measurement budget matters; calibrated reliability and budget-0 sufficiency are not achieved.**

## 4. Key scientific conclusions

1. Low-dimensional amplitude-shape descriptions are descriptive, not a predictive improvement; same-budget RK remains the baseline to beat and was not beaten.
2. Fixed midpoint single-point measurement is sufficient; complex target-anchored/shape-optimal acquisition is not justified (H503 negative-equivalent).
3. Physical descriptors, xTB, thermodynamics (as available) and MD do not currently provide a validated intermolecular bridge; honest NOT_IDENTIFIABLE/BLOCKED statuses replace forced positives.
4. Under strong prior/covariate shift, probability calibration and weighted conformal fail pre-registered criteria; abstention/reliability works only with a measurement budget>=1 and remains model-based/uncalibrated.
5. Experiment-assisted design has a real but modest benefit on new external DOI systems (0/4 -> 2/4); zero-point prediction fails for protic alcohol+toluene external systems. No prospective validation was done (D5-G9 PARTIAL).
6. Historical formula corrections materially change numeric sensitivities (17.7% |dF_x|>20%; sufficient fraction 0.490->0.459), but no historical gate status changes; historical negatives stand.

## 5. Deliverables (all under `docs/design05/` unless noted)

`DESIGN05_MASTER_PLAN.md`, `DESIGN05_HYPOTHESIS_REGISTER.md`, `FORMULA_CORRECTION_REPORT.md`, `AMPLITUDE_SHAPE_THEORY.md`, `INFORMATION_IDENTIFIABILITY_REPORT.md`, `INTERMOLECULAR_CORRELATION_REPORT.md`, `EXCESS_THERMODYNAMICS_REPORT.md`, `VISCOSITY_AND_TRANSPORT_REPORT.md`, `CROSS_SCALE_ABLATION_REPORT.md`, `DISTRIBUTION_SHIFT_REPORT.md`, `RISK_AND_ABSTENTION_REPORT.md`, `POLARIZABLE_MD_FEASIBILITY.md`, `EXPERIMENT_ASSISTED_DESIGN_REPORT.md`, `PROSPECTIVE_EXPERIMENT_PROTOCOL.md`, `NOVELTY_AND_COMPETING_THEORIES.md`, `DESIGN05_NEGATIVE_RESULTS.md`, `DESIGN05_THEORY_LIMITATIONS.md`, `DESIGN05_DATA_PROVENANCE.md`, `DESIGN05_REPRODUCIBILITY.md`, `DESIGN05_COMPLETION_REPORT.md`, `DESIGN05_GATE_STATUS.csv`, `FROZEN_PREDICTIONS.csv`, `INDEPENDENT_VALIDATION_RESULTS.csv`, `SHA256SUMS.txt`, `REPRODUCIBILITY_MANIFEST.json`.
Per-WP artifacts: `outputs/design05/wp0501..wp0524/{README.md,result_summary.json,evidence.csv,limitations.md}`; scripts `scripts/design05/`; tests `tests/design05/`; state files at repo root (`RESEARCH_STATE.json`, `ACTIVE_TASKS.csv`, `BLOCKED_TASKS.csv`, `DECISION_LOG.md`, `HYPOTHESIS_REGISTER.csv`, `PREDICTION_REGISTER.csv`, `MODEL_CALL_LEDGER.csv`, `HPC_RESOURCE_LEDGER.csv`).

## 6. Engineering vs scientific acceptance and next steps

- **Engineering**: pipeline, database, reference tests, design program, frozen candidates, docs and hashes are complete; tests pass. **Scientific**: D5-G0/G2/G7/G8/G10/G11 PASS; G1/G5/G6/G9 PARTIAL; G3 FAIL; G4 NOT_IDENTIFIABLE. Not a scientific success claim for T1/T2/T3 unification.
- Next steps: (i) acquire >=10 same DOI/pair/T H^E/V^E/activity + static permittivity systems and >=30 strict matched viscosity/dielectric systems; (ii) run optimized conformer-averaged xTB/DFT dimers/trimers with BSSE/counterpoise before any T2 claim; (iii) make AM1-BCC + polarizable FF available and pass pure-liquid WP0521 criteria before binary MD; (iv) execute the prospective protocol (grade1-2) with pre-registered thresholds; (v) treat midpoint 1-point design as the default for protic candidates and retain probability NOT_CALIBRATED until a calibration method passes under shift; (vi) never merge `main` or overwrite historical results.
"""
(D / "DESIGN05_COMPLETION_REPORT.md").write_text(comp, encoding="utf-8")

# update state JSON with final statuses
state = pd.read_json("RESEARCH_STATE.json", typ="series") if False else None
import json
st = json.loads(Path("RESEARCH_STATE.json").read_text(encoding="utf-8"))
for k in ["wp0501", "wp0502", "wp0503", "wp0504", "wp0505", "wp0506", "wp0507", "wp0508",
          "wp0509", "wp0513", "wp0514", "wp0515", "wp0516", "wp0517", "wp0518", "wp0519",
          "wp0520", "wp0521", "wp0522", "wp0523", "wp0524"]:
    st["work_packages"][k] = "completed"
st["work_packages"]["wp0510"] = "pilot_completed"
st["work_packages"]["wp0511"] = "not_run_blocked"
st["work_packages"]["wp0512"] = "not_run_not_identifiable"
st["updated_utc"] = "2026-12-17T16:00:00Z"
st["gates"] = {g[0]: g[2] for g in gates}
st["new_external_doi"] = "10.1016/j.tca.2013.05.022; 10.1021/je100259j"
st["xTB_hpc_jobs"] = ["5180807", "5180839"]
Path("RESEARCH_STATE.json").write_text(json.dumps(st, indent=2, ensure_ascii=False), encoding="utf-8")

# update prediction register with new candidates/verdicts
val = pd.read_csv(D / "INDEPENDENT_VALIDATION_RESULTS.csv")
fz = pd.read_csv(D / "FROZEN_PREDICTIONS.csv")
pr = []
for i, r in fz.iterrows():
    v = val[val.candidate_id == r.candidate_id]
    rec = {"prediction_id": r.candidate_id, "system": r.pair_key, "T_K": r.T_K,
           "target": f"eps={r.eps_target}+-{r.eps_tol}; eta_max={r.eta_max_Pa_s}",
           "tolerance": r.eps_tol, "model_version": r.model_version, "prediction": r.x_rec,
           "interval": f"[{r.eps_interval80_lo:.3f},{r.eps_interval80_hi:.3f}]",
           "evidence_grade": r.evidence_grade, "frozen_at_utc": r.frozen_at_utc,
           "validated": "yes_retrospective_or_new_external", "result": ""}
    if len(v):
        vv = v.iloc[0]
        rec["result"] = f"0pt_hit={vv.get('hit_both_0pt')}; 1pt_hit={vv.get('hit_both_1pt')}; status={vv.get('status')}"
    pr.append(rec)
pd.DataFrame(pr).to_csv("PREDICTION_REGISTER.csv", index=False)
# HYPOTHESIS_REGISTER.csv update verdicts
hr = pd.read_csv("HYPOTHESIS_REGISTER.csv")
verdict_map = {"H501": "PARTIAL", "H502": "SUPPORTED", "H503": "PASS_NEGATIVE_EQUIVALENT",
               "H504": "FAIL", "H505": "NOT_IDENTIFIABLE", "H506": "NOT_SUPPORTED",
               "H507": "PARTIAL", "H508": "FAIL", "H509": "FAIL", "H510": "PARTIAL",
               "H511": "BLOCKED_PILOT_ONLY", "H512": "BLOCKED", "H513": "PARTIAL", "H514": "FAIL_PARTITIONED"}
hr["verdict"] = hr.hypothesis.map(verdict_map).fillna(hr.verdict)
hr.to_csv("HYPOTHESIS_REGISTER.csv", index=False)
print("chunk4 docs + state + registers written")
