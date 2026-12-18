# DESIGN-05 MASTER PLAN — Intermolecular Correlations, Physical Information Identifiability and Experiment-Assisted Materials Design

- Date: 2026-12-17; branch `design05` created from `design04` `f0fde1d`; `main` `3f45f34`; `design03` `0e048bc`; `design02` `617be6c`.
- Repository state at start: local `design04` = `f0fde1d`, working tree has pre-existing unrelated modifications (not committed); remote fetch attempt for this batch failed with a transient connection reset, so local tracking refs (`origin/design04 = f0fde1d`, `origin/main = 3f45f34`) are recorded without assuming an unseen update. Repo A local HEAD observed `7ec6a02` (advanced beyond historical 2.1 `0fcac62`); Repo A was read-only; handoff files remain the DESIGN-04 read-only copies in `data/design04/repoA_handoff` (hashes recorded in design04 `cross_repo_audit.json`).
- Preserved historical negatives: D4-G0 PARTIAL, D4-G2 FAIL, D4-G3 PARTIAL, D4-G5 FAIL, D4-G8 NOT_ACHIEVED, D3-G3 FAIL, D3-G5 FAIL, historical G2 FAIL, historical G5/G6 NOT_ACHIEVED, CRAFT training overlap, fixed-charge MD dielectric failure, no stable independent gain from Repo-A descriptors.
- All DESIGN-04/05 calculations use corrected mole-fraction/volume-fraction physics (`outputs/design04/error_theory`, verified by independent reference in `scripts/design05/mix_reference.py`). DESIGN-04's M8 gain is explicit budget-1 information, never a zero-measurement model.

## 1. Scientific hypotheses and theory chain

- **T1**: non-ideal response amplitude-shape separation and low-dimensional identifiability (`E_eps = eps_mix - F_ref = A s(x)`).
- **T2**: bridge from isolated-molecule physics (structure, static DFT, polarization, local coordination, pair interactions, excess thermodynamics, simulation) to liquid macroscopic properties.
- **T3**: relationship between required physical information, experimental budget and reliability for a design target.

Each theory may PASS/PARTIAL/FAIL; no unification is forced. Targeted falsifiable hypotheses H501-H514 are in `DESIGN05_HYPOTHESIS_REGISTER.md`.

## 2. Work packages

| WP | Content | Primary outputs |
|---|---|---|
| 0501 | Historical x/phi formula impact tracking + corrected tables | `FORMULA_CORRECTION_REPORT.md`, `outputs/design05/wp0501` |
| 0502 | Independent numerical/software audit of mixing rules | `scripts/design05/mix_reference.py`, `tests/design05` |
| 0503 | Unified property database (eps, n, rho, eta, H^E, V^E, activity, phase, T/P) | `outputs/design05/wp0503` |
| 0504 | External independent validation manifests + overlap audit | `outputs/design05/wp0504` |
| 0505 | Amplitude-shape decomposition | `AMPLITUDE_SHAPE_THEORY.md`, wp0505 |
| 0506 | Effective information dimension (SVD/fPCA) | `wp0506`, amplitude report |
| 0507 | Single-point identifiability; optimal design | `INFORMATION_IDENTIFIABILITY_REPORT.md`, wp0507 |
| 0508 | Non-ideal response classification | `wp0508`, amplitude report |
| 0509 | Low-cost pair descriptors | `INTERMOLECULAR_CORRELATION_REPORT.md`, wp0509 |
| 0510 | Pair xTB pilot (6 systems, AA/AB/BB, 2 orientations) | wp0510 |
| 0511 | Pair DFT validation (ORCA r2SCAN-3c) | not run (blocked after pilot) |
| 0512 | Many-body/trimer non-additivity | not run (NOT_IDENTIFIABLE) |
| 0513 | Excess thermodynamics database/matching | `EXCESS_THERMODYNAMICS_REPORT.md`, wp0513 |
| 0514 | Thermodynamics-assisted dielectric models B0-B7 | wp0514 |
| 0515 | Viscosity / excess activation free energy | `VISCOSITY_AND_TRANSPORT_REPORT.md`, wp0515 |
| 0516 | Temperature transfer | wp0516 |
| 0517 | Cross-scale information-level ablation L0-L7 | `CROSS_SCALE_ABLATION_REPORT.md`, wp0517 |
| 0518 | Distribution shift, calibration, weighted conformal | `DISTRIBUTION_SHIFT_REPORT.md`, wp0518 |
| 0519 | Information insufficiency and abstention states | `RISK_AND_ABSTENTION_REPORT.md`, wp0519 |
| 0520 | Experiment-assisted multiproperty design program | `EXPERIMENT_ASSISTED_DESIGN_REPORT.md`, `scripts/design05/design05_design.py` |
| 0521 | Polarizable MD technical recovery/feasibility | `POLARIZABLE_MD_FEASIBILITY.md`, wp0521 |
| 0522 | New frozen candidate pool | `FROZEN_PREDICTIONS.csv`, wp0522 |
| 0523 | Independent validation of frozen candidates (0 vs 1 point) | `INDEPENDENT_VALIDATION_RESULTS.csv`, wp0523 |
| 0524 | Theory integration, literature audit, final documents | `NOVELTY_AND_COMPETING_THEORIES.md`, completion report |

## 3. Frozen data and evaluation protocol

- Development: design01 dev 13 DOI / 36 pairs / 2,278 points and dev design tasks (1,341), used for fitting/shape bases/calibration only.
- Historical test: design01 independent test 22 DOI / 83 pairs / 2,788 points / 1,737 tasks; treated as **already viewed historical** evidence, never as a fresh external confirmation.
- New external data: 13 new systems / 5 pairs / 2 DOI / 124 points from local 165 ThermoML XMLs not used by design01-04 (alcohol + toluene at 303/313/323 K; glycerol+water); endpoint provenance is recorded (same-DOI x=1 / pure x=0 from other DOI or nearest-T pure data). Composition conversions (volume/mass fraction to mole fraction) use pure density/MW and are flagged.
- Calibration: dev OOF and design03 holdout DOIs for calibration only; test/new-external labels never used for calibration, weights or model selection. Domain weights use test features only (transductive covariate-shift correction) and are labelled.
- Evaluation: DOI-cluster bootstrap (>=500-2000 resamples), paired differences, explicit denominators, separate evidence grades 1-5.

## 4. Pre-registered acceptance criteria (frozen before new confirmatory computations)

| Gate | Criterion |
|---|---|
| D5-G0 | Complete historical formula impact map; corrected tables; independent reference matches finite differences (rel err <=1e-3), pure limits/symmetry/units/multi-root tests pass; no historical status changed. PASS if all; PARTIAL if minor omissions; FAIL otherwise. |
| D5-G1 | Amplitude-shape/low-dim independent test: same-budget (1pt and 3pt) shape model reduces RMSE >=10% vs RK with DOI-cluster 95% CI excluding 0, AND dev K=3 basis explains >=80% variance on independent test curves. PASS if both; PARTIAL if one; FAIL otherwise. |
| D5-G2 | Single-point value: shape-optimal x_m reduces reconstruction RMSE >=10% vs midpoint with CI excluding 0, OR midpoint equivalence (|relative change| <=5% and CI within +/-10%). PASS if positive or equivalence; PARTIAL if inconclusive; FAIL otherwise. |
| D5-G3 | Pair descriptors independent value: held-out MAE/R2 improvement >=10% over structural baseline with CI excluding 0. PASS if both coefficient and CI criteria; PARTIAL if signal with CI crossing 0; FAIL otherwise. |
| D5-G4 | Excess thermodynamic gain: >=10 same DOI/pair/T matched binary systems AND B4/B6 vs B0-B3 RMSE improvement >=10% with CI excluding 0. PASS if both; NOT_IDENTIFIABLE if matched systems <10 (report exploratory only); PARTIAL if matched but CI crosses 0. |
| D5-G5 | Viscosity + dielectric joint independent validation: >=30 strict same DOI/pair/T systems recovered AND held-out log-MAE <=0.20 AND joint hit >=0.60. PASS if all; PARTIAL if existing 24-system evidence + new transport analysis without new independent systems; FAIL otherwise. |
| D5-G6 | Risk calibration & abstention: primary calibration (dev/calibration only, no test labels) Brier <=0.20, ECE <=0.10, slope in [0.7,1.3]; AND >=50% coverage with observed hit >=90%. PASS if both; PARTIAL if one; FAIL otherwise. |
| D5-G7 | Experiment-assisted design program runs end-to-end, CLI+API, states/EVSI/calibration flag/costs, automated tests pass. PASS/FAIL. |
| D5-G8 | New frozen candidate pool >=3 candidates, >=2 chemical classes, complete freeze fields; old DESIGN-04 frozen candidates preserved. PASS if all; PARTIAL if fewer; FAIL otherwise. |
| D5-G9 | Prospective experiment or strict independent external evidence: PASS only evidence grade 1-2; PARTIAL if new external grade-3 DOI validation on >=3 systems under pre-registered decision; NOT_ACHIEVED otherwise. |
| D5-G10 | Explicit physical innovation, applicability domain, counterexamples, falsifiable conditions and limitations documented. PASS/PARTIAL/FAIL. |
| D5-G11 | Reproducibility: manifest/hashes, deterministic seeds, tests pass, key numbers regenerable from scripts. PASS/PARTIAL/FAIL. |

No threshold may be relaxed after unblinding. PASS/PARTIAL/FAIL/BLOCKED/NOT_IDENTIFIABLE/NOT_ACHIEVED are all allowed; engineering completion and scientific completion are reported separately.

## 5. Execution and state discipline

- State files: `RESEARCH_STATE.json`, `ACTIVE_TASKS.csv`, `BLOCKED_TASKS.csv`, `DECISION_LOG.md`, `HYPOTHESIS_REGISTER.csv`, `PREDICTION_REGISTER.csv`, `MODEL_CALL_LEDGER.csv`, `HPC_RESOURCE_LEDGER.csv`.
- Deterministic computations are done by scripts; one model turn (this batch); no fabricated tools/jobs/data.
- Final assertions of what was achieved are in `DESIGN05_COMPLETION_REPORT.md` and `DESIGN05_GATE_STATUS.csv`.
