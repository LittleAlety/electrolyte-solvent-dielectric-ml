from pathlib import Path
D = Path("docs/design05"); D.mkdir(parents=True, exist_ok=True)

dist = """# DISTRIBUTION SHIFT REPORT (WP0518)

- Date 2026-12-17; script `scripts/design05/wp0518_0519_calibration_abstention.py`.
- Test labels are used ONLY for final metric evaluation; model fitting, Platt/isotonic calibration and domain weights use dev labels and (for weights) test features only. No test-label calibration.

## 1. Shift decomposition

`outputs/design05/wp0518/shift_decomposition.json`:
- **Prior shift**: dev fail rate 0.144 vs historical test fail rate 0.443 (3.1x). Stratum proportions change modestly (dev protic 0.678/aprotic 0.282/water 0.040; test 0.751/0.192/0.057).
- **Covariate shift**: a logistic domain classifier on the 14 risk features separates dev from test with AUC 0.785. Feature means shift strongly, e.g. contrast_rel 0.83 -> 1.25, abs_F_x 11.6 -> 21.2, model_spread 2.05 -> 5.09, endpoint error 8.32 -> 10.82. Weighted dev Brier 0.116 vs raw test Brier 0.205.
- **Conditional shift / residual calibration error**: even after domain weighting, test calibration remains poor (below); the shift is not fully removed by feature reweighting (dev/test feature sampling and missingness differ).

## 2. Calibration methods (test set, n=1,737)

| method | AUC | Brier | logloss | ECE | slope (logit) | intercept | hit@cov0.5 | max cov for hit0.9 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| raw_logistic | 0.857 | 0.205 | 0.614 | 0.199 | 1.180 | 1.641 | 0.700 | 0.25 |
| platt_devOOF | 0.857 | 0.203 | 0.615 | 0.199 | 1.108 | 1.554 | 0.700 | 0.25 |
| isotonic_devOOF | 0.827 | 0.184 | 0.913 | 0.153 | 0.158 | 0.200 | 0.683 | 0.25 |
| stratum_platt | 0.858 | 0.233 | 0.661 | 0.227 | 1.601 | 2.345 | 0.700 | 0.25 |
| weighted_platt_domain (primary) | 0.857 | 0.297 | 0.847 | 0.296 | 4.163 | 8.136 | 0.700 | 0.25 |
| stratum_prior_reweight_platt | 0.857 | 0.201 | 0.607 | 0.194 | 1.141 | 1.545 | 0.700 | 0.25 |

- No method meets Brier<=0.20, ECE<=0.10 and slope in [0.7,1.3]. Platt improves little (Brier 0.203, ECE 0.199); isotonic lowers Brier (0.184) but is over-confident/degenerate (slope 0.158) with worse logloss; domain-weighted Platt is unstable/worse (0.297). **Calibration criteria: FAIL** (H509 FAIL).
- The strongest raw AUC (0.857) survives shift, but reliability/calibration does not.

## 3. Weighted conformal and distribution-robust intervals

Assessed on a zero-shot pair-descriptor amplitude proxy (dev OOF calibration residuals, test residuals; alpha=0.1/0.2):
- alpha=0.10: unweighted split coverage 0.571, width 15.31; domain-weighted 0.498, width 12.67; stratum Mondrian 0.600, width 17.52; worst-DOI-cluster quantile 0.980, width 95.52.
- alpha=0.20: coverage 0.498 / 0.420 / 0.517 / 0.976.
Unweighted and weighted conformal under-cover badly under shift (nominal 0.9 -> 0.50-0.57); distribution-robust worst-cluster intervals cover but are ~6x wider and not useful. Weighted conformal also worsens coverage here due to unstable density ratios. This is an honest negative result (not claimed as a fix).

## 4. Verdict & limits

- **D5-G6 calibration component: FAIL**; overall D5-G6 is PARTIAL because abstention passes at budget>=1 (see RISK_AND_ABSTENTION_REPORT).
- Test labels never used for calibration/weights; domain weights use test features only and are transductive.
- The amplitude proxy is not the risk score; weighted conformal is evaluated on amplitude A1 intervals, not a calibrated probability. No method should be deployed as "calibrated" without external prospective validation.
"""
(D / "DISTRIBUTION_SHIFT_REPORT.md").write_text(dist, encoding="utf-8")

risk = """# RISK AND ABSTENTION REPORT (WP0519)

- Date 2026-12-17; script `scripts/design05/wp0518_0519_calibration_abstention.py`; outputs `wp0519/task_states.csv`, `state_summary.csv`, `threshold_sweep.csv`.
- States assigned without using test labels; threshold p_hit>=0.8 (fixed), unreachable from corrected Looyenga reachability / target-in-endpoint-range, OOD = water stratum or T outside dev range.

## 1. State counts and reliability (1,737 base tasks x budgets)

| budget | state | n | coverage | hit rate |
|---:|---|---:|---:|---:|
| 0 | INFORMATION_SUFFICIENT | 752 | 0.433 | 0.645 |
| 0 | ADDITIONAL_MEASUREMENT_REQUIRED | 544 | 0.313 | 0.377 |
| 0 | MODEL_OUT_OF_DOMAIN | 171 | 0.098 | 0.398 |
| 0 | TARGET_UNREACHABLE | 270 | 0.155 | 0.774 |
| 1 | INFORMATION_SUFFICIENT | 1,296 | 0.746 | 0.934 |
| 1 | MODEL_OUT_OF_DOMAIN | 171 | 0.098 | 0.678 |
| 1 | TARGET_UNREACHABLE | 270 | 0.155 | 0.948 |
| 3 | INFORMATION_SUFFICIENT | 1,296 | 0.746 | 1.000 |
| 3 | MODEL_OUT_OF_DOMAIN | 171 | 0.098 | 1.000 |
| 3 | TARGET_UNREACHABLE | 270 | 0.155 | 1.000 |

- At budget 0, "sufficient" coverage is 43.3% with hit only 64.5%: NOT reliable; additional measurement is required for many tasks (31.3%).
- At budget 1, INFORMATION_SUFFICIENT reaches 74.6% coverage with 93.4% hit -> meets the pre-registered >=50% coverage / >=90% hit criterion; budget 3 is 74.6% / 100%.
- INSUFFICIENT_INFORMATION occurs at budget 3 only for tasks below p_hit 0.8 (zero in this dataset because all remaining task-budget rows reached high p_hit).
- Threshold sweep (`threshold_sweep.csv`): at budget 0, max coverage at hit>=0.9 is <=0.25 (H510/H509 limitation); at budget 1, higher coverage/hit trade-off is available.

## 2. Verdict

- **D5-G6 = PARTIAL**: abstention criterion passes at budget>=1 (74.6% coverage, 93.4% hit), but probability calibration fails (Brier/ECE/slope; see DISTRIBUTION_SHIFT_REPORT) and budget-0 reliability is poor.
- **H510 = PARTIAL**; **H509 = FAIL**. Abstention cannot substitute for calibrated probabilities: the state labels are model-based and inherit miscalibration at budget 0.
- Historical D4-G3 PARTIAL and D3-G3 FAIL remain unchanged; this work does not claim they are repaired.

## 3. Limits

- p_hit is the design04 model probability, not a calibrated probability; thresholds fixed at 0.8; OOD rule is simple (water/T), not a learned applicability domain; pair-identity OOD was too strict and was not used.
- The state machine uses model-based expected hit, not measured outcomes; for prospective deployment, states must be accompanied by the calibration caveat and a measurement plan.
"""
(D / "RISK_AND_ABSTENTION_REPORT.md").write_text(risk, encoding="utf-8")

md = """# POLARIZABLE MD FEASIBILITY REPORT (WP0521)

- Date 2026-12-17; script `scripts/design05/wp0521_md_audit.py`; audit `outputs/design05/wp0521/md_feasibility_audit.json`.
- **Status: BLOCKED_ENVIRONMENT_INCOMPLETE**; no production MD, no dielectric/viscosity/density/mechanism claim.

## 1. Software/hardware audit

- Local conda_md env (`E:/conda_md/python.exe`, surveyed by script):
  - OpenMM available (platforms Reference/CPU/OpenCL); RDKit 2026.09.2; openff.toolkit/interchange present (prior audit versions: OpenMM 8.6.1, openff.toolkit/interchange/OpenFF).
  - **AM1-BCC charge assignment FAILS**: `Molecule.assign_partial_charges('am1bcc')` raises "No registered toolkits can provide ..."; AmberTools/sqm/NAGL absent. Gasteiger/MMFF charges are not acceptable substitutes for polar solvent dielectric modeling.
  - openmmforcefields, parmed, mdtraj missing; no AMOEBA/Drude/fluctuating-charge parameter set installed.
- HPC WHU `202.114.96.180` (SSH reachable): ORCA7, xTB 6.7.1, GROMACS 2025-cpu/gpu modules; `hpxg` (1-day limit, mix/alloc nodes) and `hpib`; existing user job 5173006 running; **no polarizable/AMOEBA/Drude parameter files found**; no MD job submitted. xTB pilot jobs 5180807/5180839 were submitted for WP0510 (not MD) and completed.
- Prior evidence: fixed-charge MD dielectric gate failed (design02/03: 1/12 pass, 11/12 underestimated; B778 BLOCKED); no validated polarizable route currently.

## 2. Pre-registered feasibility criteria (all must pass before production)

1. Complete validated force-field parameters for one neutral pure liquid (polarizable/Drude/fluctuating-charge if dielectric objective).
2. Stable energy/T/P trajectory; density within 2% of experiment.
3. Polarization stability (no charge/Drude catastrophe).
4. Appropriate dielectric definition for a neutral liquid (dipole fluctuations; conducting boundary conditions documented).
5. >=3 independent repeats and finite-size check.
6. Block bootstrap / effective sample size convergence for dielectric and viscosity separately.

## 3. Decision

- **BLOCKED** on criteria 1 and 2 (no force field / charge model), and prior fixed-charge failure. The correct action is to recover a polarizable workflow (AmberTools/NAGL for AM1-BCC; AMOEBA/Drude/fluctuating-charge parameter coverage) before any binary MD; otherwise report MD as blocked.
- Fallback work used the batch time for WP0509 descriptors, WP0510 xTB pilot, WP0513-16 thermo/transport, WP0518-19 calibration/abstention, WP0520 design program.
- No unverified force field was run to fabricate a dielectric result; future polarizable MD must record exact versions/parameters/jobs/hashes and gate on pure-liquid validation first.
"""
(D / "POLARIZABLE_MD_FEASIBILITY.md").write_text(md, encoding="utf-8")

exp = """# EXPERIMENT-ASSISTED DESIGN REPORT (WP0520/WP0522/WP0523)

- Date 2026-12-17; scripts `scripts/design05/design05_design.py`, `wp0522_freeze_validate.py`; outputs `wp0520/`, `wp0522/`, `wp0523/`, `FROZEN_PREDICTIONS.csv`, `INDEPENDENT_VALIDATION_RESULTS.csv`.

## 1. Extended design program (WP0520)

`design05_design.py` wraps DESIGN-04 `multiproperty_design.design_candidate` and adds:
- measurement budget (0..3) and per-property costs (`cost_eps`, `cost_eta`);
- expected value of information (EVSI) for epsilon or viscosity measurements across x grid (0.15..0.85), using Gaussian linearized amplitude-shape priors (dev A1 variance; viscosity excess variance; 5% epsilon / 0.05 log-viscosity assumed measurement noise); ranking by expected joint-hit-probability gain, and per-unit-cost gain when costs differ;
- **probability calibration flag**: `probability_calibration = "NOT_CALIBRATED"` (explicit; no calibrated probability claimed, consistent with D4-G3/D5-G6);
- explicit states: `INFORMATION_SUFFICIENT`, `ADDITIONAL_MEASUREMENT_REQUIRED`, `MODEL_OUT_OF_DOMAIN`, `TARGET_UNREACHABLE`, `INSUFFICIENT_INFORMATION`;
- outputs: recommended formulation (x, eps/eta predictions, 80/95% intervals), feasible x intervals, joint hit probability (raw only), next measurement (property, x, cost, EIV), applicability domain, missing information, rejection reason, stability proxy.
- Demo (`wp0520/demo_assisted.json`): aprotic matched pair `HDGQICNBXPAKLR...|LPSXSORODABQKT...`, T=303.15, eps target 2.06±0.5, eta cap 0.002, budget 1 -> raw joint hit prob 1.0, Gaussian current 1.0, state INFORMATION_SUFFICIENT, best next measurement epsilon at x=0.15 with ΔEIV 2.3e-6 (tiny because already in tolerance), probability still NOT_CALIBRATED. CLI `--pair/--T/--eps-target/...` works; deterministic across processes (test).

## 2. New frozen candidate pool (WP0522)

DESIGN-04's frozen C01-C05 file is untouched (hash verified in test). New pool in `docs/design05/FROZEN_PREDICTIONS.csv` (10 candidates; 4 classes):
- **External new-DOI protic (4)**: methanol/toluene 303 K & 313 K, ethanol/toluene 303 K, propan-1-ol/toluene 303 K, DOI `10.1016/j.tca.2013.05.022`, target eps = endpoint midpoint, tol max(1.0, 5%); model design05g vol_linear with ideal pure-density phi; 0-point x_rec frozen before validation.
- **Internal aprotic low-risk (3)**: LAIUFBH.../LPSX... at 303.15 & 313.15 K; HDGQ.../LPSX... at 293.15 K (new T vs C03 at 303.15).
- **Internal protic experiment-assisted (2)**: nitromethane/2-methoxyethanol? (designated protic_exp_assisted pair LYGJENNIWJXYER|XNWFRZJHXBZDAG) at 303.15 & 313.15 K.
- **Strong nonideal challenge (1)**: nitromethane/2-butoxyethanol at 313.15 K.
Freeze fields: identity, T, endpoints, eps target/tol, eta cap (internal), x_rec, pred eps/eta, 80% intervals, raw joint hit prob, `probability_calibration=NOT_CALIBRATED`, model version, measurement plan (1-point at x nearest 0.5, fit RK1 residual, recompute x_rec), decision threshold, evidence grade, x interval, timestamp, git commit, novelty class. `D5-G8 = PASS` (>=3 candidates, >=2 classes, fields complete).

## 3. Independent validation (WP0523): 0-point vs 1-point design

`docs/design05/INDEPENDENT_VALIDATION_RESULTS.csv` (scored after freeze):
- **External new DOI (n=4)**: 0-point hit 0/4 (0.00); 1-point hit 2/4 (0.50); mean |eps error| 2.44 -> 0.80. The 0-point model fails on the new DOI; one midpoint measurement plus RK1 correction halves errors but still hits only half. External candidate curves are new-DOI (never used in design01-04) but endpoints have mixed provenance (toluene pure nearest-T from other DOI) and validation is not prospective.
- **Internal matched (n=6)**: eps hit 0.50 (0pt) -> 0.667 (1pt); eta hit 1.00 both; joint hit_both 0.50 -> 0.667. These are retrospective matched systems (`evidence_grade 5`), not new experiments.
- **D5-G9 = PARTIAL_EXTERNAL_NEW_DOI** (new external evidence on >=3 systems; not grade 1-2 prospective). **H513 = PARTIAL**. This tests the real benefit of 1-point experiment-assisted design vs 0-point: a consistent positive but modest gain; 0-point protic design is not reliable.

## 4. DESIGN-04 C01/C02 failure investigation

DESIGN-04 C01 (nitromethane/2-butoxyethanol 303.15) and C02 (nitromethane/2-methoxyethanol 298.15) failed under zero-point classical prediction (protic strong nonideal systems). Analysis: both are protic with strong negative excess amplitude; a zero-point rules model (vol_linear/Looyenga) cannot capture the excess shape/amplitude; a 1-point measurement substantially reduces errors (as seen externally and internally), but does not guarantee hit at the same tolerance. New internal protic candidates retain this risk and are flagged experiment-assisted, not low-risk. The historical C01/C02 frozen records are preserved and are not retroactively changed.

## 5. Limits

- No prospective experiment was performed; external validation is new-external retrospective (grade 3) and internal is retrospective (grade 5).
- External systems lack viscosity constraints; internal targets are extracted from measured curves (not independent new measurements); tolerance/target choices affect hit rates.
- Probability is NOT_CALIBRATED; states/EVSI are model-based and should not be presented as calibrated risk. 1-point validation uses a measured midpoint value and is an experiment-assisted forecast, not a zero-measurement result.
"""
(D / "EXPERIMENT_ASSISTED_DESIGN_REPORT.md").write_text(exp, encoding="utf-8")

proto = """# PROSPECTIVE EXPERIMENT PROTOCOL (for future work; NOT executed in DESIGN-05)

## 0. Status

No prospective experiment was performed in DESIGN-05. This protocol is frozen for future execution; results here are retrospective/new-external only (D5-G9 PARTIAL). It must be executed without changing thresholds after seeing data.

## 1. Candidate set and pre-registration

Use the 10 candidates in `docs/design05/FROZEN_PREDICTIONS.csv` (or a pre-registered subset):
- 4 external new-DOI protic candidates (alcohol+toluene, 303-313 K) for 0-point vs 1-point comparison;
- 3 internal aprotic low-risk candidates (hydrocarbon pairs, 293-313 K);
- 2 internal protic experiment-assisted candidates;
- 1 strong nonideal protic challenge.
Before any measurement, record: candidate ID, pair/InChIKey, batch/purity, T, target eps and tolerance, eta cap, x_rec (0-point), planned measurement composition(s) (1-point midpoint x=0.5; optionally 3-point grid or D-optimal {0.15,0.5,0.85}), decision rule, timestamp, git commit, and SHA256 of frozen files. Do not alter targets/tolerances after measurement.

## 2. Materials and sample preparation

- Neutral binary solvent mixtures only (no salt/ternary extrapolation); purity >=99% (GC) or documented; water content controlled (Karl Fischer; aim <100 ppm for aprotic, record for protic); degas; prepare at least 5 compositions including endpoints and the pre-registered x_rec/measurement x; use gravimetric preparation (mass fraction) with density conversion recorded; report actual mole and volume fractions with uncertainty.
- For external alcohol+toluene candidates, measure the missing x=0 pure toluene endpoint at the same T in the same laboratory run if possible (protocol targets mixed endpoint provenance).

## 3. Dielectric measurement

- Static permittivity: frequency scan (e.g., 1 kHz-1 MHz; extrapolate to zero frequency or use fixed low frequency validated against reference liquids); temperature control +/-0.05 K; calibration with certified reference liquids (e.g., cyclohexane, 1,4-dioxane, water or alcohol standards at each T); report cell constant, frequency, temperature, replicate count (>=3), and any DC conductivity correction. Do not confuse static permittivity with refractive index or high-frequency limit.
- Measure all planned compositions at each T; for the 0-point vs 1-point test, the midpoint point is used to fit the RK1 residual; the remaining points (including x_rec) are held out for validation.
- Acceptance: calibration standards within 1% of reference; replicate SD <=1% (or documented); no bubbles/drift.

## 4. Viscosity (internal candidates)

- Capillary or cone-plate rheometer with certified viscosity standards; temperature +/-0.05 K; shear-rate/Newtonian check; replicate >=3; report dynamic viscosity and density at each composition/T. Use pure endpoints and mixture measurements at the same T; fit Arrhenius/Arrhenius-excess as pre-registered. For external candidates without eta cap, viscosity is optional/secondary and reported separately.

## 5. Decision rules (pre-registered, unchanged from DESIGN-05)

- Hit: |eps_measured(x_rec)-eps_target| <= eps_tol; and, where an eta cap exists, eta_measured(x_rec) <= eta_max.
- 0-point prediction uses the frozen x_rec from the pre-registered model; 1-point prediction uses the measured midpoint value and the pre-registered RK1 residual correction, then recomputes x_rec; report both hits and errors.
- Also report calibration of hit probability (Brier, ECE, slope) on the newly measured set, using no labels from the new set for fitting; if calibration fails, report it as failed rather than re-labelling.
- Evidence grading: grade 1-2 prospective experiment with pre-registered frozen predictions; grade 3 new-external retrospective; grade 5 internal retrospective. D5-G9 PASS requires grade 1-2.

## 6. Required reporting and failure handling

- Report all measurements (including failures/missing), exact conditions, instrument calibration, uncertainty, deviations from protocol, and raw file hashes; store raw data outside the repo and small processed tables inside.
- If a candidate cannot be prepared/purified or measurement fails, record NOT_MEASURED and do not silently drop it; report both 0-point and 1-point metrics on the same set.
- Do not change thresholds, targets, model version or candidate set after unblinding. If protocol deviation is unavoidable, mark it and downgrade evidence grade.
- Reanalyze the combined external+routine data only after freezing a new plan; historical negative results (D3-G3/G5, D4-G0/G2/G3/G5/G8) remain unchanged.

## 7. Sample size and power (targeted)

- At least 10-12 new external systems (2+ pairs x 3+ temperatures) to test 0 vs 1 point with DOI/pair cluster bootstrap; >=30 strict matched systems for D5-G5; >=10 same-DOI/pair/T thermo+dielectric systems for D5-G4.
- Until then, the current PARTIAL/NOT_IDENTIFIABLE statuses stand.
"""
(D / "PROSPECTIVE_EXPERIMENT_PROTOCOL.md").write_text(proto, encoding="utf-8")
print("chunk3 docs written")
