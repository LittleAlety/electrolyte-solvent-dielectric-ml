from pathlib import Path
import json
import pandas as pd

ROOT = Path(".")
D = ROOT / "docs/design05"
D.mkdir(parents=True, exist_ok=True)
OUT = ROOT / "outputs/design05"

def load(p):
    try:
        return json.loads((OUT / p).read_text(encoding="utf-8"))
    except Exception:
        return {}

master = """# DESIGN-05 MASTER PLAN — Intermolecular Correlations, Physical Information Identifiability and Experiment-Assisted Materials Design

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
"""
(D / "DESIGN05_MASTER_PLAN.md").write_text(master, encoding="utf-8")

# hypothesis register doc
hyp = pd.read_csv(ROOT / "HYPOTHESIS_REGISTER.csv")
verdicts = {
 "H501": ("PARTIAL", "D5-G1: K3 explains 99.8% test / 84.4% external variance; same-budget shape_global worse than RK1 (+123% RMSE) and RK3 (+7.7%) with CIs excluding 0"),
 "H502": ("SUPPORTED", "dev K1 97.7%; test K3 recon R2=0.9985; external K3 R2=0.844 (low dimensional but not a predictive advantage)"),
 "H503": ("PASS_NEGATIVE_EQUIVALENT", "midpoint test RMSE 0.7525 vs shape-optimal x=0.35 0.7766; delta +0.024 CI [0.001,0.054], relative +3.2% (midpoint sufficient)"),
 "H504": ("FAIL", "pair descriptors worsen A1 Ridge test R2 -1.169; L4 vs L0 MAE +8.00 CI [4.05,11.60]"),
 "H505": ("NOT_IDENTIFIABLE", "0 exact same DOI/pair/T H^E/V^E/activity matches to dielectric; B4/B6 not fitted"),
 "H506": ("NOT_SUPPORTED", "excess activation vs dielectric correlation overall 0.108 CI [-0.17,0.89], stratum-centered -0.142 CI [-0.30,0.76], 3 DOI clusters"),
 "H507": ("PARTIAL/SUPPORTED_DIFFERENCE", "same-system T interpolation MAE 0.262 vs new-system global T 7.43 (181 multi-T cases); new-system extrapolation poor"),
 "H508": ("FAIL", "L0-L4 zero-shot amplitude R2 all negative; L4 worse; L5/L7 blocked; L6 midpoint adequate"),
 "H509": ("FAIL", "no calibration method meets Brier<=0.20 & ECE<=0.10 & slope; raw/Platt Brier 0.205/0.203 ECE 0.199; weighted worse 0.297"),
 "H510": ("PARTIAL", "budget>=1 INFORMATION_SUFFICIENT coverage 0.746 hit 0.934; budget0 coverage 0.433 hit 0.645; D5-G6 PARTIAL"),
 "H511": ("BLOCKED/PILOT_ONLY", "xTB 6-system rigid pilot completed with geometry artifacts; DFT/trimers not run; no independent descriptor gain"),
 "H512": ("BLOCKED", "no polarizable/AMOEBA/Drude FF, am1bcc unavailable; fixed-charge MD failed dielectric gate"),
 "H513": ("PARTIAL", "10 new frozen candidates complete; external new-DOI 0pt hit 0/4, 1pt 2/4; retrospective/external only, not prospective"),
 "H514": ("FAIL_PARTITIONED", "T1 low-dim but not better than same-budget RK; T2 descriptors/xTB/thermo no transferable gain; T3 abstention only at budget>=1 and uncalibrated; partitioned theory required"),
}
rows = ["# DESIGN-05 HYPOTHESIS REGISTER (pre-registered + verdicts)", "",
        "| Hypothesis | Statement | Pre-registered criterion | Verdict | Evidence |", "|---|---|---|---|---|"]
for _, r in hyp.iterrows():
    h = r.hypothesis
    v, ev = verdicts.get(h, ("PENDING", ""))
    rows.append(f"| **{h}** | {r.statement} | {r.criterion} | **{v}** | {ev} |")
rows += ["", "Historical negatives preserved: D4-G0 PARTIAL, D4-G2 FAIL, D4-G3 PARTIAL, D4-G5 FAIL, D4-G8 NOT_ACHIEVED,",
         "D3-G3 FAIL, D3-G5 FAIL, historical G2 FAIL, historical G5/G6 NOT_ACHIEVED.",
         "", "Verdicts: H501 PARTIAL; H502 SUPPORTED(descriptive); H503 PASS_NEGATIVE_EQUIVALENT; H504 FAIL; H505 NOT_IDENTIFIABLE;",
         "H506 NOT_SUPPORTED; H507 PARTIAL; H508 FAIL; H509 FAIL; H510 PARTIAL; H511 BLOCKED; H512 BLOCKED; H513 PARTIAL; H514 FAIL_PARTITIONED."]
(D / "DESIGN05_HYPOTHESIS_REGISTER.md").write_text("\n".join(rows) + "\n", encoding="utf-8")

# formula correction report
formula = """# FORMULA CORRECTION REPORT (WP0501/WP0502)

- Date 2026-12-17; branch `design05` from `design04` `f0fde1d`.
- Outputs: `outputs/design05/wp0501/*`, `outputs/design05/wp0502/*`, `scripts/design05/mix_reference.py`, `tests/design05/test_physics_reference.py`.

## 1. Impact map

`outputs/design05/wp0501/HISTORICAL_FORMULA_IMPACT_MAP.csv` has 19 artifact rows (8 critical). It maps:
- `scripts/design03/inverse_error_theory.py` (analytic derivatives + MC mixing with x instead of phi),
- `error_propagation_matrix.py` (x-based MC and F_p), `designability_theory.py` (F_x = dy/dphi), `blind_validation.py` (risk feature only),
- outputs `analytic_sensitivity.csv`, `task_precision_requirements.csv`, `error_propagation_benchmark.csv`,
  `error_propagation_matrix.csv`, `designability_scores.csv`,
- docs DESIGN03B/C/A/D/E/F/G/H and DESIGN03_GATE_STATUS.csv,
- downstream DESIGN-04 audit/error_theory/risk (already corrected).
Historical files and commits were not modified. No historical status changed (`corrected_gate_comparison.csv`, `statuses_changed=0`).

Key corrected quantities from the DESIGN-04 audit and DESIGN-05 recomputation:
- finite-difference mismatch of stored analytic derivatives for Lichtenecker/Looyenga/CM: 100%; corrected phi-aware derivatives: 0%;
- |F_x| changes >20% for 17.7% of 8,685 task-rule rows; delta_max >20% for 9.2%;
- "rule-correct information sufficient" fraction 0.490 -> 0.459;
- Looyenga unreachable/boundary tasks 15.5% (target outside allowed x range);
- corrected error-matrix hit rates: independent Gaussian Lichtenecker/Looyenga 0.449/0.492 (stored x-based 0.514/0.543);
  CRAFT residual 0.321/0.349; M0 0.267/0.284.

Corrected tables (current reference):
- `corrected_task_precision_requirements.csv`: 8,685 rows (1,737 tasks x 5 rules), phi-aware F_x/F_p, delta_max, hit probability, boundary/unreachable flags, merged S1 actual hit where available.
- `corrected_design_results.csv`: 5,211 rows (1,737 tasks x 3 benchmarked rules) with corrected sensitivities and actual outcomes.
- `corrected_gate_comparison.csv`: historical vs corrected evidence; all statuses preserved (D3-G1 PARTIAL, D3-G2 PARTIAL, D3-G3 FAIL, D3-G4 PARTIAL, D3-G5 FAIL, D3-G6 PARTIAL, D3-G7 PASS_RETROSPECTIVE, D3-G8 NOT_ACHIEVED, D3-G9 PASS_PRELIMINARY).

## 2. Numerical/software audit (WP0502)

`mix_reference.py` is an independent implementation (not importing `mix_utils`): phi/dphi/d2phi, 5 rules,
closed-form partials, central finite differences, pure limits, swap symmetry, dense-grid root finder,
nominal vs actual volume fraction with V^E. `tests/design05/test_physics_reference.py` verifies:
- analytic vs finite-difference partials for all 5 rules over 10 random parameter sets (rtol 2e-4, atol 1e-3);
- pure-component limits x=0 and x=1; exchange symmetry y(x;e1,e2)=y(1-x;e2,e1);
- unit conversion and phi derivative; nominal vs actual phi with positive V^E;
- non-monotone synthetic curve with multiple extrema; single root for Looyenga; unreachable target yields no root;
- Fisher identifiability formula Var(Ahat)=sigma^2/s(x)^2 and symmetric-shape midpoint optimality;
- numerical stability at boundaries and finite values.

## 3. Limits

- V^E is not available for the binary dielectric mixtures; actual-volume phi is tested only with synthetic V^E.
  Thus real-data volume fractions remain nominal pure-component ideal-mixing values (phi from measured density where available; declared).
- The impact map is artifact-level; it does not re-run every historical plotting script.
- Corrected analyses are delivered in design05 outputs; historical conclusions are not retroactively rewritten.
"""
(D / "FORMULA_CORRECTION_REPORT.md").write_text(formula, encoding="utf-8")

# amplitude-shape theory
amp = """# AMPLITUDE-SHAPE THEORY (WP0505/WP0506/WP0508)

- Date 2026-12-17; script `scripts/design05/wp0505_0508_shape.py`.
- Data: dev 149 curves (13 DOI), historical test 205 curves (22 DOI), external 12 curves (5 pairs, 2 new DOI; one water system excluded here by complete-grid requirements? see wp0505 summary: n_external=12). Reference rule selected on dev only: **vol_linear** (dev RMSE comparison in `wp0505/result_summary.json`).
- Definition: E_eps(x,T) = eps_mix - F_ref(x,T), with F_ref = phi*eps_a + (1-phi)*eps_b (phi measured where present, ideal pure-density phi for external curves). Shapes are PCHIP curves on a 19-point grid x=0.05..0.95 with E(0)=E(1)=0.

## 1. Low-dimensional structure (WP0506)

- Dev uncentered SVD of E matrix (149 curves x 19 grid): first mode explains 97.7% of variance, first 2 modes 99.8%, first 3 modes ~99.9%.
- Independent test projection on dev modes: K=3 reconstruction R2 vs mean 0.9985; external R2 0.844 (n=12).
- Conclusion: excess dielectric curves are strongly low-dimensional (description H502 SUPPORTED). Low dimensionality, however, does not by itself give a predictive gain over flexible same-budget calibration.

## 2. Amplitude-shape models vs same-budget RK (WP0505)

Models compared with equal numbers of measured mixture points (budget 1 or 3): dev-fitted global shape basis (`shape_global`), family-stratum shape basis (`shape_family`), symmetric shape x(1-x) (`shape_sym`), Redlich-Kister (`RK1`, `RK3`), and zero-point classical reference (`classical_ref`). Evaluation RMSE is on grid points not used for calibration.

| split | budget | model | mean RMSE | median RMSE |
|---|---:|---|---:|---:|
| test | 1 | RK1 | 0.3371 | 0.1108 |
| test | 1 | shape_global | 0.7525 | 0.4028 |
| test | 1 | shape_family | 0.3394 | 0.1135 |
| test | 1 | shape_sym | 0.3371 | 0.1108 |
| test | 3 | RK3 | 0.1151 | 0.0255 |
| test | 3 | shape_global | 0.1239 | 0.0305 |
| test | 3 | shape_family | 0.1417 | 0.0538 |
| test | 3 | classical_ref | 2.1264 | 1.2297 |
| external | 1 | RK1 | 0.5887 | 0.6446 |
| external | 1 | shape_global | 0.8106 | 0.7686 |
| external | 3 | RK3 | 0.2837 | 0.2744 |
| external | 3 | shape_global | 0.3205 | 0.3049 |

- Same-budget contrasts (DOI-cluster bootstrap): test 1pt shape_global - RK1 = +0.415 (CI [0.221,0.676], relative +123%); test 3pt shape_global - RK3 = +0.0088 (CI [0.001,0.015], relative +7.7%). Both are worse than RK, CIs exclude 0.
- shape_sym equals RK1 by construction (x(1-x) is the first RK basis function); shape_family at 1pt is close to RK1 (0.339 vs 0.337) but at 3pt is worse (0.142 vs 0.115).
- **D5-G1 verdict: PARTIAL**: criterion (ii) low-dimensional K=3 variance >=80% is met (0.9985 test, 0.844 external); criterion (i) same-budget shape improvement >=10% is NOT met (shape is worse). H501 PARTIAL; low-dimensionality is descriptive, not a new predictive model. D4-G2/D3-G5 remain FAIL/unchanged.

## 3. Response classification (WP0508)

Labels per curve (`wp0508/response_classification.csv`): sign_class, strength (near_ideal/weak/moderate/strong), number of extrema, shape_class. Counts by split/stratum are in `response_classification.csv`, `class_by_stratum_sign.csv`, `class_by_stratum_strength.csv`; e.g. historical test sign classes are negative 113, positive 51, sign_change 41; dev 93/34/22; external 8/0/4.
The classification is operational (relative to vol_linear, amplitude relative to endpoint contrast), not a first-principles taxonomy.

## 4. Limits

- Grid interpolation and shape-basis construction are choices; curves have different T/grids.
- External n=12 and endpoint provenance mixed (see DATA_PROVENANCE).
- Same-budget RK is a strong baseline; amplitude-shape does not beat it on these data.
"""
(D / "AMPLITUDE_SHAPE_THEORY.md").write_text(amp, encoding="utf-8")

# information identifiability report
ident = """# INFORMATION IDENTIFIABILITY REPORT (WP0507)

- Date 2026-12-17; script `scripts/design05/wp0505_0508_shape.py` (WP0507 section); outputs `outputs/design05/wp0507/*`.

## 1. Theory

For E(x)=A s(x) + independent Gaussian noise sigma^2, the MLE/first-order variance is
`Var(Ahat) = sigma^2 / s(x_m)^2`; the optimal single measurement maximizes |s(x_m)|.
This is the standard Fisher/Gauss-Markov result and is not claimed as original theory. The design05 contribution is an independent-system assessment with estimated model/shape uncertainty and comparison to fixed midpoint/grid and D-optimal designs.

## 2. Shape profiles

- dev global s1 (19-grid): argmax at x=0.35, Var(mid)/Var(opt)=0.870; symmetric x(1-x) and family protic/aprotic s1 have argmax at x=0.5 (ratio 1.0); family water s1 argmax 0.35 (0.80).
- Thus the predicted optimal x is shape-dependent (0.35 vs 0.50); with estimated shape from dev, the gain from moving from 0.5 to 0.35 is modest (~13% variance).

## 3. Empirical single-point comparison (independent test and external)

For every curve, fit one amplitude A from one grid point at each x_m and reconstruct the other grid points (`wp0507/single_point_scan.csv`).

| split | x_m | mean RMSE | median RMSE |
|---|---:|---:|---:|
| test | 0.50 (midpoint) | 0.7525 | - |
| test | 0.35 (shape-optimal) | 0.7766 | - |
| test | empirical best x=0.45 | - | - |
| external | 0.50 | 0.8106 | - |
| external | 0.35 | 0.8658 | - |

- Test contrast shape-optimal - midpoint = +0.0241 (95% CI [0.0010, 0.0540], relative +3.2%): midpoint is slightly BETTER, not worse. Equivalence criterion |rel|<=5% and CI within +/-10% is met -> **D5-G2 = PASS_NEGATIVE_EQUIVALENT**. H503 is a negative/equivalence result: shape-optimal single point gives no practical advantage; fixed midpoint is adequate.
- External shows the same direction (midpoint better by 0.055).

## 4. Multi-parameter and robustness

- 3-point D-optimal design on dev K=3 shape basis selects x={0.15,0.50,0.85}. On test curves mean reconstruction RMSE: D-optimal 0.0987 vs fixed {0.25,0.50,0.75} 0.1239 (exploratory; no cluster CI); external 0.3071 vs 0.3205. The gain is small (~20% on mean but not tested for CI; median nearly identical: 0.0302 vs 0.0305).
- Endpoint-error robustness: at ±0.5/1/2 endpoint sigma, single-point amplitude reconstruction error changes (see `wp0507/endpoint_error_robustness.csv`); model shape uncertainty and endpoint errors dominate over the choice of interior measurement point.
- Heteroscedastic/multi-property costs: only approximated; cost-aware selection is handled in WP0520 EVSI (per-unit-cost ranking).

## 5. Verdict

- **D5-G2: PASS_NEGATIVE_EQUIVALENT**; H503: PASS_NEGATIVE_EQUIVALENT. Fixed midpoint is a sufficient formal recommendation; complex single-point shape-optimal acquisition is not justified by these data. This agrees with DESIGN-03/04 negative evidence that target-anchored/complex acquisition does not beat fixed grids.
- Limitations: noise sigma and shape uncertainty are estimated crudely; one-parameter amplitude model; multi-parameter D-optimal needs independent CI testing; only 19-grid and 12 external curves.
"""
(D / "INFORMATION_IDENTIFIABILITY_REPORT.md").write_text(ident, encoding="utf-8")
print("chunk1 docs written")
