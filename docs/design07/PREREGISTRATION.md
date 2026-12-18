# DESIGN-07 PREREGISTRATION (frozen 2026-12-18T04:39:22Z)

## 0. Handoff, inputs and isolation

- Base: DESIGN-06.1 commit `be8bee9` (derived from DESIGN-06 `2521272`; DESIGN-05 `cdf8f7e`); independent worktree; `main` untouched; Repo A read-only. D7 input lock: `outputs/design06_1/D7_INPUT_LOCK.json` (hashes of D06 curves/points/tasks/folds/predictions and D06.1 corrected tables). D06.1 erratum: hierarchical weights bug; corrected main contrast R=-0.5259, 95% CI [-1.558,-0.0035]; M47 worse than RK1; D6-G1/G2 FAIL retained; M50 mixed-tolerance reporting corrected. No D06 frozen file changed.
- All D01-D06 data (including D05 external DOI pool) are **already viewed**: development, retrospective evaluation and stress tests only. New untouched DOI search in this batch found none: blind evaluation is NOT_TESTED; no seen label renamed blind; no prospective experiment.
- Frozen configs: `configs/design07/{models,splits,targets,budgets,gates}.yaml`; 60 configs R01-R60; 90 WP ledger `outputs/design07/state.csv`.

## 1. Primary task and metric

- Trusted pure endpoints (same sources and provenance rules as D06/D06.1), neutral binary solvent, one nearest-midpoint measured mixture point (b=1), epsilon tolerance ±1 primary (±0.5 secondary), x in [0.05,0.95] mole fraction of A; φ = x V_A / (x V_A + (1-x) V_B) additive pure-volume approximation (no measured mixture density in zero-point models); target = ε_B + f(ε_A-ε_B), f in {0.25, 0.50, 0.75}; swapping A/B swaps x→1-x, φ→1-φ, endpoints, and f→1-f (f=0.5 invariant). η separate; no salt/ternary/battery extrapolation.
- Primary metric: **true held-out measured-composition grid all-task success** at b=1, tol=1.0: recommendation locks x* on the unmeasured measured grid, abstention counts as failure; report acceptance, accepted hit, reachable upper bound (oracle measured point within tolerance), wrong abstention, not-evaluable. Primary aggregation is per-task mean (historical convention); equal-DOI, equal-pair, equal-family sensitivities reported separately.
- Common decision rule (same for all representations, no model-specific fitted threshold): from candidate grid choose x* minimizing |pred_eps-target|; if inverse invalid → abstain INVALID_INVERSE; if minimum predicted margin > tol → abstain TARGET_UNREACHABLE; otherwise accept. Forced-recommendation (no abstention) reported in isolation. Probability model-based scores are NOT_CALIBRATED unless Brier≤0.20/ECE≤0.10/slope 0.7-1.3 is met per budget.
- Grids: historical dynamic grid (calibration points excluded, shrinks with b); common unmeasured grid (fixed points excluding union of b=1..3 calibration points); independent continuous grid (PCHIP of held-out measured points excluding calibration, no extrapolation). T3 budget comparisons use shared validation points and no free reuse of unpurchased observations.

## 2. Representations T1 (R11-R20) and selection (R41-R50)

- Box-Cox: g_λ(y)=expm1(λ log y)/λ for λ≠0, g_0(y)=log y; model `g_λ(ε(x)) = (1-φ)g_λ(ε_B) + φ g_λ(ε_A) + x(1-x)A0`; fit A0 from calibration measurement(s) by least squares in transform space; stable inverse `exp(log1p(λ z)/λ)` only if 1+λz>0 (λ=0: exp z); invalid inverse reported, never clipped. Fixed λ grid: -2, -1, -1/2, -1/3, 0, 1/3, 1/2, 2/3, 1, 2. Check positivity, 1+λz>0, near-zero λ stability, exchange symmetry, pure endpoints, extreme volume ratio, x≠φ. Single free λ + A0 per curve is NOT identifiable from one measurement; only fixed/selected λ used. λ=1 is algebraically identical to M09 volume-linear + x(1-x)A0 if same calibration; verify numerically; λ=0 uses φ-Lichtenecker base and is NOT D6 M13 (which used x-mole log base). If λ=1 differs from M09 by implementation, original M09 is explicitly added to candidate set; report equivalence.
- R41/R42 use the same candidate set R11-R20, same inner folds (3 component-grouped folds within each outer training fold), same b=1 budget. R42 (primary): choose one global λ per outer fold maximizing training-fold inverse all-task success; ties by distance to λ=1 then config ID. R41 (key control): choose by training-fold full-curve forward RMSE, same tie rule. R43 local MAE; R44 regularized composition loss; R45 worst-family loss; R46 inner-OOF nonnegative stacking; R47 fixed b=1; R48 fixed b=2 (0.5,0.25); R49 sequential offset add; R50 utility-constrained abstention. Forced recommendation isolates abstention.

## 3. Hypotheses (unique primary metric, baseline, direction, minimum effect, missing handling)

- **H701-D7 (primary)**: at common tasks/same b=1/same information/common decision rule, R42 (inner-selected λ by inverse success) improves all-task inverse success over R03 M09 by **≥3 percentage points**, paired component bootstrap 95% CI lower >0. Acceptance≥0.50 and accepted hit≥0.80 with 95% CI lower≥0.70. Control R41 (forward RMSE selection), same candidates/same cost/common decision rule. Forced recommendation separately. If independent clusters <10 → descriptive only; if ≥10 report power/MDE simulation; 3pp threshold cost rationale: cost of one extra measurement = 1 unit; 3pp is minimum material reliability gain for the same cost. Missing: no new untouched DOI; retrospective only. Multiple secondary hypotheses use pre-registered Holm within family.
- **H702-D7**: representation space reduces forward error: b=1 forward hierarchical RMSE (corrected explicit weights) R42-selected/selected λ vs R03; direction lower; ≥10% relative reduction with 95% CI lower>0.
- **H703-D7**: higher-order residual predicts single-point failure: OOF AUC/Brier of training-side risk vs realised failure; AUC>0.65; retrospective oracle high-order residual correlation labelled descriptive, not deployable.
- **H704-D7**: added measurement reduces cost per hit ≥10% at equal reliability (R49 sequential vs R47 fixed-one point, shared validation grid); otherwise report cost upper bound and power limitation.
- **H705-D7**: microscopic features independent gain: R51-R60 same learner/same regularization, item add/remove; ≥10% forward RMSE gain CI lower>0; missing microphysics blocked with reason.
- **H706-D7**: transfer to electrolyte-relevant aprotic systems: inverse success by carbonate/ether/nitrile/sulfone families; ≥30 curves/family and accepted hit≥0.80 CI lower≥0.70; gaps reported; no salt extrapolation.

## 4. Budget, experiment plan, power

- Reference plan in molecule pairs × temperatures × distinct compositions: 10-12 pairs × 3 temperatures: calibration 30-36 points; one independent recommendation point per condition totals 60-72 points. 10-12 sources × 2 distinct pairs × 3 T: calibration 60-72; plus one validation point = 120-144 points. Each condition with three distinct targets needs up to three compositions and dedup cost across models; endpoints, replicates, extra measurements, viscosity counted separately. Wet-lab dependence recorded by lab, batch and pair; no DOI fabricated. Small pilot / main / extension tiers and power in `EXPERIMENT_BUDGET.csv`.
- No real new measurement in this batch; prospective gates NOT_TESTED; retrospective gates labelled.

## 5. Gates (see configs/design07/gates.yaml; D06/D06.1 gates remain)

- D7-G0 input lock/equivalence: D06.1 input hashes verified; M09/R11-R20 interface equivalence checks (λ=1 vs M09) and no D06 overwrite. D7-G1 primary H701 (≥3pp, CI lower>0, acceptance/hit criteria). D7-G2 control R41 vs R42 and fixed λ ranking. D7-G3 secondary H702 forward. D7-G4 H703 risk. D7-G5 H704 cost. D7-G6 H705 micro features. D7-G7 H706 family transfer. D7-G8 calibration per budget. D7-G9 blind/new DOI NOT_TESTED. D7-G10 prospective NOT_TESTED. D7-G11 CLI/tests/audit/reproducibility.
- Final reporting separates engineering completion, retrospective evidence, unseen-source evidence, prospective evidence. Decisions: (1) does statistical correction change D06 conclusions? (2) fixed RK1 vs task-wise representation selection? (3) when is a second point worth buying? Each with effect, interval, denominator, strongest counterexample, evidence file.

## 6. File hashes

Config hashes: see `outputs/design07/prereg_freeze.json` created at freeze before any D07 result run. This file is committed separately from result scripts/run.
