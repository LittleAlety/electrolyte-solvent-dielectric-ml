#!/usr/bin/env python
"""Write frozen DESIGN-07 registration configs and PREREGISTRATION.md before any D07 result run."""
from __future__ import annotations

import datetime as dt
import hashlib
import json
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[2]
C = ROOT / "configs/design07"; C.mkdir(parents=True, exist_ok=True)
D = ROOT / "docs/design07"; D.mkdir(parents=True, exist_ok=True)
OUT = ROOT / "outputs/design07"; OUT.mkdir(parents=True, exist_ok=True)

R = []
def add(rid, name, family, formula, role, status="registered", note=""):
    R.append({"id": rid, "name": name, "family": family, "formula": formula, "role": role,
              "status": status, "note": note})

base = [
    ("R01", "D6_M02_volume_linear", "baseline", "phi=xVa/(xVa+(1-x)Vb); F=phi*eA+(1-phi)*eB (0-point)"),
    ("R02", "D6_M04_Looyenga", "baseline", "F=(phi*eA^(1/3)+(1-phi)*eB^(1/3))^3 (0-point)"),
    ("R03", "D6_M09_RK1_midpoint", "baseline", "F=Fref+x(1-x)A0; A0 from nearest midpoint measured point"),
    ("R04", "D6_M13_log_RK1_xbase", "baseline", "ln e = x ln eA+(1-x) ln eB+x(1-x)A0 (mole-fraction log base; NOT lambda=0 phi base)"),
    ("R05", "D6_M16_endpoint_GP", "baseline", "GP over E with RBF kernel conditioned on calibration points"),
    ("R06", "D6_M47_Bayes_single_point", "baseline", "RK4 prior mean/cov + Gaussian update with one midpoint measurement"),
    ("R07", "D6_M49_stacking", "strategy", "nested OOF nonnegative stacking; frozen weights; inverse via base models"),
    ("R08", "D6_M50_policy", "strategy", "budget/abstention policy (M13 base) separate policy table"),
    ("R09", "mole_linear", "baseline", "F=x*eA+(1-x)*eB"),
    ("R10", "Lichtenecker", "baseline", "F=exp(phi*ln eA+(1-phi)*ln eB)"),
]
for rid, name, fam, form in base:
    add(rid, name, fam, form, "baseline/strategy", note="D6 mapping; inverse replay common decision rule")

for i, lam in enumerate([-2, -1, -0.5, -1/3, 0, 1/3, 0.5, 2/3, 1, 2]):
    rid = f"R{11+i:02d}"
    add(rid, f"BoxCox_lambda_{lam}", "boxcox", f"g_lam(e)=expm1(lam*log e)/lam (lam=0: log e); g(e)=(1-phi)g(eB)+phi*g(eA)+x(1-x)A0; lam={lam}",
        "fixed lambda representation", note="inverse only if 1+lam*z>0; no clipping")

r21 = [
    ("R21", "Clausius_Mossotti", "transform", "C=(e-1)/(e+2); C=(1-phi)CB+phi*CA+x(1-x)A0; invert"),
    ("R22", "KF_fixed_independent_eps_inf", "transform", "K(e)=(e-einf)(2e+einf)/(9e), einf=2.0 fixed; K=(1-phi)KB+phi*KA+x(1-x)A0; invert quadratic"),
    ("R23", "refractive_index_aux_polarization", "auxiliary", "molar refraction/RI feature; available only for exact same-condition RI matches"),
    ("R24", "molar_polarization_volume", "transform", "P=phi*C_A*V_A+(1-phi)*C_B*V_B+x(1-x)A0; C=P/V_m; invert CM"),
    ("R25", "square_root_representation", "transform", "sqrt(e)=(1-phi)sqrt(eB)+phi*sqrt(eA)+x(1-x)A0; inverse square"),
    ("R26", "global_training_lambda", "selection", "single lambda selected on training folds by forward RMSE (same selection as R41 mapping)"),
    ("R27", "family_shrinkage_lambda", "selection", "lambda per chemical family shrunk to global training(lambda)"),
    ("R28", "endpoint_conditioned_lambda", "selection", "lambda selected by endpoint contrast bin on training folds"),
    ("R29", "structure_conditioned_lambda", "selection", "lambda selected by stratum/structure class on training folds"),
    ("R30", "dual_space_convex_combination", "combination", "convex combination of lambda=0 log-phi and lambda=1 linear-phi prediction; weight by training RMSE"),
]
for rid, name, fam, form in r21:
    add(rid, name, fam, form, "representation/selection", note="feasible only with required auxiliary/feature data")

r31 = [
    ("R31", "RK2", "rk", "F=Fref+x(1-x)(A0+A1 z)"),
    ("R32", "RK3", "rk", "F=Fref+x(1-x)(A0+A1 z+A2 z^2)"),
    ("R33", "odd_coefficient_shrinkage", "rk", "RK4 with stronger shrinkage on odd (antisymmetric) coefficients"),
    ("R34", "even_coefficient_shrinkage", "rk", "RK4 with stronger shrinkage on even (symmetric) coefficients"),
    ("R35", "hierarchical_RK", "rk", "RK coefficients shrunk to family/stratum prior"),
    ("R36", "constrained_spline", "spline", "PCHIP/spline through endpoints and calibration points with monotone constraints"),
    ("R37", "training_fold_SVD", "lowrank", "SVD shape modes from training folds; K<=b coefficients"),
    ("R38", "endpoint_constrained_GP", "gp", "GP over E(x) conditioned on E(0)=E(1)=0 and calibration"),
    ("R39", "residual_kernel_ridge", "ml", "M02 baseline + kernel ridge residual features"),
    ("R40", "local_linear_correction", "local", "local linear correction around calibration point using local slope"),
]
for rid, name, fam, form in r31:
    add(rid, name, fam, form, "forward/secondary", note="b=1 underdetermined variants use frozen prior or are blocked; no duplicate variants")

r41 = [
    ("R41", "select_by_full_curve_RMSE", "selection", "per outer fold choose lambda in R11-R20 minimizing training-fold full-curve forward RMSE; tie closest lambda=1 then ID"),
    ("R42", "select_by_all_task_hit", "selection", "primary: per outer fold choose lambda in R11-R20 maximizing training-fold inverse all-task success; tie closest lambda=1 then ID"),
    ("R43", "select_by_local_MAE", "selection", "choose lambda minimizing training-fold local forward MAE"),
    ("R44", "regularized_composition_loss", "selection", "choose lambda minimizing regularized composition error on training folds"),
    ("R45", "worst_family_loss", "selection", "choose lambda maximizing worst-family inverse success on training folds"),
    ("R46", "OOF_nonnegative_stacking", "stacking", "nonnegative stacking of lambda candidates fitted on inner OOF training tasks; apply to outer"),
    ("R47", "fixed_one_point", "strategy", "b=1 midpoint only, no second point"),
    ("R48", "fixed_two_points", "strategy", "b=2 fixed 0.5 then 0.25"),
    ("R49", "sequential_offset_add", "strategy", "midpoint first; add 0.25 only when common pre-registered trigger fires"),
    ("R50", "utility_constrained_abstention", "strategy", "accept/abstain using utility/margin threshold sweep; separate policy table"),
]
for rid, name, fam, form in r41:
    add(rid, name, fam, form, "selection/strategy", note="separate from point representation rankings")

r51 = [
    ("R51", "pure_endpoints_and_T", "info", "pure endpoints + T (no mixture point)"),
    ("R52", "plus_structure", "info", "+ RDKit structure/pair descriptors"),
    ("R53", "plus_dipole", "info", "+ GFN2/ORCA molecular dipole"),
    ("R54", "plus_mean_polarizability", "info", "+ mean polarizability"),
    ("R55", "plus_polarization_anisotropy", "info", "+ polarization anisotropy tensor"),
    ("R56", "plus_pair_induced_dipole", "info", "+ pair induced dipole"),
    ("R57", "plus_nonadditive_polarizability", "info", "+ non-additive polarizability"),
    ("R58", "plus_exchange_energy", "info", "+ exchange energy"),
    ("R59", "plus_conformational_fluctuation", "info", "+ conformational fluctuation"),
    ("R60", "plus_trimer_quantities", "info", "+ trimer quantities"),
]
for rid, name, fam, form in r51:
    add(rid, name, fam, form, "information ablation", note="same learner; missing microphysics features -> blocked with reason")

assert len(R) == 60
models = {"schema": "design07.models/v1", "freeze_id": "design07-20261218b",
          "base_commit": "be8bee9", "n_configs": 60,
          "seeds": {"headline": [20261218], "stability3": [20261218, 20261219, 20261220]},
          "costs": {"eps_measurement": 1.0, "eta_measurement": 1.0, "joint": 1.5},
          "configs": R}
(C / "models.yaml").write_text(yaml.safe_dump(models, sort_keys=False, allow_unicode=True), encoding="utf-8")

targets = {"schema": "design07.targets/v1", "primary": {"x_mole_fraction": "x_A", "phi": "x_A*V_A/(x_A*V_A+(1-x_A)*V_B)", "target": "eps_B + f*(eps_A-eps_B)", "f": [0.25, 0.5, 0.75], "tolerance_primary": 1.0, "tolerance_secondary": 0.5, "x_range": [0.05, 0.95], "swap": "swap A/B simultaneously swaps x -> 1-x and f -> 1-f (f=0.5 invariant)"},
           "primary_metric": "true held-out measured-composition grid all-task success; abstention = failure; report acceptance, accepted-hit, reachable upper bound, wrong abstention, not-evaluable; historical per-task mean primary, equal-DOI/pair/family sensitivity",
           "budgets": {"b_definition": "number of distinct mixture compositions with measured epsilon per (pair,T)", "calibration_order": [0.5, 0.25, 0.75], "common_decision_rule": "accept if predicted minimum margin <= tolerance and inverse valid; otherwise abstain (TARGET_UNREACHABLE/INVALID_INVERSE); same rule all representations; no model-specific fitted thresholds", "primary_budget": 1}}
(C / "targets.yaml").write_text(yaml.safe_dump(targets, sort_keys=False, allow_unicode=True), encoding="utf-8")

splits = {"schema": "design07.splits/v1", "main": "same DOI-unordered-pair graph-component 5 folds as DESIGN-06; outer components fully isolated; D01-D06 data all retrospective development/stress", "inner": "within each outer training fold, 3 component-grouped inner folds for representation selection and stacking", "sensitivity": ["equal DOI", "equal pair", "equal family", "common unmeasured grid", "independent continuous PCHIP grid (no extrapolation)"], "blind": "no untouched DOI found; --stage blind validates hashes and records NOT_TESTED; seen labels never renamed blind"}
(C / "splits.yaml").write_text(yaml.safe_dump(splits, sort_keys=False, allow_unicode=True), encoding="utf-8")
budgets = {"schema": "design07.budgets/v1", "b_values": [0, 1, 2, 3], "strategy_specs": {"R47_fixed_one_point": "b=1 only", "R48_fixed_two_points": "b=2 0.5 then 0.25", "R49_sequential_offset_add": "b=1 first; add 0.25 if common trigger (margin>0.5 or inverse invalid); cost 1 or 2", "R50_utility_abstention": "margin utility threshold sweep; report coverage/reliability/cost"}, "shared_validation": "common-unmeasured-grid and continuous held-out PCHIP analyses mandatory; no double-use of unpurchased observations"}
(C / "budgets.yaml").write_text(yaml.safe_dump(budgets, sort_keys=False, allow_unicode=True), encoding="utf-8")

gates = {"schema": "design07.gates/v1", "freeze_id": "design07-20261218b",
         "note": "new D07 gates; D06/D06.1 gates remain side by side; thresholds frozen before D07 results",
         "primary_hypothesis": {"id": "H701-D7", "metric": "all-task inverse success at b=1, primary tolerance 1.0, true held-out measured grid; abstention=failure", "contrast": "R42 inner-selected representation (all-task-hit selection) minus R03 M09 RK1", "min_effect_pp": 3.0, "ci": "paired component bootstrap 10,000 draws, 95% CI lower>0", "acceptance_primary": "acceptance>=0.50 and accepted hit>=0.80 with 95% CI lower>=0.70", "control": "R41 same candidates/same budget selected by training-fold forward RMSE; same candidate/decision rule; no model-specific abstention thresholds", "forced_recommendation": "no-abstention isolation reported", "power": "if clusters<10 descriptive only; >10 report MDE/power simulation; 3pp practical threshold cost rationale: one extra measurement costs 1 unit; 3pp is minimum material design improvement"},
         "secondary_hypotheses": [
             {"id": "H702-D7", "statement": "representation space reduces forward error", "metric": "b=1 forward hierarchical RMSE (corrected weights), R42-selected/selected lambda vs R03", "direction": "lower", "min_effect": ">=10% relative reduction, CI lower>0"},
             {"id": "H703-D7", "statement": "higher-order residual predicts single-point failure", "metric": "out-of-fold AUC/Brier of training-estimated risk vs realised failure; retrospective oracle correlation labelled", "direction": "AUC>0.65", "min_effect": "pre-specified, otherwise descriptive"},
             {"id": "H704-D7", "statement": "added measurement reduces cost per hit >=10% at equal reliability", "metric": "R49 sequential vs R47 fixed-one cost/hit at same coverage/reliability", "direction": "lower", "min_effect": ">=10%, cluster CI excluding 0"},
             {"id": "H705-D7", "statement": "microscopic features give independent gain", "metric": "R51-R60 same-learner forward RMSE ablation (item add/remove)", "direction": "gain >=10% CI excluding 0", "min_effect": "10%"},
             {"id": "H706-D7", "statement": "transfer to electrolyte-relevant aprotic systems", "metric": "inverse success by family (carbonate/ether/nitrile/sulfone) with coverage counts", "direction": "success>=0.80 and enough coverage", "min_effect": ">=30 curves/family and CI", "missing": "gaps reported; no salt extrapolation"}],
         "calibration": {"brier_max": 0.20, "ece_max": 0.10, "slope_range": [0.7, 1.3], "per_budget": True, "failure": "NOT_CALIBRATED; no calibrated probability displayed"},
         "decisions": ["statistical correction changes D06 conclusions?", "fixed RK1 vs task-wise representation selection which is more reliable?", "under what conditions is second point worth buying?"]}
(C / "gates.yaml").write_text(yaml.safe_dump(gates, sort_keys=False, allow_unicode=True), encoding="utf-8")

pr = f"""# DESIGN-07 PREREGISTRATION (frozen {dt.datetime.now(dt.timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')})

## 0. Handoff, inputs and isolation

- Base: DESIGN-06.1 commit `be8bee9` (derived from DESIGN-06 `2521272`; DESIGN-05 `cdf8f7e`); independent worktree; `main` untouched; Repo A read-only. D7 input lock: `outputs/design06_1/D7_INPUT_LOCK.json` (hashes of D06 curves/points/tasks/folds/predictions and D06.1 corrected tables). D06.1 erratum: hierarchical weights bug; corrected main contrast R=-0.5259, 95% CI [-1.558,-0.0035]; M47 worse than RK1; D6-G1/G2 FAIL retained; M50 mixed-tolerance reporting corrected. No D06 frozen file changed.
- All D01-D06 data (including D05 external DOI pool) are **already viewed**: development, retrospective evaluation and stress tests only. New untouched DOI search in this batch found none: blind evaluation is NOT_TESTED; no seen label renamed blind; no prospective experiment.
- Frozen configs: `configs/design07/{{models,splits,targets,budgets,gates}}.yaml`; 60 configs R01-R60; 90 WP ledger `outputs/design07/state.csv`.

## 1. Primary task and metric

- Trusted pure endpoints (same sources and provenance rules as D06/D06.1), neutral binary solvent, one nearest-midpoint measured mixture point (b=1), epsilon tolerance ±1 primary (±0.5 secondary), x in [0.05,0.95] mole fraction of A; φ = x V_A / (x V_A + (1-x) V_B) additive pure-volume approximation (no measured mixture density in zero-point models); target = ε_B + f(ε_A-ε_B), f in {{0.25, 0.50, 0.75}}; swapping A/B swaps x→1-x, φ→1-φ, endpoints, and f→1-f (f=0.5 invariant). η separate; no salt/ternary/battery extrapolation.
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
"""
(D / "PREREGISTRATION.md").write_text(pr, encoding="utf-8")
# freeze hashes
files = []
for p in sorted(list(C.glob("*.yaml")) + [D / "PREREGISTRATION.md"] + [ROOT / "outputs/design06_1/D7_INPUT_LOCK.json"]):
    if p.exists():
        files.append({"path": str(p.relative_to(ROOT)).replace("\\", "/"), "sha256": hashlib.sha256(p.read_bytes()).hexdigest()})
(OUT / "prereg_freeze.json").write_text(json.dumps({"schema": "design07.prereg_freeze/v1", "created_utc": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"), "base_commit": "be8bee9", "files": files}, indent=2, ensure_ascii=False), encoding="utf-8")
print("design07 configs/prereg written", len(R), "configs")
