#!/usr/bin/env python
"""Write frozen DESIGN-06 configuration files (models, splits, budgets, gates)."""
from pathlib import Path
import yaml
ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
C = ROOT / "configs/design06"; C.mkdir(parents=True, exist_ok=True)

M = []
def add(mid, name, family, formula, inputs, baseline, budget, ident, sym, complexity, status="registered", note=""):
    M.append({"id": mid, "name": name, "family": family, "formula": formula, "inputs": inputs,
              "baseline": baseline, "budget_support": budget, "identifiability": ident,
              "symmetry": sym, "complexity": complexity, "status": status, "note": note})

add("M01","mole_linear","classical","F=x*ea+(1-x)*eb","I1+I5","M01",[0,1,2,3],"identifiable","symmetric","O(1)")
add("M02","volume_linear","classical","phi=x*Va/(x*Va+(1-x)*Vb); F=phi*ea+(1-phi)*eb","I1+I5","M01",[0,1,2,3],"identifiable","symmetric","O(1)","note=phi uses pure molar volumes; no measured mixture density")
add("M03","lichtenecker","classical","F=exp(phi*ln(ea)+(1-phi)*ln(eb))","I1+I5","M01",[0,1,2,3],"identifiable","symmetric","O(1)")
add("M04","looyenga","classical","F=(phi*ea^(1/3)+(1-phi)*eb^(1/3))^3","I1+I5","M01",[0,1,2,3],"identifiable","symmetric","O(1)")
add("M05","clausius_mossotti","classical","C=(e-1)/(e+2); C=phi*Ca+(1-phi)*Cb; invert","I1+I5","M01",[0,1,2,3],"identifiable","symmetric","O(1)")
add("M06","symmetric_bruggeman","classical","phi*(ea-e)/(ea+2e)+(1-phi)*(eb-e)/(eb+2e)=0","I1+I5","M01",[0,1,2,3],"identifiable","symmetric","O(1)","note=quadratic positive root")
add("M07","maxwell_garnett_two_direction","classical","MG(a in b, phi_a) and MG(b in a, phi_b); predict mean and report directional spread","I1+I5","M01",[0,1,2,3],"identifiable","asymmetric","O(1)","note=direction sensitivity recorded; mean used as point prediction")
add("M08","kirkwood_frohlich_effective","correlation","K(e)=(e-1)(2e+1)/(9e); K=phi*Ka+(1-phi)*Kb; invert","I1+I5","M02",[0,1,2,3],"identifiable","symmetric","O(1)","note=effective correlation absorbed in K(eps); literature: Kirkwood 1939; Frohlich 1949")
add("M09","RK1_midpoint","rk","F=Fref+x(1-x)*A0; A0 fit from midpoint-nearest measurement","I1+I5","M02",[1,2,3],"identifiable_with_1_point","symmetric","O(1)","note=RK1 has only A0")
add("M10","RK2","rk","F=Fref+x(1-x)*(A0+A1*(2x-1))","I1+I5","M09",[2,3],"requires_2_points_or_prior","general","O(1)")
add("M11","RK3","rk","F=Fref+x(1-x)*(A0+A1*z+A2*z^2), z=2x-1","I1+I5","M09",[2,3],"requires_3_points_or_prior","general","O(1)")
add("M12","RK4","rk","F=Fref+x(1-x)*sum_{j=0..3} A_j z^j","I1+I5","M09",[2,3],"underdetermined_b<4_uses_frozen_prior","general","O(1)","note=underdetermined fits use frozen training-fold prior and flagged")
add("M13","Jouyban_Acree","rk","ln(e)=x*ln(ea)+(1-x)*ln(eb)+x(1-x)*(A0+A1*z)","I1+I5","M02",[1,2,3],"identifiable_with_2_points_or_prior","general","O(1)","note=log-space excess form")
add("M14","endpoint_constrained_PCHIP","spline","PCHIP through (0,ea),(1,eb) and measured calibration points","I1+I5","M02",[1,2,3],"identifiable_with_1_point","symmetric_in_construction","O(b)")
add("M15","training_fold_SVD","lowrank","E=Fref residual basis from training curves; fit K<=b modes","I1+I5","M02",[1,2,3],"identifiable_with_b_points","symmetric_basis","O(b)","note=training-fold only")
add("M16","endpoint_constrained_GP","gp","GP over E(x), RBF kernel, conditioned on E(0)=E(1)=0 and calibration points","I1+I5","M02",[0,1,2,3],"identifiable_with_b_points","symmetric","O(b^3)","note=fixed kernel amplitude from training folds")
add("M17","KF_independent_dipoles","correlation","K=NA/(3 eps0 Vm)*(alpha_mix + sum x_i mu_i^2/(3kT) g=1); alpha_i inferred from pure eps and mu_i","I3+I5","M08",[0,1,2,3],"identifiable_given_dipoles","symmetric","O(1)","note=fallback to M08 when dipole missing")
add("M18","KF_pure_correlation_interpolation","correlation","K=x*Ka+(1-x)*Kb (mole-fraction interpolation of pure KF function)","I1+I5","M08",[0,1,2,3],"identifiable","symmetric","O(1)","note=merged/mapped against M08; basis differs (x vs phi)")
add("M19","single_cross_correlation","correlation","K=K_ind + c*x(1-x)*mu_a*mu_b/(3kT)/norm; c in [-1,1]; fit from calibration","I3+I5","M17",[1,2,3],"identifiable_with_calibration_not_b0","symmetric","O(1)","note=b=0 NOT_IDENTIFIABLE (c prior 0)")
add("M20","PSD_correlation_matrix","correlation","g=[[gAA,gAB],[gAB,gBB]] PSD; K linear in g; total eps gives one scalar functional per x; Jacobian rank deficient","I3+I5","M17",[1,2,3],"NOT_IDENTIFIABLE","symmetric_matrix","O(1)","note=PSD is constraint only; AA/AB/BB not uniquely invertible from total eps")
add("M21","H_bond_site_saturation","association","K=K_id-dK*f; f=Kassoc*x(1-x)/(1+Kassoc*x(1-x)); 2 nonlinear params","I3+I5","M17",[2,3],"diagnostic_pending","general","O(nonlinear)")
add("M22","AB_association_equilibrium","association","A+B<->AB with K_AB; complex fraction from mass action; K=K_id - dK*c_AB; 2 params","I3+I5","M17",[2,3],"diagnostic_pending","general","O(nonlinear)")
add("M23","self_association_competition","association","K_AA,K_BB,K_AB competing; 3 params; total eps insufficient","I3+I5","M17",[2,3],"diagnostic_pending","general","O(nonlinear)")
add("M24","local_composition_correction","association","K=K_id+lambda*x(1-x)*(2x-1); 1 parameter fit from calibration","I1+I5","M08",[1,2,3],"identifiable_with_1_point","general","O(1)")
add("M25","excess_enthalpy_aux","thermodynamic","K or E correction from H^E feature; strict same DOI/pair/T training","I4+I5","M02",[0,1,2,3],"NOT_IDENTIFIABLE_LOCAL_ARCHIVE","general","O(1)","note=0 exact H^E matches to dielectric in local archive")
add("M26","excess_volume_aux","thermodynamic","E correction from V^E feature; strict same DOI/pair/T training","I4+I5","M02",[0,1,2,3],"NOT_IDENTIFIABLE_LOCAL_ARCHIVE","general","O(1)","note=0 exact V^E matches to dielectric")
add("M27","activity_coefficient_aux","thermodynamic","E correction from activity coefficient feature; strict same DOI/pair/T","I4+I5","M02",[0,1,2,3],"NOT_IDENTIFIABLE_LOCAL_ARCHIVE","general","O(1)","note=0 exact activity matches; 3 ionic pairs excluded")
add("M28","refractive_index_aux","auxiliary","E correction from n_D(x); fit on training-fold matched RI rows only","I4+I5","M02",[0,1,2,3],"partial_coverage","general","O(1)","note=41 exact RI rows; fallback M02 when RI unavailable")
add("M29","viscosity_aux","auxiliary","E correction from log viscosity excess; fit on training-fold matched viscosity rows only","I4+I5","M02",[0,1,2,3],"partial_coverage","general","O(1)","note=24 strict matched systems; fallback M02 when viscosity unavailable")
add("M30","multi_auxiliary_shrinkage","auxiliary","joint ridge shrinkage of RI+viscosity+H^E+V^E+activity features with missing indicators","I4+I5","M02",[0,1,2,3],"partial_coverage","general","O(1)","note=available features only; H^E/V^E/activity mostly missing")
for i,(mid,nm,kw) in enumerate([
    ("M31","Ridge",dict(alpha=3.0)),("M32","ElasticNet",dict(alpha=0.02,l1_ratio=0.5)),
    ("M33","PLS",dict(n_components=2)),("M34","KernelRidge_rbf",dict(alpha=1.0)),
    ("M35","RBF_SVR",dict(C=10.0,epsilon=0.1)),("M36","RandomForest",dict(n_estimators=150)),
    ("M37","ExtraTrees",dict(n_estimators=150)),("M38","GradientBoosting",dict(n_estimators=120)),
    ("M39","HistGradientBoosting",dict(max_iter=120)),("M40","Matern_GaussianProcess",dict(nu=1.5))],1):
    add(mid,nm,"ml","feature regression of eps(x) from frozen input level; see models/regression.py","I0..I4+I5","M02",[0,1,2,3],"identifiable_by_fit","not_guaranteed","model-dependent",
        "note=primary input I3; input ablation I0-I4 at b=1; random seed 20261218 headline, 3/10-seed stability")
add("M41","RK_coefficient_ridge","rk_coeff","RK3 coefficients from features via Ridge; Bayesian/ridge update with calibration","I3+I5","M09",[0,1,2,3],"identifiable_by_fit","general","O(1)")
add("M42","RK_coefficient_hierarchical","rk_coeff","RK3 coefficients shrunk to stratum/family prior; calibration update","I1+I5","M09",[0,1,2,3],"identifiable_by_fit","general","O(1)")
add("M43","RK_coefficient_multioutput_tree","rk_coeff","ExtraTrees multioutput regression of RK3 coefficients; calibration update","I3+I5","M09",[0,1,2,3],"identifiable_by_fit","general","O(n trees)")
add("M44","physical_baseline_GP_residual","gp_residual","M02 + GP residual over x and paired features conditioned on calibration residuals","I1+I3+I5","M02",[0,1,2,3],"identifiable_with_b_points","general","O(n^3)","note=training subset capped; seed 20261218")
add("M45","symmetric_features_parity_coefficients","rk_coeff","parity-aware ridge: even coefficients from symmetric features, odd from antisymmetric features","I3+I5","M09",[0,1,2,3],"identifiable_by_fit","parity_constrained","O(1)","note=exchange x->1-x flips odd coefficients")
add("M46","cross_temperature_partial_pooling","rk_coeff","RK3 prior mean pooled from same pair other T if in training, else global; calibration update","I1+I5","M09",[0,1,2,3],"identifiable_by_fit","general","O(1)")
add("M47","single_point_Bayesian_update","bayesian","E=x(1-x)sum A_j z^j; prior mean/cov from training folds; Gaussian update with one midpoint measurement; endpoint error propagated separately","I3+I5","M09",[0,1,2,3],"identifiable_with_prior","general","O(1)","note=main candidate; at b>1 uses only the first/midpoint measurement; main task b=1")
add("M48","two_point_asymmetric_Bayesian_update","bayesian","as M47 with K=4 and likelihood on two asymmetric calibration points (midpoint + offset)","I3+I5","M47",[2,3],"identifiable_with_2_points","general","O(1)","note=strategic two-point update; not defined at b=1")
add("M49","OOF_nonnegative_stacking","stacking","nonnegative least-squares stacking of base-model OOF predictions; nested within training folds","I1+I5","M47",[1],"identifiable_by_nested_fit","general","O(n base)","note=separate strategy table; b=1 only")
add("M50","budget_policy_with_abstention","policy","rule: accept/abstain/next-measurement by predicted success probability and EVSI; no point prediction","I1+I3+I5","M47",[0,1,2,3],"policy","general","O(1)","note=separate budget/abstention strategy; not in point leaderboard")

assert len(M)==50, len(M)
models = {
  "schema":"design06.models/v1","freeze_id":"design06-20261218",
  "created":"2026-12-18",
  "seeds":{"headline":[20261218],"stability3":[20261218,20261219,20261220],
           "finalist10":[20261218+i for i in range(10)]},
  "costs":{"eps_measurement":1.0,"eta_measurement":1.0,"joint_eps_eta":1.5,"unit":"relative cost units"},
  "input_levels":{"I0":"structure + T","I1":"+ pure endpoints and pure molar volume","I2":"+ independent pure properties (density, viscosity)","I3":"+ computed molecular/pair features (GFN2/ORCA, charges, H-bond complements)","I4":"+ independent mixture auxiliary (RI, H^E, V^E, activity; availability flags)","I5":"+ paid mixture measurements (b points of epsilon)","I6":"full-curve oracle upper bound (not a deployable model)"},
  "reference_rule":"volume_linear (old actual reference rule); unified/symmetric reference ablation in audit for key models",
  "models": M}
(C/"models.yaml").write_text(yaml.safe_dump(models, sort_keys=False, allow_unicode=True), encoding="utf-8")

splits = {
 "schema":"design06.splits/v1","freeze_id":"design06-20261218",
 "main":{"name":"graph_component_5fold","group":"connected component of DOI--unordered pair bipartite graph",
         "n_splits":5,"assignment":"greedy balanced by component size, sorted deterministically",
         "note":"no DOI or pair shared between train and test folds"},
 "secondary":{
   "LODO":{"group":"DOI","note":"leave-one-DOI-out; eligible DOIs with >=2 curves"},
   "leave_pair":{"group":"unordered pair_key","note":"leave-one-pair-out"},
   "leave_family":{"group":"chemical family (carbonate, ether, nitrile, sulfone, alcohol, ketone, ester, amide, nitro, hydrocarbon, other)","note":"hold out family; report coverage"},
   "leave_single_component":{"group":"single molecule (IK)","note":"hold out all curves containing molecule"},
   "same_pair_cross_temperature":{"group":"(pair,T)","note":"train other T of same pair; evaluate held-out T; diagnostic only"}
 },
 "evaluation":"secondary splits evaluated for pre-registered finalists {M02,M04,M09,M11,M41,M47}; no model selection on secondary splits"}
(C/"splits.yaml").write_text(yaml.safe_dump(splits, sort_keys=False, allow_unicode=True), encoding="utf-8")

budgets = {
 "schema":"design06.budgets/v1","freeze_id":"design06-20261218",
 "b_definition":"number of distinct mixture compositions with measured epsilon per (pair,T); target is an unmeasured original interior point",
 "b_values":[0,1,2,3],
 "acquisition_order":[{"budget":1,"design_x":0.5,"rule":"nearest unused measured interior point to 0.5"},
                      {"budget":2,"design_x":0.25,"rule":"add nearest unused measured point to 0.25"},
                      {"budget":3,"design_x":0.75,"rule":"add nearest unused measured point to 0.75"}],
 "constraints":["exclude query target from calibration points","if insufficient unused measured points record INSUFFICIENT_POINTS and do not drop the task silently","nearest measured point deviation dx recorded","all models share identical calibration points per task"],
 "main_task":"b=1 prediction of an unmeasured raw measured point epsilon; MSE within curve, hierarchical equal-weight aggregation over T, pair, DOI, then sqrt",
 "cost":{"b0":0.0,"b1":1.0,"b2":2.0,"b3":3.0,"eta_unit_cost":1.0,"joint_eps_eta_unit_cost":1.5},
 "inverse_design":{"target_fractions":[0.25,0.5,0.75],"target_definition":"eps_b + frac*(eps_a-eps_b)",
                    "tolerances":[1.0,0.5],"primary_tolerance":1.0,"feasible_x":[0.05,0.95],
                    "grid":"measured interior points excluding calibration points; x positions known, true eps hidden until lock",
                    "continuous":"optimized x evaluated by PCHIP of held-out measured points excluding calibration, no extrapolation",
                    "abstention":"predicted success probability <0.50 or no feasible x; report acceptance, hit-after-accept, all-task success, cost/hit, wrong abstention"},
 "eta_constraints":{"cap_definition":"eta_cap = 1.25 * sqrt(eta_a_pure * eta_b_pure) for joint feasible-region replay","joint_hit":"requires measured epsilon and measured viscosity at same condition"},
}
(C/"budgets.yaml").write_text(yaml.safe_dump(budgets, sort_keys=False, allow_unicode=True), encoding="utf-8")

gates = {
 "schema":"design06.gates/v1","freeze_id":"design06-20261218",
 "note":"new DESIGN-06 gates; do not overwrite historical gates; thresholds frozen before unblinding",
 "gates":[
  {"id":"D6-G0","criterion":"baseline audit reproduces D05 external 0/4->2/4 and 2.44->0.80, shape 0.7525/0.3371/0.1239/0.1151, and documents PCHIP/calibration/grid audit findings; differences attributed","status_rule":"PASS if all audited; PARTIAL if minor provenance gaps; FAIL otherwise"},
  {"id":"D6-G1","criterion":"main b=1 M47 vs RK1 paired RMSE relative reduction >=10% with 95% cluster-bootstrap CI upper bound <0; cluster = independent graph component; if <10 clusters descriptive only","status_rule":"PASS if >=10 clusters and criterion met; PARTIAL if direction only or <10 clusters; FAIL otherwise"},
  {"id":"D6-G2","criterion":"M47 vs inner-fold-selected strongest same-budget baseline, same 10% and CI criterion","status_rule":"PASS/PARTIAL/FAIL as D6-G1; selected baseline recorded per fold"},
  {"id":"D6-G3","criterion":"calibration per budget: Brier<=0.20 AND ECE<=0.10 AND calibration slope in [0.7,1.3] (pre-registered primary budget b=1; all budgets reported)","status_rule":"PASS if b=1 meets all and no budget has Brier>0.25; PARTIAL if some; FAIL otherwise"},
  {"id":"D6-G4","criterion":"abstention/reliability: at pre-registered budget b>=1, accepted coverage>=50% and observed hit>=90%; budget 0 reported separately","status_rule":"PASS if criterion met with calibrated probability; PARTIAL if uncalibrated but state reliability meets; FAIL otherwise"},
  {"id":"D6-G5","criterion":"next-measurement/cost: sequential policy (M50-style) improves hit per cost or reduces cost at same reliability vs fixed b=1 by >=10% with cluster CI excluding 0; otherwise report cost upper bound","status_rule":"PASS if criterion met; PARTIAL if descriptive; FAIL/NOT_ACHIEVED otherwise"},
  {"id":"D6-G6","criterion":"real-grid inverse replay at primary tolerance 1.0, budget b=1, M47: acceptance rate>=0.50 and accepted hit>=0.80; all-task success reported; if insufficient new data, coverage only","status_rule":"PASS if accepted coverage>=0.50 and accepted hit>=0.80 with DOI-cluster CI lower bound>=0.70; PARTIAL if coverage<0.50 or hit 0.70-0.80; FAIL otherwise"},
  {"id":"D6-G7","criterion":"continuous replay (no extrapolation) at b=1, M47: coverage>=0.50, accepted hit>=0.80, same CI rule as D6-G6","status_rule":"PASS/PARTIAL/FAIL as D6-G6"},
  {"id":"D6-G8","criterion":"independent new DOI blind validation: requires untouched DOI data frozen before unblinding; local archive already parsed in D01-05 is retrospective/stress only","status_rule":"PASS only with new untouched DOI; NOT_TESTED if none; no renaming of seen labels"},
  {"id":"D6-G9","criterion":"prospective experiment: timestamped prediction before real new measurement; grade 1-2 evidence","status_rule":"PASS only prospective; NOT_ACHIEVED/NOT_TESTED otherwise"},
  {"id":"D6-G10","criterion":"parity identity, Jacobian rank/condition/profile/synthetic recovery diagnostics and identifiability statuses for M08/M17-M24; negative results preserved","status_rule":"PASS if diagnostics executed and documented; PARTIAL if some models not run; FAIL otherwise"},
  {"id":"D6-G11","criterion":"CLI smoke/all/audit/blind stages, deterministic tests, cross-process reproducibility, hashes/manifest, tests/design05 + tests/design06 pass","status_rule":"PASS if all pass; PARTIAL if timeouts recorded; FAIL otherwise"}],
 "multiple_testing":"secondary comparisons within pre-registered family use Holm correction; no equivalence claims from non-significance; do not select best of 50 configs on test and report ordinary CI",
 "main_contrast":{"model":"M47","baseline":"M09_RK1","metric":"paired RMSE difference at b=1, hierarchical task/curve aggregation","alpha":0.05,"min_relative_reduction":0.10,"cluster":"graph_component","min_clusters_for_confirm":10},
 "primary_secondary_baseline":"inner-fold-selected among pre-registered baseline shortlist M01-M16,M41 at b=1",
 "leakage_rules":"all preprocessing/prior/feature selection/tuning/calibration only on outer training fold; masked labels must not change predictions; no measured mixture phi in zero-point models"}
(C/"gates.yaml").write_text(yaml.safe_dump(gates, sort_keys=False, allow_unicode=True), encoding="utf-8")
print("configs written", len(M))
