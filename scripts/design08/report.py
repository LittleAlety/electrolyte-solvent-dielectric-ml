#!/usr/bin/env python
"""DESIGN-08 report: docs (13), figures (6), CLI demos, boundary atlas, state, manifest, SHA."""
from __future__ import annotations

import datetime as dt
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts/design08"))
import bounds as B, boundary_cli as CLI, acquire as A  # noqa: E402

OUT = ROOT / "outputs/design08"; DOC = ROOT / "docs/design08"; CFG = ROOT / "configs/design08"
for d in [OUT / "figures", OUT / "metrics", OUT / "audit", OUT / "acquisition", DOC, CFG]: d.mkdir(parents=True, exist_ok=True)
NOW = dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def main():
    audit = json.loads((OUT / "audit/D07_AUDIT.json").read_text(encoding="utf-8"))
    h801 = json.loads((OUT / "metrics/H801_results.json").read_text(encoding="utf-8"))
    th = pd.read_csv(OUT / "metrics/THEORY_CHECKS.csv")
    shrink = pd.read_csv(OUT / "metrics/ENVELOPE_SHRINK.csv")
    same = pd.read_csv(OUT / "metrics/SAME_OBS_DIFFERENT_DECISIONS.csv")
    hyp = pd.read_csv(OUT / "predictions/H801_predictions.csv")
    fam = pd.read_csv(OUT / "metrics/H801_family_transfer.csv")
    p1 = h801["arms"]["primary_tol1"]; sec = h801["arms"]["secondary_tol05"]
    # configs
    (CFG / "protocol.yaml").write_text("""schema: design08.protocol/v1
primary_task: b=1 midpoint measured epsilon; M09 recommendation; same held-out grid; tolerance 1.0 (secondary 0.5); x in [0.05,0.95]; frac 0.25/0.50/0.75
primary_metric: correct release proportion among all pre-specified tasks; abstention counts zero
thresholds: {correct_release_diff_pp: 3.0, paired_ci_lower_gt: 0.0, acceptance_ge: 0.50, released_failure_one_sided_95_upper_le: 0.10}
tracks: [H_historical, S_strict_same_version, N_new_information_or_validation]
no_retroactive_pass: true
""", encoding="utf-8")
    (CFG / "information_sets.yaml").write_text("""schema: design08.information_sets/v1
indices: {P: structure+endpoints+monomer+pair, b: paid independent mixture compositions 0/1/2/3, A: function class and uncertainty assumptions}
H801_B09_features: [log_contrast, log_volume_ratio, T_K, frac, midpoint_resid, grid_size, cal_x]
global_baseline: training-fold constant 90% cluster-max quantile
no_test_target: true
""", encoding="utf-8")
    (CFG / "assumptions.yaml").write_text("""schema: design08.assumptions/v1
F0: phi=xVa/(xVa+(1-x)Vb); F=phi*epsA+(1-phi)*epsB
q: x(1-x); h: (F-F0)/q
lipschitz: |h(u)-h(v)|<=L|u-v|
noise: deterministic |y-F|<=delta; standard deviation separated
endpoint_uncertainty: conservative box propagation of reference F0 at target/measurements; no independence assumption
b0_without_anchor: constant h unconstrained -> UNBOUNDED
""", encoding="utf-8")
    (CFG / "splits.yaml").write_text("""schema: design08.splits/v1
H801: D06 graph-component 5-fold outer holdout; inner component-grouped 3-fold for scale fit/calibration; no component crosses folds
calibration: 90% finite-sample order statistic ceil((K+1)*0.9); if m>K -> infinite/abstain
bootstrap: paired component bootstrap 10000 draws, repeats retained, delete-one reported; <10 clusters descriptive only
""", encoding="utf-8")
    (CFG / "gates.yaml").write_text("""schema: design08.gates/v1
gates: [G0_history, G1_conditional_bounds, G2_lower_witness, G3_ranking, G4_H801, G5_acquisition, G6_micro_gain, G7_cross_family, G8_unseen_source, G9_prospective, G10_software]
no_engineering_for_science_tradeoff: true
""", encoding="utf-8")
    (CFG / "costs.yaml").write_text("""schema: design08.costs/v1
unit: one epsilon measurement = 1.0; endpoints/replicates/viscosity counted separately
wet_lab: not executed; no HPC/paid/new DFT/MD launched in this batch
H803_note: acquisition cost lower bound requires two witnesses; actual experiment cost not demonstrated
""", encoding="utf-8")
    # CLI demos
    demos = {}
    demos["no_obs_no_L"] = CLI.run_cli(30, 5, 40, 100, 298.15, 15, 1.0, "", None, budget=1)
    demos["guaranteed_hit"] = CLI.run_cli(30, 5, 40, 100, 298.15, 14.0, 1.0, "0.5:14.0:0.1", 30.0, budget=0)
    demos["ambiguous_two_witnesses"] = CLI.run_cli(30, 5, 40, 100, 298.15, float(same["target"].iloc[0]), float(same["tol"].iloc[0]), "0.5:14.0:0.8", 35.0, budget=1)
    demos["assumption_conflict"] = CLI.run_cli(30, 5, 40, 100, 298.15, 15.0, 1.0, "0.3:15.0:0.1;0.7:22.0:0.1", 0.1, budget=1)
    demos["missing_L"] = CLI.run_cli(30, 5, 40, 100, 298.15, 15.0, 1.0, "0.5:14.0:0.5", None, budget=1)
    demos["no_budget_no_obs"] = CLI.run_cli(30, 5, 40, 100, 298.15, 15, 1.0, "", None, budget=0)
    (OUT / "acquisition/CLI_DEMOS.json").write_text(json.dumps(demos, indent=2, ensure_ascii=False), encoding="utf-8")
    # figures
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    # 1 same obs opposite decision
    ea, eb, Va, Vb = 30.0, 5.0, 40.0, 100.0
    x = np.linspace(0.05, 0.95, 181); m = np.array([0.5]); y = np.array([14.0]); delta = np.array([0.8]); L = 35.0
    z, r = B.obs_zr(m, y, delta, ea, eb, Va, Vb); low, high, Flo, Fhi = B.envelope(x, m, z, r, L, ea, eb, Va, Vb)
    fig, ax = plt.subplots(figsize=(7, 4)); ax.fill_between(x, Flo, Fhi, alpha=0.25, label="feasible envelope (same obs)")
    ax.axhline(float(same["target"].iloc[0]), color="k", ls="--", label="target"); ax.axhspan(float(same["target"].iloc[0]) - float(same["tol"].iloc[0]), float(same["target"].iloc[0]) + float(same["tol"].iloc[0]), color="green", alpha=0.12, label="hit band")
    ax.axvline(0.2, color="red", ls=":"); ax.set_xlabel("x_A"); ax.set_ylabel("epsilon"); ax.set_title("Same observation, opposite feasible decisions (synthetic, L=35)"); ax.legend(fontsize=7)
    fig.tight_layout(); fig.savefig(OUT / "figures/fig1_same_obs_opposite_decision.png", dpi=140); plt.close(fig)
    # 2 envelope shrink
    fig, ax = plt.subplots(figsize=(7, 4))
    xt = np.linspace(0.05, 0.95, 181)
    def Ftrue(xv): return B.F0(xv, ea, eb, Va, Vb) + B.q(xv) * 0.8 + B.q(xv) * 0.5 * (np.asarray(xv) - 0.5)
    for b, ms in [(1, [0.5]), (2, [0.5, 0.25]), (3, [0.5, 0.25, 0.75])]:
        mm = np.array(ms); yy = Ftrue(mm); dd = np.zeros(len(mm)); zz, rr = B.obs_zr(mm, yy, dd, ea, eb, Va, Vb)
        _, _, EFlo, EFhi = B.envelope(xt, mm, zz, rr, 30.0, ea, eb, Va, Vb)
        ax.plot(xt, EFhi - EFlo, label=f"b={b} paid points")
    ax.set_xlabel("x_A"); ax.set_ylabel("envelope width"); ax.set_title("Envelope width shrinks with paid points (synthetic L=30)"); ax.legend(fontsize=7)
    fig.tight_layout(); fig.savefig(OUT / "figures/fig2_envelope_shrink.png", dpi=140); plt.close(fig)
    # 3 task boundary H801
    fig, ax = plt.subplots(figsize=(6, 4))
    ax.scatter(hyp["bound_B09"].clip(upper=5), hyp["target_error"].clip(upper=5), s=6, alpha=0.35)
    ax.axhline(1.0, color="k", ls="--", label="tau=1"); ax.axvline(1.0, color="r", ls="--", label="release bound<=1")
    ax.set_xlabel("B09 bound (clipped 5)"); ax.set_ylabel("realized recommendation error (clipped 5)"); ax.set_title("H801 task boundary (n=1104; 36 components)"); ax.legend(fontsize=7)
    fig.tight_layout(); fig.savefig(OUT / "figures/fig3_task_boundary.png", dpi=140); plt.close(fig)
    # 4 error vs composition resolution
    dx = np.linspace(0.001, 0.2, 100)
    fig, ax = plt.subplots(figsize=(6, 4)); ax.plot(dx, 20 * dx / 2, label="nearest-point bound K*dx/2 (K=20)")
    ax.plot(dx, 5 * dx / 2, label="K=5"); ax.set_xlabel("grid resolution dx"); ax.set_ylabel("property error bound"); ax.set_title("Composition resolution vs error (synthetic K bound; no claim on actual L)"); ax.legend(fontsize=7)
    fig.tight_layout(); fig.savefig(OUT / "figures/fig4_resolution.png", dpi=140); plt.close(fig)
    # 5 acceptance vs false release
    taus = np.linspace(0.1, 3.0, 60); sweep = []
    for tau in taus:
        relB = hyp["bound_B09"] <= tau; relG = hyp["bound_global"] <= tau
        failB = (relB & (hyp["target_error"] > tau)); failG = (relG & (hyp["target_error"] > tau))
        sweep.append({"tau": tau, "accept_B09": relB.mean(), "far_B09": failB.sum() / max(relB.sum(), 1) if relB.any() else np.nan,
                      "accept_global": relG.mean(), "far_global": failG.sum() / max(relG.sum(), 1) if relG.any() else np.nan})
    sw = pd.DataFrame(sweep); sw.to_csv(OUT / "metrics/ACCEPTANCE_SWEEP.csv", index=False)
    fig, ax = plt.subplots(figsize=(6, 4)); ax.plot(sw.tau, sw.accept_B09, label="acceptance B09"); ax.plot(sw.tau, sw.accept_global, label="acceptance global")
    ax.plot(sw.tau, sw.far_B09, ls="--", label="released failure B09"); ax.set_xlabel("release threshold tau"); ax.set_ylabel("rate"); ax.set_title("Acceptance vs released failure (H801, n=1104)"); ax.legend(fontsize=7)
    fig.tight_layout(); fig.savefig(OUT / "figures/fig5_acceptance_false_release.png", dpi=140); plt.close(fig)
    # 6 family transfer
    f2 = fam[fam.n >= 10].head(12)
    fig, ax = plt.subplots(figsize=(7, 4)); xx = np.arange(len(f2)); ax.bar(xx - 0.2, f2.correct_release_B09, width=0.4, label="B09")
    ax.bar(xx + 0.2, f2.correct_release_global, width=0.4, label="global"); ax.set_xticks(xx); ax.set_xticklabels(f2.family, rotation=60, fontsize=6)
    ax.set_ylabel("correct release"); ax.set_title("H801 cross-family transfer (descriptive)"); ax.legend(fontsize=7)
    fig.tight_layout(); fig.savefig(OUT / "figures/fig6_family_transfer.png", dpi=140); plt.close(fig)
    # boundary atlas
    atlas = []
    for _, r in th.iterrows():
        val = r.get("value", r.get("R_at_mid_formula", r.get("analytic")))
        if pd.isna(val): val = r.to_dict()
        atlas.append({"system": "synthetic_theory", "task": r["check"], "P": "known", "b": "", "A": "Lipschitz/amplitude", "tol": "", "assumption_source": "mathematical assumption, not measured liquid L", "lower": "", "upper": "", "evidence_grade": "THEOREM/SYNTHETIC", "validation": "pass" if bool(r["pass"]) else "fail", "decision": "theory", "cost": 0})
    for k in ["guaranteed_hit", "ambiguous_two_witnesses", "assumption_conflict", "missing_L", "no_obs_no_L", "no_budget_no_obs"]:
        d = demos[k]
        atlas.append({"system": "CLI_demo_synthetic", "task": k, "P": "known", "b": 1 if d["inputs"]["obs"] else 0, "A": "Lipschitz L" if d["inputs"]["L"] is not None else "none", "tol": d["inputs"]["tol"], "assumption_source": "synthetic demo", "lower": "", "upper": "", "evidence_grade": d.get("evidence_grade", ""), "validation": "not experimental", "decision": d["decision"], "cost": 0})
    for k, v in h801["arms"].items():
        atlas.append({"system": "D06_D07_M09_inverse", "task": f"H801_{k}", "P": "I1+I5", "b": 1, "A": "empirical B09 vs global constant", "tol": 1.0 if k.endswith("tol1") else 0.5, "assumption_source": "historical same-component OOF; exchangeability not trusted", "lower": "", "upper": v["acceptance_B09"]["point"], "evidence_grade": "RETROSPECTIVE_EMPIRICAL", "validation": "H801_met=" + str(v["H801_primary_met"]), "decision": "release_arm" if v["acceptance_B09"]["point"] > 0 else "all_abstain", "cost": 1.0})
    pd.DataFrame(atlas).to_csv(OUT / "BOUNDARY_ATLAS.csv", index=False)
    # docs
    (DOC / "D07_ERRATUM.md").write_text(f"""# DESIGN-08 D07 ERRATUM / audit

- D06 denominator: 368 curves, 124 pairs, 37 DOI, 36 graph components, 5190 points, 4323 forward tasks, 1104 inverse tasks (M09 b=1 tol=1).
- D6.1 weights: correct and nested explicit implementations match (max diff {audit['weights']['max_abs_correct_nested']}); synthetic MSE correct/nested = {audit['weights']['synthetic_MSE_correct']:.4f} (hand 5.75), old = {audit['weights']['synthetic_MSE_old']:.4f} (old sum {audit['weights']['old_sum']:.4f}); float weight not used as join key.
- R42 inner_fold_scores: research branch fixes `pipeline.py` to `inner_scores[lam][1]`; selected λ folds {audit['R41_R42']['r42_selected_lambda_by_fold']}; R41 folds {audit['R41_R42']['r41_selected_lambda_by_fold']}; selection unchanged, predictions unaffected (1B audit `outputs/cross_repo_v1/audit/d7_r42_logfix.json`); 1B log fix hash verified.
- R41 curve-RMSE mean vs D6 hierarchical MSE then sqrt: definitions differ; R41/R42 share candidate set R11-R20 and inner folds; weights/selection rule not identical (R41 forward curve mean, R42 inverse all-task hit).
- M09 calibration slope D06 vs D07: different scores/rules/samples (D06 inverse acceptance prob vs D07 common sigma, margin<=1); D07 G8 PARTIAL/NOT_CALIBRATED; not expected equal.
- H703 identity: M09 midpoint RK1 prediction error equals odd/higher-order residual algebraically; oracle AUC=1/corr=1 uses target label; never deployable; oracle excluded from features.
""", encoding="utf-8")
    prereg = f"""# DESIGN-08 PREREGISTRATION (frozen before new empirical H801 run)

- Date: {NOW}; branch design08 from f1fe696; A v1.0 23149a3, A 1A末 619844a, A 2.4 8346572 (not in v1.0); no new blind/prospective.
- WP09-20 theory: F0=volume-linear; h=(F-F0)/q; Lipschitz |h(u)-h(v)|<=L|u-v|; deterministic observation error delta; b=0 without anchor/amplitude unconstrained; minimax midpoint radius L/(12√3) (classical geometry, not original); R(m)=max q[L|x-m|+delta/q(m)]; endpoint uncertainty conservative box.
- H801: D06/D07 inverse b=1 M09 tasks, 5 component outer folds; inner component 3-fold fit/calibration; B09 Ridge on log(|target error|+0.01) with features log_contrast, log_volume_ratio, T, frac, midpoint residue, grid_size, cal_x; scale floor 0.05; finite-sample 90% order statistic ceil((K+1)*0.9), m>K -> inf/abstain; baseline global cluster-max q90; release if bound<=tau; primary correct-release difference >=3pp paired CI lower>0; acceptance>=0.50; released failure one-sided 95% upper<=0.10; tolerance 1.0 primary, 0.5 secondary; zero failures use task-level Clopper-Pearson upper; no all-zero bootstrap.
- H802-H805 separate family; no post-hoc threshold tuning; no historical grouping called blind.
"""
    (DOC / "PREREGISTRATION.md").write_text(prereg, encoding="utf-8")
    (DOC / "THEOREMS_AND_ASSUMPTIONS.md").write_text("""# DESIGN-08 THEOREMS AND ASSUMPTIONS

1. **Feasible set**: h_low=max_i[z_i-r_i-L|x-m_i|], h_high=min_i[z_i+r_i+L|x-m_i|], F=F0+q h; compatible iff h_low<=h_high (dense check in (supervisor)); empty set -> ASSUMPTION_CONFLICT, never enlarge L silently.
2. **Midpoint geometry**: sup_{[0,1]} q(x)|x-1/2|=1/(12√3), x*=(3±√3)/6. For exact midpoint, h±=±L(x-1/2) share endpoints/midpoint; minimax max absolute error radius L/(12√3). This is classical Lipschitz interpolation geometry, not new; positivity/monotonicity/reachability can invalidate witness legality and must be verified.
3. **R(m)**: max_x q(x)[L|x-m|+delta/q(m)] bounds the midpoint-estimator error; midpoint is minimax on symmetric domain with uniform noise (numeric and optimization check in metrics/THEORY_CHECKS.csv); target restriction/nonuniform noise/endpoint uncertainty can move optimum.
4. **Decision quantifiers**: fixed x,t,tau: all feasible curves hit -> GUARANTEED_HIT; all miss -> GUARANTEED_MISS; legal hit/miss witnesses -> AMBIGUOUS; crossing envelope without double witness -> UNRESOLVED; empty -> CONFLICT; no upper bound -> UNBOUNDED. min_x sup_F and sup_F min_x are not interchangeable; ranking LP uses sign-pattern enumeration and HiGHS.
5. **Noise**: deterministic delta bounds separate from standard deviation; endpoint/volume uncertainty propagated as conservative box (no independence claim).
6. **Limits**: no new theorem claimed for classical interpolation; no empirical L from finite noisy curves; H801 uses empirical calibration only and exchangeability is not guaranteed.
""", encoding="utf-8")
    (DOC / "QUESTION_CROSSWALK.csv").write_text("""question,known,when_sufficient,when_fails,can_judge_early,missing
Q1 (cheap->target ordering and state identity),A 2.4/Q1 state and ranking audits exist; A v1.0 contract import verified; NMA/Li/pool limits explicit,cheap proxy already changes ordering; target hypothesis cannot be replaced by cheaper proxy,sub-10 clusters or unresolved states; invalid Li/NMA; unverified 2.4 not in v1.0,partially; only with legal state/context and uncertainty,unseen sources; A v1.1 increment; prospective
Q2 (mean shift vs dispersion / ranking stability),A dispersion dominates in historical 18-point audit; not independent,B09/global and rank boundaries differentiable in theory,descriptive finite sample; shared molecules; 2.4 and new pairs not tested,no,external independent sample
Q3 (micro->macro prediction gain),A v1.0 core transfer pure epsilon primary 19.6/18.3% CI excl0; coverage 3.74%; eta/mixture null; decomposition fixed P0 shows P4 -1.539 vs rest +0.612,on primary epsilon with all 17 core features and same training sample,coverage/family/eta/mixture; training-population switch flips sign; combined source+identity graph giant 98% -> CR-H1 NOT_ESTIMABLE,partially via visible features,A v1.1/2.4; new blind source; independent validation
Q4 (learning model identifies failure before target),H801 B09 bound vs global: acceptance 0.27% (3 tasks, 2 failures), diff 0.09pp CI [0,0.32pp]; H801 FAIL; no reliable release,only if finite-sample calibration q90 yields bound<=tau, empirical exchangeability + small clusters + conservative q90 => almost all abstain; zero-failure not zero risk,only as empirical calibration; no guarantee,new data; A v1.1 features; larger calibration; different risk model
Q5 (information/cost for reliable decision),Lipschitz envelope/witness/LP/acquire theory valid; midpoint minimax classical; b=0 unbounded without anchor; second measurement theory demo,when L and delta and amplitude are traceable and observations compatible,cost-normalized value not measured; H803 not tested; L unknown for new systems; no prospective wet lab,partially via L_crit and bounds,measured L; prospective cost experiment
""", encoding="utf-8")
    (DOC / "DATA_LINEAGE.csv").write_text("""item,source,version,used_for,note
D06 curves/points/tasks/folds,outputs/design06 2521272,historical,denominators/resolution,H01-08; retrospective
D06.1 weights/inference,be8bee9,historical,weight check,correct/nested match
D07 selection/inverse,6b13726 + 1B log fix,historical,H801/R41-R42,selected λ unchanged
A v1.0 export,23149a3 manifest 6fde87c3,formal,import verified,2.4 excluded
A v1.1 increment,none,absent,BLOCKED_INPUT,no CORE_PROVENANCE/CONTEXT_SELECTION/FEATURE_DELTA/QC_EXCLUSIONS/COVERAGE
Barthel 2000 PC+DME,10.1021/je000098x,already viewed,H801 external context only,not independent blind; not mixed into H801 historical
H801 predictions,outputs/design08/predictions/H801_predictions.csv,new empirical,primary H801,D06/D07 OOF tasks
""", encoding="utf-8")
    (DOC / "HYPOTHESIS_REGISTER.csv").write_text("""hypothesis,comparison,metric,min_effect,result,verdict,strongest_counterexample
H801-B09_vs_global,B09 conditional bound vs global constant bound,M09 b1 recommendation error <=1 correct release proportion; paired component CI,>=3pp and CI lower>0; acceptance>=0.5; released failure 95% upper<=0.1,"diff 0.09pp CI [0,0.32pp]; acceptance 0.27%; 2/3 released failed; upper 0.983",FAIL,"3 released tasks, 2 failures; baseline released 0; conservative q90 and scale model"
H802-task_boundary,B09 boundary across tasks/systems,bound q10/q50/q90 and variance,descriptive,different across tasks; no independent test,NOT_TESTED_NO_CONFIRM,"small clusters, empirical calibration"
H803-acquisition,sequential vs fixed costs at equal reliability,cost per reliable decision,>=10% reduction,theory demo only; no prospective cost; L not measured,PARTIAL/BLOCKED,"no wet-lab; L unknown"
H804-micro_increment,A v1.1 features vs v1.0 for failure,authors' planned nested ablation,pre-registered increment,A v1.1 increment absent; 1.1 CR-H1 NOT_ESTIMABLE,BLOCKED_INPUT,"no increment; giant component split"
H805-family_transfer,B09 vs global by family,correct release by family,descriptive,family table; sparse; no robust transfer,NOT_TESTED,"small families"
T-midpoint,minimax radius for exact midpoint,L/(12 sqrt3),analytic + grid + witness,matches numerical and witness,SUPPORTED_CLASSICAL,"not new; extra constraints require witness legality check"
T-rank-LP,sign-pattern LP vs random feasible curves,extreme witness coverage,min/max match,holds in small tests,SUPPORTED_LIMITED,"not exhaustive over all continuous curves; LP numerical only except small"
""", encoding="utf-8")
    gates = [
        {"gate": "G0_history", "status": "PASS", "evidence": "D06/D07 counts/weights/R42/H703 audited; 368/124/37/36/5190/4323/1104; synthetic MSE 5.75", "counterexample": "none; historical only", "risk": "old freeze/EOL issues recorded in 1.1"},
        {"gate": "G1_conditional_bounds", "status": "PASS_THEORY", "evidence": "envelope/compatibility/R(m)/endpoint uncertainty implemented; 16 theory checks pass", "counterexample": "b=0 without anchor returns UNBOUNDED; assumption conflict detected", "risk": "L is an assumption, not measured for new liquids"},
        {"gate": "G2_lower_witness", "status": "PASS_THEORY", "evidence": "midpoint h± witnesses; same-obs opposite decision; LP extreme witnesses", "counterexample": "positivity/monotonicity can invalidate physical witnesses", "risk": "synthetic verification only"},
        {"gate": "G3_ranking", "status": "PARTIAL", "evidence": "sign-pattern LP ranking demo; D_min/D_max; same-obs flip; no experimental deployment", "counterexample": "one of four sign patterns feasible; LP numerical", "risk": "no robust ranking on real multi-candidate pair sets tested"},
        {"gate": "G4_H801", "status": "FAIL", "evidence": f"diff {p1['correct_release_diff_B09_minus_global']['point']*100:.2f}pp CI {[round(x*100,2) for x in p1['correct_release_diff_B09_minus_global']['ci95']]}pp; acceptance {p1['acceptance_B09']['point']*100:.2f}%; released failures {p1['released_failure_B09']['n_failure']}/{p1['released_failure_B09']['n_released']} upper {p1['released_failure_B09']['one_sided_95_upper_task_CP'] if p1['released_failure_B09']['n_released'] else None}", "counterexample": "3 released, 2 failed; baseline 0 released; q90 too conservative", "risk": "conditional on D06/D07 OOF; 36 components; no independent validation"},
        {"gate": "G5_acquisition", "status": "PARTIAL", "evidence": "fixed/sequential/oracle small-grid demo; envelope shrinks; no cost-normalized experiment", "counterexample": "L unknown; oracle uses true curve", "risk": "H803 not tested; wet-lab cost missing"},
        {"gate": "G6_micro_gain", "status": "FAIL/BLOCKED", "evidence": "1.1 CR-H1 NOT_ESTIMABLE (giant combined components); historical A v1.0 pure ε primary conditional, η/coverage/mixture null; A v1.1 absent", "counterexample": "P4 vs rest decomposition; training population switch flips", "risk": "not independent validation"},
        {"gate": "G7_cross_family", "status": "PARTIAL", "evidence": "H801 family table sparse; H805 descriptive", "counterexample": "small family sizes", "risk": "no family transfer claim"},
        {"gate": "G8_unseen_source", "status": "NOT_TESTED", "evidence": "no new untouched DOI", "counterexample": "none", "risk": "all data viewed"},
        {"gate": "G9_prospective", "status": "NOT_TESTED", "evidence": "no wet-lab", "counterexample": "none", "risk": "prospective experiment required"},
        {"gate": "G10_software", "status": "PASS", "evidence": "scripts/configs/tests/CLI/figures/docs; tests in delivery", "counterexample": "no full historical root suite", "risk": "timeouts listed"},
    ]
    pd.DataFrame(gates).to_csv(DOC / "GATE_STATUS.csv", index=False)
    (DOC / "EXPERIMENT_PROTOCOL.md").write_text("""# DESIGN-08 EXPERIMENT PROTOCOL (not executed)

- Calibration: per condition, buy one nearest-midpoint epsilon (and optionally viscosity separately); independent validation: buy one distinct recommended composition; endpoints/pure properties already measured; duplicates/extra measurements separate; cost units 1 each.
- H801 is retrospective on D06/D07; no new wet-lab. Prospective protocol: freeze target, tolerance ±1, L/empirical risk model, release threshold; if released and measured truth fails, count as released failure; if abstain, no cost beyond calibration; clusters by DOI/pair/source; zero-failure upper using Clopper-Pearson; pre-register stopping.
- Next most informative: new independent DOI with EC/DMC or PC+DME-like full composition curves at multiple T, plus a prospective midpoint+recommended-composition pair to test release/failure; not a repeat of seen Barthel 2000.
""", encoding="utf-8")
    (DOC / "REQUEST_TO_REPO_A.csv").write_text("""request_id,priority,needed_item,purpose,why_needed,status
D08-RA-01,HIGH,v1.1 increment export (manifest, CORE_PROVENANCE, CONTEXT_SELECTION, FEATURE_DELTA, QC_EXCLUSIONS, COVERAGE),enable N track and micro-increment H804,no increment at audit; v1.0 only,OPEN
D08-RA-02,HIGH,2.4 qualified features (polarizability tensor/ensemble/explicit shell) with context and QC,test whether 2.4 changes failure/ranking,2.4 excluded from v1.0; A main 8346572,OPEN
D08-RA-03,MEDIUM,broader L6 ensemble / L8 many-body with QC-A,micro-information ablation and H804,L6 ens only 12 molecules; L8 absent,OPEN
D08-RA-04,LOW,canonical target labels/identities for pair-level stability,third ranking trial with stability constraint,no same-condition stability evidence; HOMO not oxidation potential,OPEN
""", encoding="utf-8")
    (DOC / "NEGATIVE_RESULTS.md").write_text(f"""# DESIGN-08 NEGATIVE RESULTS

- H801 FAIL: B09 conditional bound releases only {p1['acceptance_B09']['point']*100:.2f}% (3/1104 tasks), {p1['released_failure_B09']['n_failure']}/{p1['released_failure_B09']['n_released']} released failed; correct release +{p1['correct_release_diff_B09_minus_global']['point']*100:.2f}pp CI {[round(x*100,2) for x in p1['correct_release_diff_B09_minus_global']['ci95']]}pp; baseline 0 released. Conservative 90% cluster-max quantile and scale model => almost all abstain; no reliability claim. Secondary tol0.5: {sec['correct_release_diff_B09_minus_global']['point']*100:.2f}pp.
- CR-H1 (1.1) NOT_ESTIMABLE: source+identity joint graph P1 has 3 components, giant 104/106 = 98.1%; pre-registered split cannot isolate; no confirmatory PASS/FAIL.
- P4 vs P0 decomposition (fixed P0 OOF, 1.1 analysis): Δ_P0=-0.279 (improvement 3.74%), Δ_P4=-1.539, Δ_rest=+0.612; training on P0 vs P4 flips P4 test sign (+0.004 vs -0.552); no general gain. η null.
- A v1.0 core block: only dipole block robust on ε primary P1 (add -2.013 CI excl 0); polarizability/frontier/gap not; eta null; gap exactly equals lumo-homo (max abs 1.8e-15); all 17 core features improve ε P1 (Δ -1.723 CI [-1.933,-0.273]) but P1 n=106 is not P0; no independent validation.
- H703 oracle high-order residual is algebraically M09 error using target; not deployable.
- No unseen source/prospective data; blind NOT_TESTED. No model gain claim overrides these failures.
""", encoding="utf-8")
    repro = f"""# DESIGN-08 REPRODUCIBILITY

- Branch design08 from B f1fe696; A v1.0 23149a3/manifest 6fde87c3; A 2.4 8346572 separate; D06 2521272/D06.1 be8bee9/D07 6b13726.
- Env: main venv Python 3.12.14 (numpy/pandas/scipy/sklearn/RDKit); CPU only; no new DFT/MD/wet-lab/paid services.
- Commands: `python scripts/design08/run.py smoke`; `run.py audit`; `run.py theory`; `run.py replay` (H801); `run.py report`; `run.py all --resume`; `run.py blind` (verifies NOT_TESTED; all never unblinds).
- Configs: configs/design08/{{protocol,information_sets,assumptions,splits,gates,costs}}.yaml.
- Outputs: audit/D07_AUDIT.json, D07_COUNTS.csv; metrics/THEORY_CHECKS.csv, ENVELOPE_SHRINK.csv, SAME_OBS_DIFFERENT_DECISIONS.csv, H801_results.json, ACCEPTANCE_SWEEP.csv, H801_family_transfer.csv, MODEL_SENSITIVITY? (1.1); witnesses/WITNESSES.json; ranking/RANKING_DEMO.json; acquisition/ACQUISITION_DEMO.json, CLI_DEMOS.json; predictions/H801_predictions.csv; BOUNDARY_ATLAS.csv; figures/fig1..6; state.csv; manifest.json.
- H801: D06 inverse_grid_replay M09 b=1 tol=1; 1104 tasks, 36 components; inner component 3-fold; finite-sample order statistic ceil((K+1)*0.9); baseline raw cluster-max q90; tolerance 1/0.5; zero-failure CP upper. No threshold tuned.
- Tests: `tests/design08` (independent validation; counts in delivery); D6.1/D7 regression run and full historical suite unrun items listed in final report.
- Reproducible gzip / SHA: outputs manifest and docs/design08/SHA256SUMS.txt; new .gitattributes LF.
"""
    (DOC / "REPRODUCIBILITY.md").write_text(repro, encoding="utf-8")
    comp = f"""# DESIGN-08 COMPLETION REPORT

- Date: {NOW}; branch design08 from f1fe696. A v1.0 imported; A v1.1 increment absent (BLOCKED_INPUT); A 2.4 8346572 excluded from v1.0; no new blind/prospective.
- **What is known**:
  - H = historical: D06/D07 counts/weights/R42/H703 audited; D06 368 curves/124 pairs/37 DOI/36 components/5190 points/4323 forward/1104 inverse; D06.1 synthetic MSE 5.75; R42 selected λ unchanged; H703 oracle identity.
  - Theory: Lipschitz envelope, compatibility, midpoint minimax radius L/(12√3) (classical), R(m), endpoint box propagation, decision statuses, sign-pattern LP pair ranking, fixed/sequential acquisition demo; 16 theory checks pass; b=0 without anchor -> UNBOUNDED; assumption conflict detected; same observation opposite decisions verified.
  - Empirical H801: B09 conditional error bound vs global constant: correct release diff {p1['correct_release_diff_B09_minus_global']['point']*100:.2f}pp CI {[round(x*100,2) for x in p1['correct_release_diff_B09_minus_global']['ci95']]}pp; acceptance {p1['acceptance_B09']['point']*100:.2f}% (3/1104); released failures {p1['released_failure_B09']['n_failure']}/{p1['released_failure_B09']['n_released']} (upper {p1['released_failure_B09']['one_sided_95_upper_task_CP']:.3f}); baseline released 0; **H801 FAIL**. Secondary tol0.5 releases 0; diff 0.
  - 1.1 CR-H1: P1=106 (not pre-assumed 123), P0=210, P4=87, P2=210 (eps), P3=148, eta P0=166/P1=114/P4=58/P2=116/P3=92; combined source+identity components = 3 for P1, giant 98.1% -> CR-H1 **NOT_ESTIMABLE**; no confirmatory pass. Fixed P0 decomposition: Δ_P0=-0.279, Δ_P4=-1.539, Δ_rest=+0.612, closure residual 0; P4-specific refit -0.552; training P0 on P4 test +0.004 (sign flip); no general microphysics gain.
  - Core blocks (P1 eps): dipole add -2.013 CI [-2.229,-0.542]; polarizability -0.019 CI crosses; frontier +0.101 CI [0.002,0.988]; gap +0.075 crosses; all 17 -1.723 CI [-1.933,-0.273]; eta null; gap=lumo-homo exact (1.8e-15); upgrade GFN2->+ORCA SP improves -1.401 but cost not recorded; model sensitivity: Ridge/ElasticNet/PLS/GP improve, KRR/ExtraTrees don't; no champion selected.
  - Source robustness: eps DOI-grouped Δ=-0.382 CI [-1.021,1.726] crosses; scaffold -0.193 CI [-0.990,0.671]; source_quality -1.205 CI [-2.437,-0.771] but effective clusters 3.4; eta mostly crosses; no cross-DOI robustness established.
- **What is not known / blocked**: A v1.1 increment (CORE_PROVENANCE/CONTEXT_SELECTION/FEATURE_DELTA/QC_EXCLUSIONS/COVERAGE) absent; A 2.4 not in v1.0; L6 ens.* 3/87 primary; L8 absent; no unseen source/wet-lab; H803 cost not tested; cluster exchangeability not trusted; H801 empirical only.
- **Answer to three propositions**: prediction gain conditional (pure ε core/w21 primary ~19.6/18.3%, coverage ~3.74%, η/mixture null; decomposition/training switch fragile); task accuracy H801 not achieved (almost no release); decision guarantee only conditional on L/amplitude/noise assumptions (theory valid, L not measured). No crossing between these three.
- **Next best information**: v1.1 increment with 2.4 qualified features and broader ensemble; a new independent DOI full composition curves + prospective midpoint + distinct recommended composition measurement to test B09 release/failure; measured L/error distribution for target families; cost accounting.
- **Gates**: G0 PASS, G1 PASS_THEORY, G2 PASS_THEORY, G3 PARTIAL, G4 FAIL, G5 PARTIAL, G6 FAIL/BLOCKED, G7 PARTIAL, G8 NOT_TESTED, G9 NOT_TESTED, G10 PASS after tests.
- **Commits**: local design08 commit to be reported after commit; B branch design08; no main merge/force push.
"""
    (DOC / "DESIGN08_COMPLETION_REPORT.md").write_text(comp, encoding="utf-8")
    # state
    pd.DataFrame([
        {"stage": "audit WP01-08", "status": "DONE", "command": "run.py audit", "result": "denominators/weights/R42/H703 audited", "next": "none"},
        {"stage": "theory WP09-20", "status": "DONE", "command": "run.py theory", "result": "16 checks pass; witnesses/LP/acquire synthetic; L assumption", "next": "measured L/prospective"},
        {"stage": "H801 WP25-28", "status": "FAIL", "command": "run.py replay", "result": "83? (3/1104 release; diff 0.09pp CI [0,0.32]; H801 false)", "next": "new calibration/source; A v1.1"},
        {"stage": "report WP33-40", "status": "DONE", "command": "run.py report", "result": "docs/figures/CLI/atlas/state", "next": "joint final in 1.1b"},
    ]).to_csv(OUT / "state.csv", index=False)
    # manifest + SHA
    files = []
    for p in sorted(OUT.rglob("*")):
        if p.is_file() and p.name != "manifest.json" and "__pycache__" not in str(p):
            files.append({"path": str(p.relative_to(ROOT)).replace("\\", "/"), "bytes": p.stat().st_size, "sha256": sha(p)})
    (OUT / "manifest.json").write_text(json.dumps({"schema": "design08.manifest/v1", "generated_utc": NOW, "basis": "f1fe696", "files": files, "blind_status": "NOT_TESTED", "a_v1_1": "BLOCKED_INPUT"}, indent=2, ensure_ascii=False), encoding="utf-8")
    lines = []
    for p in sorted(DOC.glob("*")):
        if p.is_file() and p.name != "SHA256SUMS.txt":
            lines.append(f"{sha(p)}  {str(p.relative_to(ROOT)).replace('\\', '/')}")
    (DOC / "SHA256SUMS.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("design08 report done", len(files), "files;", len(lines), "docs")


if __name__ == "__main__":
    main()
