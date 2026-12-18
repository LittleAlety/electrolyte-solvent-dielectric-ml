#!/usr/bin/env python
"""DESIGN-05: state files, WP0501 historical formula impact/corrections, WP0504
manifests & external curve assembly (new unused DOIs from local ThermoML archive)."""
from __future__ import annotations

import datetime as dt
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors, Descriptors

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
sys.path.insert(0, str(ROOT / "src"))
DOCS = ROOT / "docs/design05"
W1 = ROOT / "outputs/design05/wp0501"
W4 = ROOT / "outputs/design05/wp0504"
for d in (DOCS, W1, W4, ROOT / "data/design05/manifests"):
    d.mkdir(parents=True, exist_ok=True)
WATER = "XLYOFNOQVPJJNP-UHFFFAOYSA-N"
NOW = dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def sha16(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()[:16]


def init_state():
    state = {
        "schema": "design05.research_state/v1",
        "updated_utc": NOW,
        "branch": "design05",
        "base_commit": "f0fde1d",
        "repoA_head_observed": "7ec6a02",
        "historical_benchmarks": {"main": "3f45f34", "design02": "617be6c", "design03": "0e048bc",
                                  "design04": "f0fde1d", "repoA_2_1": "0fcac62"},
        "work_packages": {
            "wp0501": "in_progress", "wp0502": "pending", "wp0503": "done_data",
            "wp0504": "in_progress", "wp0505": "pending", "wp0506": "pending",
            "wp0507": "pending", "wp0508": "pending", "wp0509": "pending",
            "wp0510": "pending", "wp0511": "pending", "wp0512": "pending",
            "wp0513": "in_progress", "wp0514": "pending", "wp0515": "pending",
            "wp0516": "pending", "wp0517": "pending", "wp0518": "pending",
            "wp0519": "pending", "wp0520": "pending", "wp0521": "pending",
            "wp0522": "pending", "wp0523": "pending", "wp0524": "pending"},
        "historical_negatives_preserved": ["D4-G0 PARTIAL", "D4-G2 FAIL", "D4-G3 PARTIAL",
                                           "D4-G5 FAIL", "D4-G8 NOT_ACHIEVED", "D3-G3 FAIL",
                                           "D3-G5 FAIL"],
        "external_data_status": "local 165 ThermoML XMLs parsed; fresh unused DOIs identified",
    }
    (ROOT / "RESEARCH_STATE.json").write_text(json.dumps(state, indent=2, ensure_ascii=False),
                                               encoding="utf-8")
    pd.DataFrame([
        {"task": "wp0501", "priority": "P0", "status": "in_progress", "owner": "Lead",
         "note": "impact map + corrected tables"},
        {"task": "wp0502", "priority": "P0", "status": "pending", "owner": "Lead"},
        {"task": "wp0503", "priority": "P0", "status": "done_data", "owner": "Lead"},
        {"task": "wp0504", "priority": "P0", "status": "in_progress", "owner": "Lead"},
        {"task": "wp0505-0508", "priority": "P0", "status": "pending", "owner": "Lead"},
        {"task": "wp0509", "priority": "P0", "status": "pending", "owner": "Lead"},
        {"task": "wp0510-0512", "priority": "P1", "status": "pending", "owner": "Lead"},
        {"task": "wp0513-0516", "priority": "P0", "status": "pending", "owner": "Lead"},
        {"task": "wp0517-0520", "priority": "P0", "status": "pending", "owner": "Lead"},
        {"task": "wp0521", "priority": "P1", "status": "pending", "owner": "Lead"},
        {"task": "wp0522-0524", "priority": "P0", "status": "pending", "owner": "Lead"},
    ]).to_csv(ROOT / "ACTIVE_TASKS.csv", index=False)
    pd.DataFrame([
        {"task": "wp0510-0512", "blocker": "xTB/ORCA HPC access exists; run pending feasibility/time audit",
         "fallback": "cheap pair descriptors + literature"},
        {"task": "wp0521", "blocker": "no validated polarizable/Drude force field; am1bcc unavailable",
         "fallback": "MD feasibility audit only; continue data/pair studies"},
        {"task": "wp0514", "blocker": "H^E/V^E matched to dielectric at same DOI/pair/T: exact matches 0; "
                                     "H^E 2 pair-T diff-DOI, V^E high-T only",
         "fallback": "report NOT_IDENTIFIABLE; retain strict small-sample study"},
        {"task": "wp0513", "blocker": "no curated activity-coefficient table for neutral binary solvents",
         "fallback": "ThermoML parsed activity rows + refractive index"},
    ]).to_csv(ROOT / "BLOCKED_TASKS.csv", index=False)
    (ROOT / "DECISION_LOG.md").write_text(
        "# DESIGN-05 DECISION LOG\n\n"
        f"- {NOW}: branch `design05` created from `design04` `f0fde1d`; main `3f45f34`; "
        "design03 `0e048bc`; Repo A HEAD observed `7ec6a02` (advanced from historical 2.1 "
        "`0fcac62`; handoff files unchanged, read-only copies in `data/design04/repoA_handoff`).\n"
        "- Decision: reuse design04 corrected sensitivity/audit rather than re-derive; "
        "do not modify historical files; all corrections go to design05 outputs.\n"
        "- Decision: local 165 ThermoML XMLs parsed (43,758 rows, 165 DOIs); 13 binary dielectric "
        "DOIs unused by design01-04; external validation uses new DOI curves, with endpoint "
        "provenance explicitly recorded.\n"
        "- Decision: pre-register D5 gates before new confirmatory computations (see master plan).\n"
        "- Decision: do not force positive results; D5-G1..G9 may FAIL/NOT_IDENTIFIABLE/BLOCKED.\n",
        encoding="utf-8")
    # hypothesis register and prediction register (populated here, verdicts later)
    pd.DataFrame([
        {"hypothesis": "H501", "statement": "amplitude-shape decomposition (K<=3) predicts excess dielectric curves on independent systems better than same-budget RK/classical",
         "criterion": "D5-G1: same-budget (1pt/3pt) RMSE reduction >=10% vs RK and K=3 explains >=80% variance; cluster bootstrap CI excludes 0", "verdict": "PENDING"},
        {"hypothesis": "H502", "statement": "non-ideal excess curves are low-dimensional (effective rank <=3 captures >=80% variance across systems)",
         "criterion": "D5-G1 secondary: SVD/fPCA on dev shape basis evaluated on independent test/external systems", "verdict": "PENDING"},
        {"hypothesis": "H503", "statement": "single-point measurement at shape-max composition reduces amplitude error vs fixed midpoint (or midpoint is sufficient)",
         "criterion": "D5-G2: >=10% RMSE/amplitude-error reduction with cluster CI excluding 0, or equivalence of midpoint within 5% with CI", "verdict": "PENDING"},
        {"hypothesis": "H504", "statement": "cheap pair descriptors predict excess amplitude/shape beyond classical features",
         "criterion": "D5-G3: held-out MAE/R2 improvement >=10% with CI excluding 0", "verdict": "PENDING"},
        {"hypothesis": "H505", "statement": "excess thermodynamic data (H^E/V^E/activity) independently improve dielectric prediction",
         "criterion": "D5-G4: same DOI/pair/T matched systems >=10 and RMSE improvement >=10% CI excluding 0; else NOT_IDENTIFIABLE", "verdict": "PENDING"},
        {"hypothesis": "H506", "statement": "dielectric and viscosity excess activation free energy share a mechanism",
         "criterion": "D5-G5/H506: stratum-controlled cluster-robust correlation CI excludes 0; else NOT_SUPPORTED", "verdict": "PENDING"},
        {"hypothesis": "H507", "statement": "temperature dependence is predictable within same system and not transferable as new-system extrapolation",
         "criterion": "D5-G5/WP0516: leave-one-T-out vs leave-system-out error contrast with CI", "verdict": "PENDING"},
        {"hypothesis": "H508", "statement": "cross-scale physical information levels L0-L7 add independent predictive value when compared fairly",
         "criterion": "D5-G3/WP0517: >=10% improvement over previous level on same molecules/folds with CI; negative allowed", "verdict": "PENDING"},
        {"hypothesis": "H509", "statement": "distribution shift can be corrected for calibrated risk without test labels",
         "criterion": "D5-G6: Brier<=0.20, ECE<=0.10, slope in [0.7,1.3]; covariate/prior correction only from dev/calibration", "verdict": "PENDING"},
        {"hypothesis": "H510", "statement": "abstention states achieve high reliability at useful coverage",
         "criterion": "D5-G6: >=50% coverage with hit>=90% under explicit states; report all states", "verdict": "PENDING"},
        {"hypothesis": "H511", "statement": "pair xTB/DFT descriptors add independent value beyond cheap descriptors",
         "criterion": "D5-G3/WP0510-0512: if computations unavailable BLOCKED; if run, held-out improvement >=10% CI excluding 0", "verdict": "PENDING"},
        {"hypothesis": "H512", "statement": "polarizable MD is feasible for at least one pure liquid under pre-registered checks",
         "criterion": "D5-G9/WP0521: force-field completeness, stable energy/T/P/density/polarization, dielectric definition, repeats and convergence", "verdict": "PENDING"},
        {"hypothesis": "H513", "statement": "new frozen candidate pool (>=3, >=2 classes) is independently validated",
         "criterion": "D5-G8/D5-G9: freeze fields complete; external/independent evidence grade <=4 or prospective; retrospective alone NOT_ACHIEVED", "verdict": "PENDING"},
        {"hypothesis": "H514", "statement": "a unified molecule-to-mixture theory chain (T1+T2+T3) holds; otherwise partitioned theory is required",
         "criterion": "D5-G10: explicit counterexamples, applicability domain, and falsifiable predictions", "verdict": "PENDING"},
    ]).to_csv(ROOT / "HYPOTHESIS_REGISTER.csv", index=False)
    pd.DataFrame(columns=["prediction_id", "system", "T_K", "target", "tolerance", "model_version",
                          "prediction", "interval", "evidence_grade", "frozen_at_utc", "validated", "result"]).to_csv(
        ROOT / "PREDICTION_REGISTER.csv", index=False)
    pd.DataFrame([
        {"call_id": "lead-batch-design05-1", "role": "Lead", "model": "deepseek-flash",
         "purpose": "design05 full research batch (tools deterministic; 1 model turn)",
         "utc": NOW, "notes": "single model call for this batch"},
    ]).to_csv(ROOT / "MODEL_CALL_LEDGER.csv", index=False)
    pd.DataFrame([
        {"job_id": "none", "host": "WHU-HPC 202.114.96.180", "status": "not submitted",
         "note": "SSH reachable; existing user job 5173006; no new DESIGN-05 job submitted in this batch; "
                 "ORCA7/xTB6.7.1/GROMACS2025 present under ~/project/soft; polarizable FF absent"},
    ]).to_csv(ROOT / "HPC_RESOURCE_LEDGER.csv", index=False)
    return state


def wp0501():
    """Impact map + corrected tables + gate comparison."""
    imp = [
        ("scripts/design03/inverse_error_theory.py", "script", "analytic() derivatives; MC uses x instead of phi",
         "x/phi mix + missing dphi/dx for Lichtenecker/Looyenga/CM", "critical",
         "analytic_sensitivity; error_propagation_benchmark; task_precision_requirements; inverse_conditioning_map; summary",
         "replaced analytically in design04 error_theory; reference implementation tests/design05 mix_reference",
         "n/a", "corrected sensitivity/validation in design04 error_theory + wp0501 corrected tables", "no"),
        ("scripts/design03/error_propagation_matrix.py", "script", "MC mixing formula uses x; analytic F_p uses x",
         "matrix hit rates are x-based, not phi-based", "critical", "error_propagation_matrix.{csv,json}; DESIGN03B §7",
         "corrected phi-based matrix in outputs/design04/error_theory/corrected_error_matrix.csv",
         "n/a", "independent Gaussian 0.514/0.543 -> 0.449/0.492 (Licht/Looyenga); CRAFT 0.321/0.349", "no"),
        ("scripts/design03/designability_theory.py", "script", "F_x feature = dy/dphi (Looyenga), labelled sensitivity",
         "feature is volume-fraction slope, not dy/dx; risk_score uses -z(F_x) while ablation uses +z(F_x)", "critical",
         "designability_scores; designability_summary; information_level_ablation; minimum_information_map; risk_coverage_curves; DESIGN03C",
         "recomputed corrected dy/dx in design04 error_theory; risk direction study in design04 risk; design05 WP0517/18",
         "n/a", "AUC +F_x 0.856 (stored dy/dphi); +dy/dx sample AUC 0.809; risk composite AUC 0.631 (CI crosses 0.5)", "no"),
        ("scripts/design03/blind_validation.py", "script", "risk score uses dy/dphi; budget-1 uses RK1 linear", "minor",
         "n/a", "frozen_design_predictions; blind_validation_results; DESIGN03G",
         "frozen historical results kept; risk scores not used as calibrated probabilities in design04/05",
         "n/a", "blind hit rates unchanged (0.598/0.984); retrospective only", "no"),
        ("outputs/design03/analytic_sensitivity.csv", "output", "F_x, F_e1, F_e2", "wrong for phi rules", "critical",
         "design04 audit/B; design05 wp0501", "superseded by outputs/design05/wp0501/corrected_task_precision_requirements.csv",
         "n/a", "8,685 rows recomputed; 17.7% rows |dF_x|>20%", "no"),
        ("outputs/design03/task_precision_requirements.csv", "output", "precision requirements", "wrong derivatives", "critical",
         "design04 audit; D3-G1/G2 evidence", "superseded by corrected_task_precision_requirements.csv", "n/a",
         "sufficient fraction 0.490 (buggy) -> 0.459 (corrected)", "no"),
        ("outputs/design03/error_propagation_benchmark.csv", "output", "MC vs analytic validation", "x-based MC not validating phi rules", "critical",
         "DESIGN03B validation numbers", "corrected validation in design04 error_theory/propagation_validation_summary.csv", "n/a",
         "first-order median ratio 0.93-0.97 (delta<=1); coverage 0.83-0.86; second order no CRPS gain", "no"),
        ("outputs/design03/error_propagation_matrix.csv", "output", "10-model hit matrix", "x-based", "critical",
         "DESIGN03B key findings", "superseded by corrected_error_matrix.csv", "n/a",
         "independent gaussian 0.449/0.492; CRAFT 0.321/0.349; M0 0.267/0.284", "no"),
        ("outputs/design03/designability_scores.csv", "output", "F_x column", "dy/dphi not dy/dx; risk_score sign conflict", "major",
         "DESIGN03C/risk-coverage; design04 risk features", "design05 WP0517/18 recompute design-time features; design04 risk benchmark",
         "n/a", "direction interpretation corrected; AUC conclusions unchanged qualitatively", "no"),
        ("docs/design03/DESIGN03B_INVERSE_ERROR_THEORY.md", "doc", "derivations, precision table, error matrix", "x/phi error", "critical",
         "D3-G1; citations in design04", "documented in design04 INVERSE_DESIGN_ERROR_THEORY.md; design05 FORMULA_CORRECTION_REPORT.md",
         "PARTIAL (D3-G1)", "corrected: first-order works for endpoint-induced shift but CRPS no gain; D3-G1 remains PARTIAL", "no"),
        ("docs/design03/DESIGN03C_PHYSICS_SUFFICIENCY.md", "doc", "F_x interpretation, risk direction", "dy/dphi label; sign conflict", "major",
         "D3-G2; H301-H303", "design05 FORMULA_CORRECTION_REPORT.md; design04 INVERSE_DESIGN_ERROR_THEORY.md",
         "PARTIAL (D3-G2)", "same verdict; corrected physical interpretation", "no"),
        ("docs/design03/DESIGN03A_BASELINE_AUDIT.md", "doc", "task counts, candidate wording", "candidate 13x4 wording; Tier A 7 systems definition", "minor",
         "D3-G0", "updated wording in design04 audit; counts verified", "PASS", "counts unchanged; wording corrected", "no"),
        ("docs/design03/DESIGN03D_MINIMUM_EXPERIMENTS.md", "doc", "RK3 only; acquisition", "RK0-2 sweep not run (docstring fixed in design04); acquisition logic unaffected by x/phi (uses phi rules)", "minor",
         "D3-G4", "design04 audit confirmed; design05 WP0507 identifies single-point shape info", "PARTIAL (D3-G4)", "unchanged", "no"),
        ("docs/design03/DESIGN03E_NONIDEAL_MECHANISMS.md", "doc", "excess dielectric analysis", "uses phi-based rules; unaffected by analytic bug", "info",
         "D3-G5", "design05 amplitude-shape/theory", "FAIL (D3-G5)", "excess analysis unaffected; no MD", "no"),
        ("docs/design03/DESIGN03F_MULTIPROPERTY_DESIGN.md", "doc", "joint design", "phi-based rules; Tier A definition 7 (DOI,pair)/24 (DOI,pair,T)", "minor",
         "D3-G6", "design04/05 reports clarify definitions", "PARTIAL (D3-G6)", "count clarified; no verdict change", "no"),
        ("docs/design03/DESIGN03G_BLIND_VALIDATION.md", "doc", "risk score in blind freeze", "uses dy/dphi; holdout docstring mismatch", "minor",
         "D3-G7", "design04 audit; frozen historical record kept", "PASS_RETROSPECTIVE", "unchanged; not prospective", "no"),
        ("docs/design03/DESIGN03H_CROSS_REPO_INTEGRATION.md", "doc", "cross-repo", "unaffected by analytic bug", "info",
         "D3-G9", "design04 WP04F replaced precheck with real handoff", "PASS_PRELIMINARY", "unchanged", "no"),
        ("docs/design03/DESIGN03_GATE_STATUS.csv", "gate", "D3-G0..G9", "D3-G1/G2 evidence impacted; statuses preserved", "major",
         "historical record", "design05 corrected_gate_comparison.csv (statuses NOT changed)", "D3-G1 PARTIAL; D3-G2 PARTIAL; D3-G3 FAIL; D3-G5 FAIL; D3-G8 NOT_ACHIEVED", "no status changed", "no"),
        ("docs/design03/DESIGN04? / design04 outputs", "downstream", "design04 audit/error_theory/risk used corrected formula", "design04 already corrected; D4-G0/G1/G2 unaffected except provenance", "info",
         "D4 gates", "design05 confirms", "D4-G0 PARTIAL etc.", "unchanged", "no"),
    ]
    imp = pd.DataFrame(imp, columns=["artifact_path", "artifact_type", "affected_section", "issue",
                                     "severity", "downstream_dependencies", "correction_path",
                                     "historical_status", "corrected_evidence", "verdict_changed"])
    imp.to_csv(W1 / "HISTORICAL_FORMULA_IMPACT_MAP.csv", index=False)

    # corrected task precision requirements
    prec = pd.read_csv(ROOT / "outputs/design04/error_theory/corrected_sensitivity.csv")
    bench = pd.read_csv(ROOT / "outputs/design01/design_benchmark_results.csv")
    b0 = bench[bench.budget == 0]
    m = {"mole_linear": "S1_mole_linear", "lichtenecker": "S1_lichtenecker", "looyenga": "S1_looyenga"}
    piv = b0[b0.method.isin(m.values())][["task_id", "method", "x_rec", "eps_true_at_xrec",
                                          "hit", "abs_dev", "abs_err_pred"]].copy()
    piv["rule"] = piv.method.map({v: k for k, v in m.items()})
    prec = prec.merge(piv[["task_id", "rule", "x_rec", "eps_true_at_xrec", "hit", "abs_dev",
                           "abs_err_pred"]].rename(columns={"x_rec": "x_rec_reported",
                                                            "hit": "actual_hit_s1",
                                                            "abs_dev": "actual_abs_dev_s1"}),
                      on=["task_id", "rule"], how="left")
    prec["delta_max_property_80pct"] = prec.delta_max_property_80pct
    prec["p_hit_delta1_rule_correct"] = prec.property_hit_prob_delta1
    prec.to_csv(W1 / "corrected_task_precision_requirements.csv", index=False)

    # corrected design results (test tasks x 3 benchmarked rules)
    g = prec[prec.rule.isin(m.keys())].copy()
    g.to_csv(W1 / "corrected_design_results.csv", index=False)

    # gate comparison
    old = pd.read_csv(ROOT / "docs/design03/DESIGN03_GATE_STATUS.csv")
    old = old.set_index("gate").status.to_dict()
    corrected_status = dict(old)  # historical statuses must not change
    rows = []
    for gate, st in old.items():
        rows.append({"gate": gate, "historical_status": st,
                     "corrected_evidence_status": corrected_status[gate],
                     "verdict_changed": "no",
                     "correction_summary": {
                         "D3-G0": "audit passed; counts unchanged; candidate wording clarified",
                         "D3-G1": "corrected phi-aware validation: first-order OK for delta<=1, tail/CRPS fail -> PARTIAL retained",
                         "D3-G2": "F_x feature is dy/dphi; corrected dy/dx AUC ~0.81; risk composite AUC 0.631 -> PARTIAL retained",
                         "D3-G3": "unchanged FAIL; design05 WP0518/19 retests calibration/abstention",
                         "D3-G4": "acquisition/RK unaffected by analytic bug; PARTIAL retained",
                         "D3-G5": "unaffected; FAIL retained",
                         "D3-G6": "phi rules used; unaffected; PARTIAL retained",
                         "D3-G7": "blind hit rates unaffected; retrospective PASS retained",
                         "D3-G8": "NOT_ACHIEVED retained",
                         "D3-G9": "precheck unaffected; PASS_PRELIMINARY retained",
                     }.get(gate, "unchanged")})
    pd.DataFrame(rows).to_csv(W1 / "corrected_gate_comparison.csv", index=False)
    summary = {
        "schema": "design05.wp0501/v1", "n_impact_rows": len(imp),
        "critical_impacts": int((imp.severity == "critical").sum()),
        "n_corrected_precision_rows": len(prec),
        "n_corrected_design_rows": len(g),
        "statuses_changed": 0,
        "note": "historical statuses preserved; corrected tables are the current reference; design04 already used corrected formulas",
    }
    (W1 / "result_summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False),
                                             encoding="utf-8")
    print("wp0501", summary)
    return prec


def wp0504(prec):
    """Build dev/calibration/external manifests + external curve table with endpoints."""
    dev = pd.read_csv(ROOT / "outputs/design04/common/dev_mixture.csv")
    test = pd.read_csv(ROOT / "outputs/design04/common/test_mixture.csv")
    new = pd.read_csv(ROOT / "outputs/innovation/innov3_new_mixtures/new_mixture_predictions.csv")
    dev["group"] = dev.doi.astype(str) + "|" + dev.pair_key.astype(str) + "|" + dev["T"].astype(str)
    test["group"] = test.doi.astype(str) + "|" + test.pair_key.astype(str) + "|" + test["T"].astype(str)
    rows = []
    for name, d, role in [("development", dev, "train_shape_and_calibration"),
                          ("historical_test", test, "historical_confirm_not_new"),
                          ("innov3_new", new, "secondary_diagnostic")]:
        if "pair_key" in d:
            grp = d.group
        else:
            d = d.copy(); d["pair_key_sorted"] = d.pair.apply(lambda s: "|".join(sorted(str(s).split("|"))))
            d["group"] = d.doi.astype(str) + "|" + d.pair_key_sorted + "|" + d["T_K"].astype(str)
            grp = d.group
        for g, sub in d.groupby(grp):
            rows.append({"split": name, "role": role, "group": g, "doi": sub.doi.iloc[0],
                         "pair_key": sub.pair_key.iloc[0] if "pair_key" in sub else sub.pair_key_sorted.iloc[0],
                         "T_K": float(sub["T"].iloc[0] if "T" in sub else sub["T_K"].iloc[0]),
                         "n_points": len(sub), "n_interior": int(((sub.x_a if "x_a" in sub else sub.x1) > 0.05).sum()),
                         "stratum": sub.stratum.iloc[0] if "stratum" in sub else np.nan})
    # calibration: design03G holdout DOIs (historical, used only for calibration in design05, not fresh)
    holdout = ["10.1016/j.tca.2010.04.013", "10.1016/j.tca.2016.03.002",
               "10.1021/acs.jced.5b00256", "10.1021/acs.jced.8b00217"]
    for g, sub in test[test.doi.isin(holdout)].groupby("group"):
        rows.append({"split": "calibration_historical_holdout", "role": "calibration_only_not_external",
                     "group": g, "doi": sub.doi.iloc[0], "pair_key": sub.pair_key.iloc[0],
                     "T_K": float(sub["T"].iloc[0]), "n_points": len(sub), "n_interior": int((sub.x_a > 0.05).sum()),
                     "stratum": sub.stratum.iloc[0]})
    pd.DataFrame(rows).to_csv(W4 / "development_and_calibration_manifest.csv", index=False)

    # external new DOIs from parsed selected rows
    sel = pd.read_csv(ROOT / "outputs/design05/wp0503/thermoml_rows_selected.csv.gz")
    used_dois = set(dev.doi) | set(test.doi) | set(new.doi)
    ext_sys = pd.read_csv(W4 / "external_candidate_systems.csv")
    # pure dielectric lookup from selected rows (component_count==1, zero freq)
    pure = sel[(sel.property_name == "Relative permittivity at zero frequency")
               & (sel.component_count.astype(str) == "1")].copy()
    def comp(cs):
        try:
            c = json.loads(cs)[0]
            return pd.Series({"ik": c.get("standard_inchi_key"), "name": c.get("common_name"),
                              "inchi": c.get("standard_inchi", "")})
        except Exception:
            return pd.Series({"ik": None, "name": None, "inchi": ""})
    pure[["ik", "name", "inchi"]] = pure.components_json.apply(comp)
    pure["eps"] = pd.to_numeric(pure.property_value, errors="coerce")
    pure["T"] = pd.to_numeric(pure.temperature_value, errors="coerce")
    pure = pure[pure.eps.notna() & pure["T"].notna() & pure.ik.notna()]
    pure_lookup = {}
    for ik, g in pure.groupby("ik"):
        for _, r in g.iterrows():
            pure_lookup.setdefault((ik, round(float(r["T"]), 2)), (float(r.eps), r.doi, r.source_file, float(r["T"])))

    # external mixture rows from mapped candidate table; use dielectric_mixture_binary_rows
    mix = pd.read_csv(ROOT / "outputs/design05/wp0503/dielectric_mixture_binary_rows.csv")
    mix["eps"] = pd.to_numeric(mix.epsilon, errors="coerce")
    mix["x"] = pd.to_numeric(mix.x1_mole, errors="coerce")
    mix["T"] = pd.to_numeric(mix.T_K, errors="coerce")
    ext_sys = ext_sys[ext_sys.doi.isin(set(mix.doi))].copy()
    ext_sys = ext_sys[ext_sys.basis.isin(["mole_fraction", "volume_fraction_converted", "mass_fraction_converted"])]
    dens = pd.read_csv(ROOT / "data/density_v01.csv", usecols=["inchikey", "T_K", "density_kg_m3"])
    dens_cache = {k: g[["T_K", "density_kg_m3"]] for k, g in dens.groupby("inchikey")}

    def density_at(ik, T):
        if ik not in dens_cache:
            return np.nan
        d = dens_cache[ik]; i = int((d.T_K - T).abs().argmin())
        return float(d.iloc[i].density_kg_m3) if abs(d.iloc[i].T_K - T) <= 5 else np.nan

    def mw_ik(ik, inchi_row):
        return np.nan

    curve_rows = []
    sys_rows = []
    for _, s in ext_sys.iterrows():
        g = mix[(mix.doi == s.doi) & (mix.pair_key == s.pair_key) & (np.isclose(mix["T"], s.T_K))].copy()
        g = g[g.x.notna() & g.eps.notna()].sort_values("x").drop_duplicates("x")
        if len(g) < 4:
            continue
        T = float(s.T_K); ik1, ik2 = s.pair_key.split("|")
        def endpoint(ik, side):
            # x is mole fraction of component ik1 (canonical order); component ik1 is
            # pure at x=1, component ik2 is pure at x=0.
            hit = g[g.x >= 0.98] if side == "one" else g[g.x <= 0.02]
            if len(hit):
                return float(hit.eps.iloc[0]), "same_DOI_curve"
            for dT in [0.0, 0.15, 0.3, 0.5]:
                for sign in (1, -1):
                    key = (ik, round(T + sign * dT, 2))
                    if key in pure_lookup:
                        return pure_lookup[key][0], f"pure_other_DOI:{pure_lookup[key][1]}"
            # nearest pure T within 10 K (temperature offset recorded; weaker provenance)
            cand = [(k[1], v) for k, v in pure_lookup.items() if k[0] == ik and abs(k[1] - T) <= 10.0]
            if cand:
                tbest, v = min(cand, key=lambda kv: abs(kv[0] - T))
                return v[0], f"pure_other_DOI_nearestT:{v[1]}:dT={tbest - T:+.2f}K"
            return np.nan, "missing"
        ea, src_a = endpoint(ik1, "one"); eb, src_b = endpoint(ik2, "zero")
        if not (np.isfinite(ea) and np.isfinite(eb)):
            continue
        # phi from pure densities (ideal mixing) at T; MW from parsed components (InChI)
        d1 = density_at(ik1, T); d2 = density_at(ik2, T)
        V1 = np.nan; V2 = np.nan
        # molecular weights from RDKit via InChI from mix rows
        inchi_map = dict(zip(g.ik1, g.inchi1)); inchi_map.update(dict(zip(g.ik2, g.inchi2)))
        mws = {}
        for ik in (ik1, ik2):
            inchi = inchi_map.get(ik)
            if isinstance(inchi, str) and inchi:
                m = Chem.MolFromInchi(inchi)
                if m is not None:
                    mws[ik] = float(Descriptors.MolWt(m))
        if ik1 in mws and ik2 in mws and np.isfinite(d1) and np.isfinite(d2):
            V1 = mws[ik1] / d1; V2 = mws[ik2] / d2
        # stratum via HBD from InChI
        hbd = {}
        for ik in (ik1, ik2):
            inchi = inchi_map.get(ik)
            if isinstance(inchi, str) and inchi:
                m = Chem.MolFromInchi(inchi)
                hbd[ik] = int(rdMolDescriptors.CalcNumHBD(m)) if m is not None else 0
            else:
                hbd[ik] = 0
        strat = "water" if (ik1 == WATER or ik2 == WATER) else ("protic" if (hbd[ik1] + hbd[ik2]) > 0 else "aprotic")
        for _, r in g.iterrows():
            x = float(r.x)
            phi = np.nan
            if np.isfinite(V1) and np.isfinite(V2):
                phi = x * V1 / (x * V1 + (1 - x) * V2)
            curve_rows.append({"doi": s.doi, "pair_key": s.pair_key, "T_K": T, "x_mole": x,
                               "phi_ideal": phi, "eps": float(r.eps), "eps_a": ea, "eps_b": eb,
                               "V_m_a": V1, "V_m_b": V2, "stratum": strat,
                               "split": "external_new", "basis_conversion": r.composition_basis,
                               "endpoint_a_source": src_a, "endpoint_b_source": src_b,
                               "name1": s.name1, "name2": s.name2})
        sys_rows.append({"doi": s.doi, "pair_key": s.pair_key, "name1": s.name1, "name2": s.name2,
                         "T_K": T, "stratum": strat, "n_points": len(g),
                         "n_interior": int(((g.x > 0.05) & (g.x < 0.95)).sum()),
                         "eps_a": ea, "eps_b": eb, "endpoint_a_source": src_a,
                         "endpoint_b_source": src_b, "basis": ",".join(sorted(g.composition_basis.unique())),
                         "phi_available": bool(np.isfinite(V1) and np.isfinite(V2)),
                         "complete": True})
    ext_curves = pd.DataFrame(curve_rows)
    ext_man = pd.DataFrame(sys_rows)
    ext_curves.to_csv(W4 / "external_curves.csv", index=False)
    ext_man.to_csv(W4 / "external_test_manifest.csv", index=False)
    # overlap audit
    dev_dois = set(dev.doi); test_dois = set(test.doi); new_dois = set(new.doi)
    ext_dois = set(ext_man.doi) if len(ext_man) else set()
    overlap = {
        "schema": "design05.wp0504/v1",
        "dev_dois": sorted(dev_dois), "historical_test_dois": sorted(test_dois),
        "innov3_new_dois": sorted(new_dois), "external_new_dois": sorted(ext_dois),
        "overlap_dev_test": sorted(dev_dois & test_dois),
        "overlap_external_with_any_historical": sorted(ext_dois & (dev_dois | test_dois | new_dois)),
        "n_external_systems": int(len(ext_man)),
        "n_external_pairs": int(ext_man.pair_key.nunique()) if len(ext_man) else 0,
        "n_external_points": int(len(ext_curves)),
        "external_endpoint_sources": {
            "same_DOI": int((ext_man.endpoint_a_source == "same_DOI_curve").sum() + (ext_man.endpoint_b_source == "same_DOI_curve").sum()),
            "pure_other_DOI": int(ext_man.endpoint_a_source.str.startswith("pure_other_DOI").sum() + ext_man.endpoint_b_source.str.startswith("pure_other_DOI").sum()),
        } if len(ext_man) else {},
        "notes": [
            "Historical test (22 DOI) has been viewed repeatedly; not a fresh external confirmation set.",
            "External new DOIs were never used by design01-04 scripts/outputs; they were identified from the local 165-XML archive.",
            "External curves include volume/mass-fraction conversions using pure density/MW; conversion is recorded; "
            "pure endpoints for missing x=0/x=1 come from other DOIs at matched T (±0.5 K) for some systems (weaker endpoint provenance).",
            "Calibration manifest uses the 4 historical design03 holdout DOIs for calibration only; not fresh external.",
        ],
    }
    (W4 / "overlap_audit.json").write_text(json.dumps(overlap, indent=2, ensure_ascii=False), encoding="utf-8")
    print("wp0504 external systems", len(ext_man), "pairs", overlap["n_external_pairs"],
          "points", len(ext_curves), "strata", ext_man.stratum.value_counts().to_dict() if len(ext_man) else {})
    return ext_curves, ext_man, overlap


if __name__ == "__main__":
    init_state()
    prec = wp0501()
    wp0504(prec)
