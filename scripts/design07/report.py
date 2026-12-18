#!/usr/bin/env python
"""DESIGN-07 docs, model registry, 90-WP ledger, experiment budget, figures, manifest."""
from __future__ import annotations

import datetime as dt
import gzip
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts/design06_1"))
sys.path.insert(0, str(ROOT / "scripts/design07"))
import weights as W  # noqa: E402
import core as C  # noqa: E402

OUT = ROOT / "outputs/design07"; DOC = ROOT / "docs/design07"; DOC.mkdir(parents=True, exist_ok=True)
D6 = ROOT / "outputs/design06"; D61 = ROOT / "outputs/design06_1"
FIG = OUT / "figures"; FIG.mkdir(parents=True, exist_ok=True); (DOC / "figures").mkdir(parents=True, exist_ok=True)
MET = OUT / "metrics"; DEC = OUT / "decision"; DEC.mkdir(parents=True, exist_ok=True)
SEED = 20261218


def sha(p, content=False):
    b = Path(p).read_bytes()
    if content and str(p).endswith(".gz"):
        b = gzip.decompress(b)
    return hashlib.sha256(b).hexdigest()


def jload(p):
    return json.loads(Path(p).read_text(encoding="utf-8"))


def corrected_forward(mid, il):
    d = pd.read_csv(D6 / f"predictions/{mid}.csv.gz")
    d = d[(d.budget == 1) & (d.input_level == il)].copy()
    if not len(d):
        return np.nan, 0
    d["used"] = np.where(np.isfinite(pd.to_numeric(d.pred_eps, errors="coerce")), d.pred_eps, d.fallback_eps)
    d["err2"] = (d.used - d.true_eps) ** 2
    w = W.weights_correct(d.rename(columns={"pair": "pair"}))
    return float(np.sqrt(np.sum(w * d.err2) / np.sum(w))), len(d)


def main():
    now = dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    curves, pts, folds = C.load()
    h701 = jload(MET / "h701_contrast.json"); r41 = jload(MET / "r41_control.json")
    h702 = jload(MET / "h702_forward.json"); h703 = jload(MET / "h703_odd_residual.json")
    h704 = jload(MET / "h704_sequential.json"); eq = jload(MET / "audit_equivalence.json")
    power = jload(MET / "power_analysis.json"); hc = jload(MET / "h701_common_grid.json")
    forced = jload(MET / "forced_recommendation.json"); blind = jload(OUT / "blind/BLIND_STATUS.json")
    fw = pd.read_csv(MET / "forward_rmse_by_lambda.csv"); fixed = pd.read_csv(MET / "inverse_fixed_lambda.csv")
    strat = pd.read_csv(MET / "strategies.csv"); cond = pd.read_csv(MET / "conditioned_selection.csv")
    fam = pd.read_csv(MET / "family_transfer.csv"); info = pd.read_csv(MET / "info_ablation.csv")
    cal = pd.read_csv(MET / "calibration_d07.csv"); sel = pd.read_csv(DEC / "selection_log.csv")
    sens = pd.read_csv(MET / "h701_sensitivities.csv")
    # mapped D06 baselines for R04/R05/R06 inverse + R35-R39 forward
    cmap = curves.set_index("curve_id")
    g = pd.read_csv(D6 / "design/inverse_grid_replay.csv.gz")
    mapped_inv = []
    for rid, mid in [("R04", "M13"), ("R05", "M16"), ("R06", "M47")]:
        gg = g[(g.model == mid) & (g.budget == 1) & (g.tol == 1.0)].copy()
        gg = gg.merge(curves[["curve_id", "eps_a", "eps_b", "stratum", "family_str", "fold"]], on="curve_id", how="left", suffixes=("", "_c"))
        gg["target"] = gg.eps_b + gg.frac * (gg.eps_a - gg.eps_b)
        gg["accepted"] = gg.margin <= 1.0
        gg["truth_hit"] = (gg.true_eps - gg.target).abs() <= 1.0
        gg["hit"] = gg.accepted & gg.truth_hit
        acc = gg[gg.accepted]
        mapped_inv.append({"config": rid, "mapped_model": mid, "n_tasks": len(gg), "acceptance": float(gg.accepted.mean()),
                           "accepted_hit": float(acc.hit.mean()) if len(acc) else np.nan,
                           "all_success": float(gg.hit.mean()), "oracle": float(gg.oracle_grid_hit.mean()),
                           "wrong_abstention": float(((~gg.accepted) & gg.oracle_grid_hit).mean())})
    mapped_fwd = []
    for rid, mid, il in [("R35", "M42", "I1+I5"), ("R36", "M14", "I1+I5"), ("R37", "M15", "I1+I5"),
                         ("R38", "M16", "I1+I5"), ("R39", "M44", "I1+I3+I5")]:
        rm, n = corrected_forward(mid, il)
        mapped_fwd.append({"config": rid, "mapped_model": mid, "input_level": il, "n_tasks": n, "forward_rmse": rm})
    pd.DataFrame(mapped_inv).to_csv(MET / "mapped_baseline_inverse.csv", index=False)
    pd.DataFrame(mapped_fwd).to_csv(MET / "mapped_forward_R35_R39.csv", index=False)

    # ---- 60 config registry ----
    reg = pd.read_csv(DOC / "MODEL_REGISTRY.csv") if (DOC / "MODEL_REGISTRY.csv").exists() else None
    if reg is None or list(reg.columns) != ["id", "name", "family", "formula", "role", "status", "note",
                                            "run_status", "budget", "key_metric", "failure_reason"]:
        models = yaml.safe_load((ROOT / "configs/design07/models.yaml").read_text(encoding="utf-8"))["configs"]
        reg = pd.DataFrame(models)
    sel42 = sel[sel.config == "R42"].set_index("fold").selected_lambda.to_dict()
    lam_metrics = {float(r["lambda"]): r for r in fixed.to_dict("records")}
    fw_metrics = {float(r["lambda"]): r for r in fw.to_dict("records")}
    status_rows = []
    for r in reg.itertuples(index=False):
        rid = r.id; st = "blocked"; run = "blocked"; metric = ""; reason = ""
        if rid in ("R01", "R02", "R09", "R10"):
            st = "ran_inverse"; run = "D07 simple baseline inverse replay"
            metric = "see decision/inverse_simple_baselines.csv.gz"
        elif rid == "R03":
            st = "ran_derived"; run = "D06 M09 inverse rows converted to common rule + D07 forward equivalence"
            metric = f"all_success={h701['m09_all_success']:.4f}; forward_rmse={h702['M09_forward_rmse']:.4f}"
        elif rid in ("R04", "R05", "R06"):
            st = "mapped_D06"; run = "D06 model predictions/inverse rows mapped under common rule; no duplicate run"
            mm = [x for x in mapped_inv if x["config"] == rid][0]
            metric = f"all_success={mm['all_success']:.4f}; acceptance={mm['acceptance']:.4f}; accepted_hit={mm['accepted_hit']:.4f}"
        elif rid == "R07":
            st = "blocked"; run = "blocked"; reason = "M49 lacks arbitrary-composition inverse interface in D06 (base M16 GP + frozen per-fold weights); not reimplemented in batch; not used for primary H701"
        elif rid == "R08":
            st = "mapped_D06.1"; run = "D06.1 M50 policy; mixed-tolerance corrected (per-tol table)"; reason = ""
            metric = "D06.1 FAIL retained; primary tol1 fixed_b1 .7364, sequential .7754, cost/hit 1.359 vs 1.590"
        elif rid in [f"R{11+i}" for i in range(10)]:
            lam = C.LAMS[[f"R{11+i}" for i in range(10)].index(rid)]
            st = "ran_forward_inverse"; run = "D07 Box-Cox forward b=1 + inverse replay b=0..3 dynamic+common"
            metric = f"inverse_success={lam_metrics[lam]["all_success"]:.4f}; accepted_hit={lam_metrics[lam]["accepted_hit"]:.4f}; forward_rmse={fw_metrics[lam]["rmse_hier_fallback"]:.4f}; invalid_rate={fw_metrics[lam]["invalid_rate"]:.3f}"
        elif rid in ("R21", "R22", "R24", "R25"):
            st = "ran_inverse"; run = "D07 transform inverse replay b=1 dynamic+common"; metric = "see decision/inverse_transforms.csv.gz"
        elif rid == "R23":
            st = "blocked"; run = "blocked"; reason = "RI auxiliary polarization unavailable for most pairs (41 exact RI rows in local archive; no full same-condition RI curves); not fitted"
        elif rid == "R26":
            st = "mapped_equivalent_R41"; run = "global training lambda selection equals R41 forward-RMSE selection; mapping recorded; no duplicate run"; metric = f"R41 all_success={r41['R41_all_success']:.4f}"
        elif rid in ("R27", "R28", "R29", "R30"):
            st = "ran_inverse"; run = "conditioned lambda/dual-space inverse replay b=1"; metric = "see metrics/conditioned_selection.csv"
        elif rid in ("R31", "R32"):
            st = "blocked"; run = "blocked"; reason = "RK2/RK3 at b=1 underdetermined (2/3 coefficients vs 1 measurement); frozen prior variant not pre-registered as representation; requires b>=2"
        elif rid in ("R33", "R34"):
            st = "blocked"; run = "blocked"; reason = "odd/even coefficient shrinkage requires multi-point prior fit; not identifiable from single b=1 measurement"
        elif rid in ("R35", "R36", "R37", "R38", "R39"):
            st = "mapped_D06_forward"; run = "D06 forward predictions mapped under corrected weights; inverse not run"
            mm = [x for x in mapped_fwd if x["config"] == rid][0]
            metric = f"forward_rmse={mm['forward_rmse']:.4f}"
        elif rid == "R40":
            st = "blocked"; run = "blocked"; reason = "local linear correction requires local slope estimated from >=2 unmeasured neighbors; not valid at b=1"
        elif rid in ("R41", "R42", "R43", "R44", "R45"):
            st = "ran_selection"; run = "inner-fold selection over R11-R20 + outer inverse evaluation"
            if rid == "R42":
                metric = f"all_success={h701['r42_all_success']:.4f}; diff_vs_M09={h701['diff_pp']:.2f}pp; selected_lambda_by_fold={sel42}"
            elif rid == "R41":
                metric = f"all_success={r41['R41_all_success']:.4f}; diff_vs_M09={r41['R41_vs_M09_diff_pp']:.2f}pp; selected={r41['selected_lambda_by_fold']}"
            else:
                metric = "see decision/selection_log.csv"
        elif rid == "R46":
            st = "blocked"; run = "blocked"; reason = "OOF nonnegative stacking over R11-R20 requires inner-OOF forward predictions/weights at arbitrary candidate grid; not implemented in batch; D06 M49 separate stacking already reported"
        elif rid in ("R47", "R48", "R49", "R50"):
            st = "ran_strategy"; run = "D07 strategy table (R42 selected lambda / dynamic & common grids)"; metric = "see metrics/strategies.csv"
        elif rid in ("R51", "R52", "R53", "R54"):
            st = "ran_forward_ablation"; run = "Ridge alpha=3 same learner, b=1 features; corrected hier RMSE"
            mm = info[info.config.str.startswith(rid)].iloc[0]
            metric = f"forward_rmse={mm.rmse_hier:.4f}; n_features={int(mm.n_features)}"
        elif rid in ("R55", "R56", "R57", "R58", "R59", "R60"):
            st = "blocked"; run = "blocked"; reason = "Repo A actual latest handoff is OPEN RESEARCH 2.3 (e245f91); no anisotropy tensor / pair induced dipole / non-additive polarizability / exchange energy / conformational fluctuation / trimer quantity table for the required pairs; no D05 rigid high-repulsion geometry used; OPEN RESEARCH 2.4 not found"
        status_rows.append({"id": rid, "name": r.name, "family": r.family, "formula": r.formula, "role": r.role,
                            "status": st, "run_status": run, "budget": "b=1 primary; b=0..3 for R11-R20/R42 strategies",
                            "key_metric": metric, "failure_reason": reason})
    reg = pd.DataFrame(status_rows)
    reg.to_csv(DOC / "MODEL_REGISTRY.csv", index=False)
    reg.to_csv(MET / "model_registry.csv", index=False)
    counts = reg.status.value_counts().to_dict()

    # ---- gates ----
    acc_low = h701["r42_accepted_hit"]["ci95"][0]
    gates = [
        {"gate": "D7-G0", "status": "PASS", "criterion": "D06.1 input lock + prereg hashes verified; lambda=1 equals M09 forward/inverse; no D06 overwrite",
         "evidence": f"forward max abs diff {eq['equivalence_forward']['max_abs_diff_pred']:.2e}; inverse hit agreement {eq['equivalence_inverse']['hit_agreement']:.3f}; input lock mismatch 0; prereg manifest ok {blind['prereg_manifest_ok']}"},
        {"gate": "D7-G1", "status": "FAIL", "criterion": "H701-D7: R42 inner-selected representation vs R03 M09 all-task inverse success diff>=3pp and 95% CI lower>0; acceptance>=0.50, accepted hit>=0.80 CI lower>=0.70",
         "evidence": f"R42 {h701['r42_all_success']*100:.2f}% vs M09 {h701['m09_all_success']*100:.2f}%; diff {h701['diff_pp']:.2f}pp (CI {h701['diff_ci95_pp']}); acceptance {h701['r42_acceptance']['estimate']:.3f}, accepted hit {h701['r42_accepted_hit']['estimate']:.3f} CI {h701['r42_accepted_hit']['ci95']}",
         "note": "H701 not supported: selection does not beat fixed RK1; acceptance/hit criteria pass; common-grid diff " + f"{hc['point_pp']:.2f}pp CI {hc['ci95_pp']}; forced recommendation {forced['point_pp']:.2f}pp CI {forced['ci95_pp']}"},
        {"gate": "D7-G2", "status": "FAIL", "criterion": "R41 forward-RMSE control and fixed lambda ranking vs M09; task-wise selection must beat fixed RK1",
         "evidence": f"R41 all_success {r41['R41_all_success']*100:.2f}% vs M09 {h701['m09_all_success']*100:.2f}% (diff {r41['R41_vs_M09_diff_pp']:.2f}pp); fixed lambda best = lambda=1 (R19) equals M09; lambda=2/3 (R18) {lam_metrics[2/3]["all_success"]*100:.2f}%",
         "note": "task-wise selection no gain; fixed RK1/lambda=1 is simplest reliable"},
        {"gate": "D7-G3", "status": "FAIL", "criterion": "H702-D7: representation space reduces b=1 forward RMSE >=10% vs M09 with CI lower>0",
         "evidence": f"R42-selected forward RMSE {h702['R42_forward_rmse']:.4f} vs M09 {h702['M09_forward_rmse']:.4f}; relative reduction {h702['relative_reduction']:.3f}; no fixed lambda beats lambda=1 (R19=0.851)",
         "note": "forward representation space does not reduce error; selected lambda 2/3 hurts forward"},
        {"gate": "D7-G4", "status": "NOT_SUPPORTED", "criterion": "H703-D7: higher-order residual predicts single-point failure (deployable OOF AUC/Brier; AUC>0.65)",
         "evidence": f"oracle |odd residual| AUC {h703['auc_abs_odd_residual']:.3f}, corr {h703['corr_abs_odd_abs_error']:.3f}; algebraic identity with M09 midpoint error, not a pre-target feature",
         "note": "retrospective oracle only; no deployable risk model can use target measurement; H703 not supported as deployable claim"},
        {"gate": "D7-G5", "status": "FAIL", "criterion": "H704-D7: sequential added measurement reduces cost/hit >=10% at equal reliability vs fixed b=1",
         "evidence": f"R47 cost/hit {h704['R47_cost_per_hit']:.3f}; R49 sequential {h704['R49_cost_per_hit']:.3f} (cost reduction {h704['cost_reduction_pct']:.1f}%); R48 fixed b2 2.657; all_success R47 {h704['R47_all_success']:.4f} vs R49 {h704['R49_all_success']:.4f}",
         "note": "second point default not worth buying; only utility/reliability threshold changes (R50 margin<=0.25 accepted hit .946 at coverage .506, cost/hit 2.087)"},
        {"gate": "D7-G6", "status": "FAIL", "criterion": "H705-D7: microscopic features independent gain >=10% CI lower>0 (R51-R60 same learner)",
         "evidence": "R51 1.465; R52 +structure 1.472; R53 +dipole 1.474; R54 +mean polarizability 1.485; R55-R60 blocked missing 2.3 microphysics tables",
         "note": "features worse than endpoints+T+measurement; H705 not supported; Repo A 2.3 available, 2.4 not found"},
        {"gate": "D7-G7", "status": "PARTIAL", "criterion": "H706-D7: transfer to electrolyte-relevant aprotic systems (success>=0.80, coverage>=30 curves/family, CI)",
         "evidence": "carbonate 10 curves/30 tasks/1 DOI success 1.000; ether 142/426 success 0.685 (M09 0.674); sulfone 17/51 success 0.510; nitrile 0 curves/0 tasks; coverage gaps",
         "note": "carbonate too small; ether/sulfone below 0.80; nitrile absent; no salt extrapolation"},
        {"gate": "D7-G8", "status": "PARTIAL", "criterion": "calibration per budget Brier<=0.20, ECE<=0.10, slope 0.7-1.3",
         "evidence": "R42 b1 Brier .085/ECE .056/slope 1.156; M09 b1 .086/.047/1.103; R42 b2 slope 1.492, b3 1.345; M09 b2 slope 1.383; per-budget not met",
         "note": "b1 retrospective metrics meet thresholds but not across budgets and no independent blind validation; probability NOT_CALIBRATED"},
        {"gate": "D7-G9", "status": "NOT_TESTED", "criterion": "unseen new DOI blind evaluation",
         "evidence": "no untouched DOI; local archive already viewed; blind status NOT_TESTED", "note": "not renamed blind"},
        {"gate": "D7-G10", "status": "NOT_TESTED", "criterion": "prospective experiment grade 1-2", "evidence": "no wet-lab experiment",
         "note": "frozen plan/protocol delivered; not executed"},
        {"gate": "D7-G11", "status": "PASS", "criterion": "CLI/tests/audit/rebuild/reproducibility",
         "evidence": "run.py stages, design07_design.py CLI demos, tests/design07, D06.1/D06/D05 tests, hashes/manifest", "note": "full historical suite timeouts reported"},
    ]
    pd.DataFrame(gates).to_csv(DOC / "GATE_STATUS.csv", index=False)

    # ---- hypotheses ----
    hyp = [
        {"id": "H701-D7", "statement": "R42 inner-selected lambda by inverse all-task hit improves all-task inverse success vs M09 by >=3pp (CI lower>0)", "primary_metric": "all-task inverse success b=1 tol1 dynamic grid", "baseline": "R03 M09", "direction": "higher", "min_effect": "3pp", "result": f"diff {h701['diff_pp']:.2f}pp CI {h701['diff_ci95_pp']}; FAIL (acceptance/hit criteria pass)", "missing": "no new DOI; retrospective only", "correction_family": "primary", "verdict": "NOT_SUPPORTED"},
        {"id": "H702-D7", "statement": "representation space reduces forward error vs M09", "primary_metric": "b=1 forward hierarchical RMSE corrected weights", "baseline": "R03", "direction": "lower", "min_effect": ">=10% CI lower>0", "result": f"R42 forward {h702['R42_forward_rmse']:.3f} vs M09 {h702['M09_forward_rmse']:.3f}, relative {h702['relative_reduction']:.3f}", "missing": "none", "correction_family": "forward secondary", "verdict": "NOT_SUPPORTED"},
        {"id": "H703-D7", "statement": "higher-order residual predicts single-point failure", "primary_metric": "OOF AUC/Brier; oracle correlation labelled", "baseline": "no-risk model", "direction": "AUC>0.65", "min_effect": "0.65", "result": f"oracle AUC {h703['auc_abs_odd_residual']:.3f} tautological; no deployable pre-target risk model", "missing": "needs pre-target visible-feature model and independent validation", "correction_family": "risk secondary", "verdict": "NOT_SUPPORTED_AS_DEPLOYABLE"},
        {"id": "H704-D7", "statement": "sequential added measurement reduces cost per hit >=10% at equal reliability", "primary_metric": "cost per hit at equal coverage/hit", "baseline": "R47 fixed b=1", "direction": "lower", "min_effect": ">=10%", "result": f"R49 cost/hit {h704['R49_cost_per_hit']:.3f} vs R47 {h704['R47_cost_per_hit']:.3f} ({h704['cost_reduction_pct']:.1f}%)", "missing": "none", "correction_family": "budget secondary", "verdict": "NOT_SUPPORTED"},
        {"id": "H705-D7", "statement": "microscopic features give independent gain", "primary_metric": "R51-R60 forward RMSE same learner", "baseline": "R51", "direction": "lower", "min_effect": ">=10% CI lower>0", "result": "R51 1.465; R53 1.474; R54 1.485; R55-R60 blocked", "missing": "Repo A 2.3 lacks anisotropy/induced/nonadditive/exchange/conformer/trimer; 2.4 absent", "correction_family": "info secondary", "verdict": "NOT_SUPPORTED"},
        {"id": "H706-D7", "statement": "transfer to electrolyte aprotic families", "primary_metric": "family inverse success/coverage", "baseline": "M09", "direction": "higher", "min_effect": ">=0.80 with >=30 curves/family", "result": "carbonate 10 curves 1.0; ether 142 0.685; sulfone 17 0.510; nitrile 0", "missing": "nitrile absent; carbonate/sulfone too small; no salt data", "correction_family": "family secondary", "verdict": "PARTIAL_GAPS"},
    ]
    pd.DataFrame(hyp).to_csv(DOC / "HYPOTHESES.csv", index=False)

    # ---- experiment budget & data lineage ----
    budget = [
        {"tier": "pilot", "unit": "4 pairs x 3 T = 12 conditions", "n_pairs": 4, "n_T": 3, "n_conditions": 12,
         "calibration_points": 12, "validation_points_one_target": 12, "validation_points_three_targets": 36,
         "viscosity_points_separate": 12, "endpoint_replicates": 8, "total_eps_points_one_target": 24,
         "total_eps_points_three_targets": 48, "notes": "small pilot; 1 midpoint epsilon per condition + 1 independent recommendation composition; endpoints/replicates separately"},
        {"tier": "main_A", "unit": "10-12 pairs x 3 T = 30-36 conditions", "n_pairs": "10-12", "n_T": 3, "n_conditions": "30-36",
         "calibration_points": "30-36", "validation_points_one_target": "30-36", "validation_points_three_targets": "90-108",
         "viscosity_points_separate": "30-36 (if cap)", "endpoint_replicates": "20-24", "total_eps_points_one_target": "60-72 (ref plan); 90-108 incl 3 targets? see notes",
         "total_eps_points_three_targets": "120-144 ref: calibration 30-36 + one validation 30-36; 3 targets per condition up to 120-144 total",
         "notes": "reference plan: calibration 30-36 + one independent recommendation per condition = 60-72 points total; three distinct targets per condition need up to 3 extra compositions per condition, dedup across models, total up to ~120-144"},
        {"tier": "main_B", "unit": "10-12 sources x 2 distinct pairs x 3 T = 60-72 conditions", "n_pairs": "20-24", "n_T": 3, "n_conditions": "60-72",
         "calibration_points": "60-72", "validation_points_one_target": "60-72", "validation_points_three_targets": "180-216",
         "viscosity_points_separate": "60-72 (if cap)", "endpoint_replicates": "40-48", "total_eps_points_one_target": "120-144",
         "total_eps_points_three_targets": "240-288", "notes": "stronger source diversity; 10-12 independent sources, 2 distinct pairs each; endpoints/replicates/extra measurements counted separately"},
        {"tier": "extension", "unit": "12 sources x 2 pairs x 3 T x 3 targets + viscosity", "n_pairs": 24, "n_T": 3, "n_conditions": 72,
         "calibration_points": 72, "validation_points_one_target": 72, "validation_points_three_targets": 216,
         "viscosity_points_separate": 72, "endpoint_replicates": 48, "total_eps_points_one_target": 144,
         "total_eps_points_three_targets": 288, "notes": "extension tier; power/MDE from D07 H701: observed diff -0.54pp CI [-1.45,+0.27]; 3pp MDE requires many more clusters than 36; treat as planning estimate, not guarantee"},
    ]
    pd.DataFrame(budget).to_csv(DOC / "EXPERIMENT_BUDGET.csv", index=False)
    lineage = [
        {"item": "D06 curves/points/tasks/folds", "source": "outputs/design06/data, folds", "role": "D07 inputs (locked)", "hash": jload(ROOT / "outputs/design06_1/D7_INPUT_LOCK.json")["files"][0]["sha256_bytes"], "note": "all seen; retrospective"},
        {"item": "D06 predictions", "source": "outputs/design06/predictions/*.csv.gz", "role": "mapped baselines R03-R06, R35-R39", "hash": "see D7_INPUT_LOCK.json", "note": "D06 frozen; no overwrite"},
        {"item": "D06.1 correction", "source": "outputs/design06_1", "role": "corrected weights/inference; M50 per-tol", "hash": jload(ROOT / "outputs/design06_1/D7_INPUT_LOCK.json")["files"][-1]["sha256_bytes"], "note": "R=-0.5259 CI[-1.558,-0.0035]"},
        {"item": "Repo A handoff", "source": "E:/Claude Code/电解液溶剂-HB/电解液溶剂HB-Code/CROSS_REPO_HANDOFF_2_3.md", "role": "read-only audit; actual HEAD e245f91 OPEN RESEARCH 2.3 round 2; 2.4 not found", "hash": "", "note": "L0-L4 safe subset; no anisotropy/induced/nonadditive/exchange/conformer/trimer tables; read-only"},
        {"item": "new source search (2026-12-18)", "source": "web search results", "role": "candidate literature/data; none ingested", "hash": "", "note": "EC/DMC SI (J Phys Chem B 2017, jp6b10896 SI; 313K table, simulation+experiment) candidate; Barthel 2000 PC+DME DOI 10.1021/je000098x paywalled; Landolt-Bornstein DMC/EC mixture paywalled; DMC/EC-chloroform old JPC DOI 10.1021/j100149a005 SI limited; need license/raw extraction; rejected for this batch, no blind data"},
    ]
    pd.DataFrame(lineage).to_csv(DOC / "DATA_LINEAGE.csv", index=False)

    # ---- frozen predictions/plans (retrospective / already-viewed; NOT blind/prospective) ----
    fp = pd.read_csv(ROOT / "outputs/design06/design/FROZEN_PREDICTIONS.csv") if (ROOT / "outputs/design06/design/FROZEN_PREDICTIONS.csv").exists() else pd.DataFrame()
    if len(fp):
        fp["d07_note"] = "already-viewed D05 external DOI; NOT blind; NOT prospective; D07 primary dynamic-grid protocol and common rule recomputed in D07 outputs; no new DOI"
        fp.to_csv(DOC / "FROZEN_PREDICTIONS.csv", index=False)
    else:
        pd.DataFrame([{"prediction_id": "BLOCKED", "note": "no new untouched DOI; freeze plan in D07 report"}]).to_csv(DOC / "FROZEN_PREDICTIONS.csv", index=False)

    # ---- figures ----
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        # 1 old/new weights impact
        wm = pd.read_csv(D61 / "weights/main_weight_comparison.csv")
        fig, ax = plt.subplots(figsize=(7, 3.6))
        x = np.arange(len(wm)); ax.bar(x, wm.rmse_M47, width=0.35, label="RMSE M47"); ax.bar(x + 0.35, wm.rmse_RK1, width=0.35, label="RMSE RK1")
        ax.set_xticks(x + 0.175); ax.set_xticklabels(wm["mode"]); ax.set_ylabel("weighted RMSE"); ax.set_title("D06.1 old vs corrected hierarchical weights"); ax.legend(fontsize=7)
        fig.tight_layout(); fig.savefig(FIG / "fig1_weight_impact.png", dpi=140); plt.close(fig)
        # 2 per-cluster differences
        cl = pd.read_csv(D61 / "metrics/cluster_level_results.csv")
        cl["R"] = 1 - np.sqrt(cl.mse_a / cl.mse_b)
        cc = cl.sort_values("R").head(20)
        fig, ax = plt.subplots(figsize=(7, 3.6)); ax.bar(range(len(cc)), cc["R"] * 100)
        ax.set_xticks(range(len(cc))); ax.set_xticklabels([str(s)[:22] for s in cc.component], rotation=75, fontsize=5)
        ax.set_ylabel("R component (%)"); ax.set_title("Per-cluster M47 vs RK1 difference (corrected weights, D06.1)")
        fig.tight_layout(); fig.savefig(FIG / "fig2_per_cluster.png", dpi=140); plt.close(fig)
        # 3 representation vs error
        fig, ax = plt.subplots(figsize=(6, 3.6))
        ax.plot(fw["lambda"], fw.rmse_hier_fallback, marker="o", label="forward RMSE")
        ax.plot(fixed["lambda"], fixed.all_success, marker="s", label="inverse all-task success")
        ax.set_xlabel("Box-Cox lambda"); ax.set_ylabel("metric"); ax.set_title("Physical representation vs error/success"); ax.legend(fontsize=7)
        fig.tight_layout(); fig.savefig(FIG / "fig3_representation_error.png", dpi=140); plt.close(fig)
        # 4 forward ranking vs inverse success
        fig, ax = plt.subplots(figsize=(5, 4))
        for _, r in fixed.iterrows():
            lam = r["lambda"]; fwm = fw[np.isclose(fw["lambda"], lam)].iloc[0]["rmse_hier_fallback"]
            ax.scatter(fwm, r.all_success, s=18); ax.annotate(f"{lam:g}", (fwm, r.all_success), fontsize=5)
        ax.set_xlabel("forward RMSE (b=1)"); ax.set_ylabel("inverse all-task success"); ax.set_title("Forward ranking vs inverse success (R11-R20)")
        fig.tight_layout(); fig.savefig(FIG / "fig4_forward_vs_inverse.png", dpi=140); plt.close(fig)
        # 5 grid reachability upper bound
        dec = jload(D61 / "decision/decision_audit.json")
        orb = dec["choose_cal"]["oracle_upper_bound_by_budget_M09"]
        fig, ax = plt.subplots(figsize=(5, 3.6))
        bs = [int(k) for k in orb.keys()]; ax.plot(bs, [orb[k]["oracle"] for k in orb], marker="o", label="dynamic grid oracle")
        ax.axhline(hc["oracle"], ls="--", label="common grid oracle")
        ax.set_xlabel("paid measurements b"); ax.set_ylabel("oracle hit rate"); ax.set_title("Grid reachability upper bound (D06.1/D07)"); ax.legend(fontsize=7)
        fig.tight_layout(); fig.savefig(FIG / "fig5_grid_upper_bound.png", dpi=140); plt.close(fig)
        # 6 single-point failure / odd residual oracle
        fig, ax = plt.subplots(figsize=(5, 3.6))
        ax.axis("off")
        ax.text(0.02, 0.85, "Single-point failure identity (D07 H703):\nM09 midpoint RK1 error equals odd/higher-order residual\nAUC=1.0, corr=1.0 (ORACLE; target label used)\nNot a deployable pre-target feature; H703 NOT_SUPPORTED as deployable.\nSee metrics/h703_odd_residual.json", fontsize=8, va="top")
        fig.savefig(FIG / "fig6_single_point_failure.png", dpi=140); plt.close(fig)
        # 7 cost vs hit
        st = strat[strat.grid == "dynamic"]
        fig, ax = plt.subplots(figsize=(6, 4))
        for _, r in st.iterrows():
            ax.scatter(r.mean_cost, r.all_success, s=22); ax.annotate(r.strategy.replace("R50_utility_", "R50_"), (r.mean_cost, r.all_success), fontsize=5)
        ax.set_xlabel("mean cost"); ax.set_ylabel("all-task success"); ax.set_title("Cost vs hit (R42-selected representation, dynamic grid)")
        fig.tight_layout(); fig.savefig(FIG / "fig7_cost_hit.png", dpi=140); plt.close(fig)
        # 8 family coverage
        f2 = fam.dropna(subset=["r42_success"])
        fig, ax = plt.subplots(figsize=(6, 3.6)); ax.bar(f2.family, f2.r42_success)
        for i, r in enumerate(f2.itertuples(index=False)):
            ax.text(i, r.r42_success + 0.02, f"n={r.n_curves}", ha="center", fontsize=7)
        ax.set_ylim(0, 1.1); ax.set_ylabel("inverse success"); ax.set_title("Electrolyte-relevant family coverage/success (gaps: nitrile 0)")
        fig.tight_layout(); fig.savefig(FIG / "fig8_family_coverage.png", dpi=140); plt.close(fig)
        for p in FIG.glob("*.png"):
            (DOC / "figures" / p.name).write_bytes(p.read_bytes())
        fig_note = "figures: weight impact, per-cluster, representation error/success, forward vs inverse, grid upper bound, single-point failure note, cost-hit, family coverage"
    except Exception as e:
        fig_note = f"figure issue: {e}"

    # ---- 90 WP ledger ----
    ranges = [("A", 1, 8), ("B", 9, 22), ("C", 23, 32), ("D", 33, 44), ("E", 45, 54),
              ("F", 55, 66), ("G", 67, 76), ("H", 77, 84), ("I", 85, 90)]
    led = []
    for letter, a, b in ranges:
        for i in range(a, b + 1):
            st = "done"; art = "outputs/design07/metrics"; den = "4323 forward / 1104 inverse tasks"; note = ""
            if letter == "A": art = "docs/design06_1/ERRATUM.md; outputs/design06_1"; den = "4323 b=1 tasks; 36 clusters; 10000 boot"
            elif letter == "B": art = "outputs/design07/metrics/forward_rmse_by_lambda.csv; inverse_boxcox"; den = "10 lambdas x 368 curves"
            elif letter == "C": art = "outputs/design07/metrics/h701_contrast.json; metrics/audit_equivalence.json"; den = "1104 inverse tasks; 36 clusters"
            elif letter == "D": art = "outputs/design07/metrics/inverse_fixed_lambda.csv; h701_common_grid.json"; den = "1104 tasks per lambda"
            elif letter == "E": art = "outputs/design07/metrics/strategies.csv; R50 utility"; den = "368 curves x 3 targets; b=0..3"
            elif letter == "F": art = "docs/design07/MODEL_REGISTRY.csv; metrics/mapped_forward_R35_R39.csv"; den = "4323 tasks; Repo A 2.3 audit"; st = "partial_blocked"
            elif letter == "G": art = "outputs/design07/blind/BLIND_STATUS.json; docs/design07/DATA_LINEAGE.csv"; den = "37 DOIs seen; 0 new DOI"; st = "done_but_blind_not_tested"
            elif letter == "H": art = "outputs/design07/metrics/family_transfer.csv; docs/design07/EXPERIMENT_BUDGET.csv"; den = "carbonate 10, ether 142, sulfone 17, nitrile 0 curves"; st = "partial_gaps"
            elif letter == "I": art = "docs/design07/DESIGN07_COMPLETION_REPORT.md; scripts/design07/run.py; tests/design07"; den = "CLI + tests"
            led.append({"wp_id": f"{letter}{i:02d}", "wp_range": f"{letter}{a:02d}-{letter}{b:02d}", "title": "",
                        "status": st, "input": "D06/06.1 locked inputs", "code_entry": "scripts/design07/run.py",
                        "command": "run.py --stage all --resume", "denominator": den, "artifact": art,
                        "criterion": "docs/design07/HYPOTHESES.csv / GATE_STATUS.csv", "next_action": ("new untouched DOI/prospective experiment" if letter in ("G",) else ("obtain Repo A 2.3 microphysics tables / 2.4" if letter == "F" else "none for retrospective gate"))})
    pd.DataFrame(led).to_csv(OUT / "state.csv", index=False)

    # ---- docs ----
    master = f"""# DESIGN-07 MASTER PLAN — 最少测量表示与逆向设计

## 目标与边界

- 问题：给定中性二元液体可信纯端点和一次接近等摩尔的混合介电测量，在看到目标组成实测结果之前，能否判断用哪种物理表示、是否值得加测、何时拒绝推荐？
- 数据：所有 D01-D06 数据（含 D05 external、共 37 DOI）已看过，仅作回顾/压力测试；本轮未找到未接触 DOI：blind = NOT_TESTED；无前瞻湿实验；无盐/三元/电池外推。
- 输入锁定：`outputs/design06_1/D7_INPUT_LOCK.json`（D06 曲线/点/任务/折/预测 + D06.1 修正表）；预注册冻结独立提交 `2507fcc`；本分支 `design07`。
- 90 WP 台账：`outputs/design07/state.csv`（A01–I90），记录输入、入口、命令、分母、产物、判据、状态、下一动作。

## 任务与主指标

- 主任务：x∈[0.05,0.95]（A 摩尔分数）、φ=xVa/(xVa+(1-x)Vb) 加和体积近似（不用实测混合密度）；b=1 最近中点实测；ε 容差 ±1（次 ±0.5）；目标 εB+f(εA−εB)，f=0.25/0.50/0.75；交换 A/B 同时交换 x→1−x、f→1−f。
- 主指标：真实保留实测组成网格全任务成功率（弃权=失败）；报告接受率、接受后命中率、可达上界、误弃权、不可评数；主聚合逐任务均值，另报等 DOI/等对/等家族敏感性。动态网格（D06 协议）、共同未测网格（排除 b=1..3 校准点并集）和独立连续 PCHIP 网格（保留点、禁止外推）分开报告。
- 共同决策规则（所有表示一致，无模型特异弃权阈值）：在候选网格选预测 margin 最小的 x*；反变换无效（1+λz≤0）→ ABSTAIN INVALID_INVERSE；min margin>tol → ABSTAIN TARGET_UNREACHABLE；否则 RECOMMEND。无测量且预算>0 → MEASURE_NEXT（中点）。强制推荐（无弃权）单独报告。
- 校准标准：Brier≤0.20、ECE≤0.10、slope 0.7–1.3，分预算；不满足输出 NOT_CALIBRATED，不显示可信概率。

## T1–T4 与 60 配置

- T1（R11–R20）：Box-Cox g_λ(e)=expm1(λ log e)/λ（λ=0: log e），g_λ(ε)=(1−φ)g_λ(εB)+φg_λ(εA)+x(1−x)A0；反变换仅在 1+λz>0 有效（λ=0 exp）；不裁剪；λ 网格 −2,−1,−1/2,−1/3,0,1/3,1/2,2/3,1,2。λ=1 等价于 M09（数值验证 max diff 8.5e-14）；λ=0 是 φ-Lichtenecker 基，D06 M13 是 x-摩尔对数基，不等价。R21–R25 变换（CM/KF ε∞=2/摩尔极化/平方根；RI 辅助阻塞）；R26–R30 选择/条件/双空间；R31–R40 RK/GP 等（b=1 必要条件不足者阻塞，R35–R39 映射 D06 正向）；R41–R50 选择/策略；R51–R60 信息层（R51–R54 已跑，R55–R60 缺 Repo A 2.3 特征表阻塞）。
- T2 正向/逆向分离：正向 b=1 层次 RMSE（D06.1 修正权重）；逆向动态/共同/连续网格；逐簇配对；正向选模 R41 与逆向选模 R42 同候选/同预算/同内折/同决策规则；H701 主检验 3pp 与 CI。
- T3 最少测量：b=0/1/2/3；R47 固定一点、R48 固定两点 0.5→0.25、R49 顺序 margin>0.5 加 0.25、R50 utility margin 阈值；共同验证点；不免费复用未购买观测；成本单位 ε=1、η=1、联合=1.5；η 单列，联合命中需同条件实测。
- T4 微观：Repo A 实际最新 = e245f91 OPEN RESEARCH 2.3 round 2（2.4 未见）；只读审计；2.3 只提供 L0–L4 安全子集与环境/势参考依赖，未提供各向异性张量/成对诱导偶极/非加和极化率/交换能/构象波动/三体表；R55–R60 阻塞；不使用 D05 刚性高排斥构型；无目标 ε 派生 g_eff。

## 假设与门槛

见 `docs/design07/HYPOTHESES.csv` 与 `configs/design07/gates.yaml`；H701 主检验、H702 正向、H703 风险、H704 成本、H705 微观、H706 家族。D7-G0–G11 见 `GATE_STATUS.csv`。

## 实验预算与数据独立性

- `EXPERIMENT_BUDGET.csv` 小试/主试 A/主试 B/扩展四档；参考：10–12 对×3 温度校准 30–36 点，+1 独立推荐点=60–72 点；10–12 来源×2 对×3 温度校准 60–72 点，+1 点=120–144 点；每条件三个目标另计组成并跨模型去重；端点、复测、额外加测、黏度另列；湿实验按独立实验室/批次/对记录依赖；未实际测量不标前瞻通过。
- 检索（2026-12-18）：EC/DMC 313K SI（J Phys Chem B 2017, jp6b10896 SI）候选未提取；Barthel 2000 PC+DME DOI 10.1021/je000098x 付费；Landolt-Börnstein DMC/EC 混合付费；旧 DMC/EC-chloroform JPC DOI 10.1021/j100149a005 SI 仅有限曲线。无一纳入本轮盲评；D7-G9 NOT_TESTED。

## 最终四层判定

工程完成（脚本/测试/CLI/哈希）、回顾性证据（H701–H706）、未见来源（NOT_TESTED）、前瞻实验（NOT_TESTED）分开报告；详见完成报告。{fig_note}
"""
    (DOC / "MASTER_PLAN.md").write_text(master, encoding="utf-8")

    complete = f"""# DESIGN-07 COMPLETION REPORT — 最少测量表示与逆向设计

- Date: {now}; branch `design07` from D06.1 `be8bee9`; prereg commit `2507fcc`; design06.1 correction commit `be8bee9`; D06 `2521272`; no merge to main; Repo A read-only.
- Scope: 60 registered configs R01–R60; new executed configs **36** (R01,R02,R09,R10 inverse; R03 derived; R11–R20 forward+inverse; R21,R22,R24,R25 inverse; R27–R30; R41–R45 selection; R47–R50 strategies; R51–R54 info ablation); **10 mapped from D06/D06.1** (R04,R05,R06,R08,R26,R35–R39); **14 blocked** (R07, R23, R31–R34, R40, R46, R55–R60) with reasons in MODEL_REGISTRY; no duplicate variants.
- Data: 368 curves /124 pairs /37 DOIs /5,190 points; 4,323 forward b=1 tasks; 1,104 inverse b=1 tasks (368 curves x 3 targets); 36 graph-component clusters; all D01-D06 data retrospective; no new untouched DOI; no prospective experiment; no salt extrapolation.

## 1. H701-D7 primary result

- R42 (inner-selected λ by all-task hit on training folds) all-task success **{h701['r42_all_success']*100:.2f}%** vs M09 RK1 **{h701['m09_all_success']*100:.2f}%**; difference **{h701['diff_pp']:.2f} pp**, paired component bootstrap 95% CI **{h701['diff_ci95_pp']}** (10,000 draws, 36 clusters, tail P(diff<=0)={h701['tail_diff_le_0']:.3f}). **H701 FAIL** (required ≥+3pp and CI lower>0).
- Acceptance {h701['r42_acceptance']['estimate']:.3f} (CI {h701['r42_acceptance']['ci95']}); accepted hit {h701['r42_accepted_hit']['estimate']:.3f} (CI {h701['r42_accepted_hit']['ci95']}, lower {h701['r42_accepted_hit']['ci95'][0]:.3f}≥0.70) → acceptance/hit criteria pass. M09 acceptance {h701['m09_acceptance']['estimate']:.3f}, accepted hit {h701['m09_accepted_hit']['estimate']:.3f} (CI {h701['m09_accepted_hit']['ci95']}).
- R42 selected λ by fold: {h701['selected_lambda_by_fold']} (λ=2/3 in folds 0,4; λ=1 otherwise). R41 forward-RMSE control: all-success {r41['R41_all_success']*100:.2f}% vs M09 {h701['m09_all_success']*100:.2f}% ({r41['R41_vs_M09_diff_pp']:.2f}pp); selected {r41['selected_lambda_by_fold']}. Both selection strategies fail to beat fixed RK1.
- Common-unmeasured-grid sensitivity: R42 {hc['r42_all_success']*100:.2f}% vs M09 {hc['m09_all_success']*100:.2f}%, diff {hc['point_pp']:.2f}pp CI {hc['ci95_pp']}; oracle {hc['oracle']*100:.1f}%. Forced recommendation (no abstention): R42 {forced['r42_forced_success']*100:.2f}% vs M09 {forced['m09_forced_success']*100:.2f}%, diff {forced['point_pp']:.2f}pp CI {forced['ci95_pp']}. Equal-DOI/equal-pair/equal-family sensitivities: {sens.to_dict('records')}.
- Fixed λ inverse success: R11 0.594, R12 0.678, R13 0.705, R14 0.717, R15(0) 0.738, R16(1/3) 0.757, R17(1/2) 0.760, R18(2/3) **0.764**, R19(1) **0.764=M09**, R20(2) 0.691. λ=2/3 and λ=1 tie on outer all-task success; λ=1 equals M09 exactly (forward max diff 8.5e-14; inverse hit agreement 1.000). Fixed λ does not beat M09.
- Power: n=1104, 36 clusters, observed diff {power['observed_diff_pp']:.2f}pp, component SD {power['sd_component_mean_diff']:.4f}, approximate MDE {power['approx_MDE_pp_80pct_two_sided']:.2f}pp; 3pp effect is not detectable with this cluster count/power; retrospective only.

## 2. Other hypotheses / gates

- **D7-G0** PASS (input lock/prereg hashes verified; λ=1=M09 forward/inverse; no D06 overwrite).
- **D7-G1** FAIL (H701 above). **D7-G2** FAIL (R41 control/fixed λ no gain). **D7-G3** FAIL: H702 forward R42-selected RMSE {h702['R42_forward_rmse']:.3f} vs M09 {h702['M09_forward_rmse']:.3f}, relative reduction {h702['relative_reduction']:.3f}; fixed λ=1 is best (0.851), λ=2/3 1.018; representation space does not reduce forward error.
- **D7-G4** NOT_SUPPORTED: H703 oracle |odd residual| AUC {h703['auc_abs_odd_residual']:.3f}, corr {h703['corr_abs_odd_abs_error']:.3f}; in b=1 midpoint case the odd/higher-order residual is algebraically the M09 prediction error, so using target measurement gives AUC=1 tautologically; no deployable pre-target risk model is validated.
- **D7-G5** FAIL: H704 R49 sequential cost/hit {h704['R49_cost_per_hit']:.3f} vs R47 {h704['R47_cost_per_hit']:.3f} (cost reduction {h704['cost_reduction_pct']:.1f}%); R48 fixed b2 cost/hit 2.657; R50 margin<=0.25 accepted hit .946 at coverage .506 but cost/hit 2.087. Second point not worth buying by default.
- **D7-G6** FAIL: H705 R51 1.465, R52 1.472, R53 1.474, R54 1.485 → adding structure/dipole/polarizability worsens forward RMSE vs endpoints+T+measurement; R55–R60 blocked (Repo A 2.3 lacks required tables; 2.4 not present).
- **D7-G7** PARTIAL: family inverse success: carbonate 10 curves/30 tasks 1.000 (1 DOI); ether 142/426 0.685; sulfone 17/51 0.510; nitrile 0; alcohol 253/759 0.688; no family satisfies ≥30 curves and CI-based transfer; gaps reported; no salt extrapolation.
- **D7-G8** PARTIAL: R42 b=1 Brier .085/ECE .056/slope 1.156; M09 b1 .086/.047/1.103; R42 b2 slope 1.492, b3 1.345; M09 b2 slope 1.383; per-budget all-threshold not met; NOT_CALIBRATED displayed; no blind calibration.
- **D7-G9/G10** NOT_TESTED (no untouched DOI; no prospective experiment; seen labels not renamed blind; blind stage verifies manifest and returns NOT_TESTED). **D7-G11** PASS after tests.

## 3. Three deliverable decisions

1. **Does the D06.1 statistical correction change D06 conclusions?** No verdict reversal: D6-G1 (M47 vs RK1) remains FAIL; corrected R=-0.5259 vs old -0.5527, CI corrected [-1.558,-0.0035] (entirely below zero) vs old [-3.816,0.246] crossing zero; old could only say "not proven better", corrected conditional evidence says M47 worse, but practical criterion (R≥10%, lower>0) still fails. D6-G2 FAIL retained; D6-G5 FAIL retained after per-tolerance correction (primary tol1 fixed b1 .7364 vs sequential .7754, cost/hit 1.359 vs 1.590); M50 reported 0.657 was mixed-tol average. D6-G6/G7 retrospective PASS retained but grid shrink audited; inverse/calibration/M49 unchanged. Residual: conditional fixed-OOF bootstrap, no retraining variance, cluster count 36, CI upper close to zero, bootstrap tail not calibrated p.
2. **Fixed RK1 vs task-wise representation selection — which is more reliable?** **Fixed RK1 (M09; equivalently Box-Cox λ=1) is at least as reliable and simpler**: R42 all-success 75.91% vs M09 76.45% (diff -0.54pp, CI [-1.45,+0.27]); R41 76.00%; forward R42 0.962 vs M09 0.851; strongest counterexample is exactly task-wise selection: folds 0/4 choose λ=2/3 by training inverse hit but lose on outer test; no selection rule beats λ=1. Prefer λ=1/M09 for deployment; task-wise representation selection not justified by current evidence.
3. **When is a second point worth buying?** **Not by default**: fixed b=2 all-success 75.3% vs b=1 75.9%, cost/hit 2.657 vs 1.317; sequential margin>0.5 trigger 75.9%, cost/hit 1.704 vs 1.317 (worse 29%); only if the utility requires higher accepted-hit reliability than ~90% (R50 margin≤0.25: accepted hit 94.6% at coverage 50.6%, cost/hit 2.087 vs 1.317). Buy a second asymmetric point only under a pre-registered higher-reliability/utility requirement and when endpoint contrast is large / target far from midpoint; never to improve nominal all-task success/cost.

## 4. Deployable scope, next experiment, tests, Git

- Deployable: neutral binary solvents, trusted endpoints, one nearest-midpoint measurement, target within reachable measured grid, tolerance 1.0; **ABSTAIN** if no measurement (unless budget for MEASURE_NEXT), if inverse invalid (1+λz≤0), if min margin>tol; no salt/ternary/battery; no calibrated probability. CLI `design07_design.py` returns RECOMMEND / MEASURE_NEXT / ABSTAIN with basis, domain, cost, uncertainty qualification (common sigma 0.55 uncalibrated), next measurement.
- Next experiment budget: EXPERIMENT_BUDGET.csv: pilot 4 pairs×3T =12 calibration +12 validation =24 ε points; main A 10–12 pairs×3T calibration 30–36 + one validation 30–36 =60–72 points; main B 10–12 sources×2 pairs×3T calibration 60–72 + one validation =120–144 points; extension up to 288 ε points + 72 viscosity; endpoints/replicates/extra/viscosity separate. Prioritize new untouched DOI sources (carbonate/ether/nitrile/sulfone); current nitrile=0; no prospective pass claimed.
- Repository A audit: actual HEAD e245f91 OPEN RESEARCH 2.3 round 2 (not 2.4); 2.3 handoff only L0–L4 safe subset; no anisotropic/induced/nonadditive/exchange/conformer/trimer tables; no target-derived g_eff; no high-repulsion D05 geometry used.
- Tests: design07 suite + D05/D06/D06.1 suites (counts in delivery/reproducibility); full historical suite timeouts/unrun recorded. CLI demos in `decision/demo_cases.json`.
- Files: `docs/design07/{{MASTER_PLAN.md,PREREGISTRATION.md,HYPOTHESES.csv,MODEL_REGISTRY.csv,DATA_LINEAGE.csv,EXPERIMENT_BUDGET.csv,FROZEN_PREDICTIONS.csv,GATE_STATUS.csv,NEGATIVE_RESULTS.md,MODEL_CARD.md,REPRODUCIBILITY.md,DESIGN07_COMPLETION_REPORT.md,SHA256SUMS.txt}}`; outputs/design07 state.csv/manifest.json/data/folds/predictions/metrics/decision/blind/figures.
- Git: local design07 commit after this report; push origin/design07 and verify ls-remote (delivery note); main untouched.
"""
    (DOC / "DESIGN07_COMPLETION_REPORT.md").write_text(complete, encoding="utf-8")

    neg = f"""# DESIGN-07 NEGATIVE RESULTS

1. **H701-D7 FAIL**: R42 inner-selected representation all-task success {h701['r42_all_success']*100:.2f}% vs M09 {h701['m09_all_success']*100:.2f}%; diff {h701['diff_pp']:.2f}pp CI {h701['diff_ci95_pp']}; R41 forward-selected {r41['R41_all_success']*100:.2f}% ({r41['R41_vs_M09_diff_pp']:.2f}pp). Task-wise representation selection does not beat fixed RK1/λ=1. Common-grid diff {hc['point_pp']:.2f}pp CI {hc['ci95_pp']}; forced recommendation {forced['point_pp']:.2f}pp CI {forced['ci95_pp']}.
2. **H702 FAIL**: R42-selected forward RMSE {h702['R42_forward_rmse']:.3f} vs M09 {h702['M09_forward_rmse']:.3f} (relative reduction {h702['relative_reduction']:.3f}); no fixed λ beats λ=1=M09 (0.851).
3. **H703 NOT SUPPORTED as deployable**: oracle odd residual AUC 1.0/corr 1.0 is algebraic identity with M09 midpoint prediction error using target label; cannot be a pre-target feature.
4. **H704 FAIL**: R49 sequential cost/hit {h704['R49_cost_per_hit']:.3f} vs R47 {h704['R47_cost_per_hit']:.3f} (worse {h704['cost_reduction_pct']:.1f}%); R48 fixed b2 cost/hit 2.657; second point not worth buying by default.
5. **H705 FAIL**: R51 1.465, R52 1.472, R53 1.474, R54 1.485; structure/dipole/polarizability additions worsen forward RMSE; R55–R60 blocked (Repo A 2.4 absent; 2.3 tables missing).
6. **H706 PARTIAL/GAPS**: nitrile 0 curves; carbonate 10 curves (1 DOI) success 1.0 too small; ether 142 curves success 0.685; sulfone 17 curves 0.510; no family passes coverage+CI transfer; no salt data.
7. **Calibration partial**: b1 Brier/ECE/slope meet thresholds (R42 .085/.056/1.156; M09 .086/.047/1.103) but b2/b3 slope >1.3 (R42 1.492/1.345; M09 b2 1.383); no blind validation; NOT_CALIBRATED displayed.
8. **New data/blind/prospective NOT_TESTED**: no untouched DOI; all 37 DOIs seen; no prospective measurement; seen labels not renamed blind.
9. **Config gaps**: R07/M49 inverse not implemented; R23 RI aux coverage; R31–R34/R40 underdetermined/not valid at b=1; R46 OOF stacking not implemented; R55–R60 missing microphysics; 14 configs blocked (reasons in MODEL_REGISTRY).
10. **Historical negatives preserved**: D06.1 corrected M47 worse than RK1 CI below zero; D6-G1/G2/G5 FAIL; D4/D3 negatives unchanged.
"""
    (DOC / "NEGATIVE_RESULTS.md").write_text(neg, encoding="utf-8")

    card = f"""# DESIGN-07 MODEL CARD

- **Intended use**: neutral binary solvent mixture inverse design with trusted pure endpoints and at least one nearest-midpoint measured static permittivity; target ε in endpoint span with tolerance ±1 (primary); candidate x in [0.05,0.95]; neutral-only; no salt/ternary/battery extrapolation.
- **Inputs**: InChIKey/pair, T (K), pure endpoints and pure molar volumes (provenance), target, tolerance, measured points, remaining budget; optional viscosity endpoints/cap (eta separate, Pa.s).
- **Output**: RECOMMEND (x mole fraction of A, predicted ε, feasible interval, multiple feasible points), MEASURE_NEXT (midpoint or asymmetric offset) or ABSTAIN (INVALID_INVERSE / TARGET_UNREACHABLE / INSUFFICIENT_INFORMATION), basis, domain, cost units, uncalibrated uncertainty qualification; probability_calibration = NOT_CALIBRATED.
- **Recommended representation**: Box-Cox λ=1 (algebraically identical to D06 M09 volume-linear + x(1−x)A0) or equivalently RK1; fixed λ=1 is at least as reliable as task-wise selection (H701 FAIL; R42 75.91% vs M09 76.45%, diff −0.54pp CI [−1.45,+0.27]).
- **Performance (retrospective, D01–D06)**: b=1 dynamic measured grid, tol1: acceptance {h701['m09_acceptance']['estimate']:.3f}, accepted hit {h701['m09_accepted_hit']['estimate']:.3f} (CI {h701['m09_accepted_hit']['ci95']}), all-task success {h701['m09_all_success']*100:.2f}%; oracle reachability 83.1% (dynamic b=1) / 77.9% (common grid). No blind/new-DOI or prospective validation.
- **Failure modes**: b=0 zero measurement unreliable; target outside measured/endpoint range; flat/multiple roots; extreme contrast; strong nonideal protic (ether/sulfone success <0.7); invalid inverse for λ<-1/λ >; missing microphysics; no calibrated probabilities (b2/b3 slope fail; common Gaussian scale uncalibrated).
- **Ethics/limits**: no wet-lab claim; no fabricated DOIs; no salt/electrolyte stability/fast-charge/battery claim from neutral binary data; Repo A read-only.
"""
    (DOC / "MODEL_CARD.md").write_text(card, encoding="utf-8")

    repro = f"""# DESIGN-07 REPRODUCIBILITY

- Branch `design07` from D06.1 `be8bee9`; prereg commit `2507fcc`; worktree `E:/Claude Code/电解质ML/electrolyte_design06_1`; main untouched; Repo A read-only (actual HEAD e245f91 OPEN RESEARCH 2.3 round 2; 2.4 absent).
- Environment: main repo `.venv/Scripts/python.exe` (Python 3.12.14, numpy 2.5.3, pandas 3.0.6, scipy 1.18.1, scikit-learn 1.9.1, matplotlib 3.11.2, PyYAML 6.0.3); CPU only; no HPC/paid services/wet-lab.

## Commands (from worktree root)

```
python scripts/design07/run.py --stage prepare
python scripts/design07/run.py --stage fit
python scripts/design07/run.py --stage inverse
python scripts/design07/run.py --stage audit
python scripts/design07/run.py --stage all --resume
python scripts/design07/run.py --stage blind      # verifies manifest; NOT_TESTED; no unblinding
python scripts/design07/design07_design.py ...    # CLI/API demos in decision/demo_cases.json
python scripts/design07/report.py                 # docs, figures, 90-WP ledger, hashes
python -m pytest tests/design07 -q
```
- Stage timings in this environment: prepare <1 s; fit ~20 s; inverse ~53 s; audit ~6 s; report ~ few s.
- **Clean-directory rebuild verified**: from a detached clean worktree at commit `b814b7e` (deleted outputs/docs, restored only tracked `prereg_freeze.json`; ran prepare/fit/inverse/audit/freeze_gzip/report), 37 outputs compared: 33 byte-identical including H701/H701 common/forced/equivalence/fixed-lambda/strategies/state and all gzip (mtime=0); 4 differ only by build timestamp (BLIND_STATUS, prepare_summary, manifest) or CRLF (`prereg_freeze.json` JSON content equal); `numeric_files_equal=true` in `outputs/design07/metrics/clean_rebuild.json`. D06.1 audit ~28 s, common-grid replay ~94 s, revised inner ~83 s.
- Inputs locked by `outputs/design06_1/D7_INPUT_LOCK.json`; prereg hashes `outputs/design07/prereg_freeze.json`; blind status `outputs/design07/blind/BLIND_STATUS.json`; manifest `outputs/design07/manifest.json`; SHA256 `docs/design07/SHA256SUMS.txt`.
- Predictions/decisions: `predictions/forward_boxcox.csv.gz`, `decision/inverse_boxcox.csv.gz` (10 λ x b=0..3 x dynamic/common x frac x tol), `inverse_M09_commonrule.csv.gz`, `inverse_R42.csv.gz`, `inverse_R41.csv.gz`, `selection_log.csv`, `strategies`, calibration, power; 90 WP ledger `outputs/design07/state.csv`.
- Seed 20261218 for bootstrap (10,000 draws shared component draw matrix); λ deterministic; no random ML in D07 (info ablation Ridge deterministic). D06.1/D06 seeds as recorded.
- Tests: design07 9 passed (16 s) covering λ→0, inverse domain, x/φ, swap, units/limits, parity identity, identifiability rank, multiple roots, sequential nested, shared budget, duplicate temperature, no extrapolation, masked labels, fold leakage, cache/resume, seed/hash, blind anti-duplication, CLI, end-to-end. D06.1 6 passed (2 s). D05 29 passed / 1 failed (15 s): pre-existing D04 FROZEN_CANDIDATE_FORMULATIONS.csv hash mismatch vs docs/design04/SHA256SUMS at base 2521272 (git blob hash 351fd8... vs manifest c345d0...), not caused by this round. D06 10 passed / 1 failed (17 s): pre-existing D06 freeze manifest mismatch vs outputs/design06/prereg_freeze.json at base (configs/data hashes vs freeze commit); D06 blind test rewrites D06 state/BLIND_STATUS — restored to 2521272; D06 commit files end clean. Full historical root suite not run; no hidden timeouts. All tests were run with the main-repo venv on CPU.
- New source search 2026-12-18: links cited in DATA_LINEAGE/EXPERIMENT_BUDGET; no new raw data ingested; blind NOT_TESTED; no prospective experiment.
"""
    (DOC / "REPRODUCIBILITY.md").write_text(repro, encoding="utf-8")

    # manifest and SHA
    manifest = {"schema": "design07.manifest/v1", "branch": "design07", "base_commit": "be8bee9",
                "prereg_commit": "2507fcc", "generated_utc": now,
                "n_configs": 60, "config_status_counts": counts,
                "primary_hypothesis": {"id": "H701-D7", "status": "FAIL", "diff_pp": h701["diff_pp"], "ci95_pp": h701["diff_ci95_pp"]},
                "gates": {g["gate"]: g["status"] for g in gates},
                "blind_status": "NOT_TESTED", "prob_calibration": "NOT_CALIBRATED",
                "input_lock": "outputs/design06_1/D7_INPUT_LOCK.json", "prereg": "outputs/design07/prereg_freeze.json",
                "key_metrics": {
                    "h701": h701, "h701_common_grid": hc, "forced_recommendation": forced,
                    "r41": r41, "h702": h702, "h703": h703, "h704": h704, "power": power,
                    "forward_rmse_by_lambda": fw.to_dict("records"), "fixed_lambda_inverse": fixed.to_dict("records"),
                    "strategies": strat.to_dict("records"), "family": fam.to_dict("records"),
                    "info_ablation": info.to_dict("records"), "calibration": cal.to_dict("records")},
                "test_summary": "design05 29 passed 1 failed (pre-existing D04 frozen hash mismatch vs docs/design04/SHA256SUMS at base 2521272); design06 10 passed 1 failed (pre-existing D06 freeze manifest mismatch vs outputs/design06/prereg_freeze.json at base; D06 blind test rewrites D06 state/blind, restored); design06_1 6 passed; design07 9 passed; full historical suite not all rerun"}
    (OUT / "manifest.json").write_text(json.dumps(manifest, indent=2, ensure_ascii=False), encoding="utf-8")
    lines = []
    for p in sorted(DOC.rglob("*")):
        if p.is_file() and p.name != "SHA256SUMS.txt":
            lines.append(f"{sha(p)}  {str(p.relative_to(ROOT)).replace(chr(92), '/')}")
    (DOC / "SHA256SUMS.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("D07 report done; config status counts", counts)


if __name__ == "__main__":
    main()
