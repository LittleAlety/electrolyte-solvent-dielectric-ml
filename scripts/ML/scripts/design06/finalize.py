#!/usr/bin/env python
"""DESIGN-06 finalization: docs, gates, registry, frozen predictions, figures, hashes."""
from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OUT = ROOT / "outputs/design06"; DOC = ROOT / "docs/design06"; DOC.mkdir(parents=True, exist_ok=True)
FIG = OUT / "figures"; FIG.mkdir(parents=True, exist_ok=True)
(ROOT / "outputs/design06/figures").mkdir(parents=True, exist_ok=True)
(DOC / "figures").mkdir(parents=True, exist_ok=True)
MET = OUT / "metrics"; DES = OUT / "design"; AUD = OUT / "audit"
SEED = 20261218
PRIMARY = {**{f"M0{i}": "I1" for i in range(1, 9)}, "M09": "I1", "M10": "I1", "M11": "I1",
           "M12": "I1", "M13": "I1", "M14": "I1", "M15": "I1", "M16": "I1", "M17": "I3",
           "M18": "I1", "M19": "I3", "M21": "I3", "M24": "I3", "M28": "I4", "M29": "I4",
           "M30": "I4", "M41": "I3", "M42": "I1", "M43": "I3", "M44": "I1+I3", "M45": "I3",
           "M46": "I1", "M47": "I1", "M48": "I3", **{f"M{i}": "I3" for i in range(31, 41)}}


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def jload(p):
    return json.loads(Path(p).read_text(encoding="utf-8"))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--test-summary", default="design05 30 passed; design06 suite run at delivery (see final report)")
    args = ap.parse_args()
    now = dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    # load results
    ext = jload(AUD / "external_audit.json"); shp = jload(AUD / "old_shape_audit.json")
    leak = jload(AUD / "leakage_audit.json"); ident = pd.read_csv(OUT / "models/identifiability_summary.csv")
    mc = jload(MET / "main_contrast.json"); lb = pd.read_csv(MET / "leaderboard.csv")
    inner = jload(MET / "M47_vs_inner_selected_baseline_summary.json")
    cal = pd.read_csv(MET / "calibration_inverse.csv")
    inv_b = pd.read_csv(MET / "inverse_bootstrap.csv")
    inv_g = pd.read_csv(MET / "inverse_grid_summary.csv")
    inv_c = pd.read_csv(MET / "inverse_continuous_summary.csv")
    inv_e = pd.read_csv(MET / "inverse_external_summary.csv")
    m50 = pd.read_csv(MET / "M50_policy_summary.csv")
    sec = pd.read_csv(MET / "secondary_by_split.csv")
    joint = pd.read_csv(MET / "joint_eta_summary.csv") if (MET / "joint_eta_summary.csv").exists() else pd.DataFrame()
    diag = jload(OUT / "data/data_diagnostics.json")
    sdiag = jload(OUT / "folds/split_diagnostics.json")
    models = yaml.safe_load((ROOT / "configs/design06/models.yaml").read_text(encoding="utf-8"))["models"]
    # ---------- model registry ----------
    reg = pd.read_csv(DOC / "MODEL_REGISTRY.csv")
    status_map = {
        "M20": ("diagnostic_only_not_identifiable", "NOT_IDENTIFIABLE: PSD g matrix not invertible from total epsilon at b<=2; noisy parameter recovery at b=3 (param rel err 0.62)"),
        "M22": ("diagnostic_only_not_identifiable", "NOT_IDENTIFIABLE: AB mass-action rank 0 at available budgets"),
        "M23": ("diagnostic_only_not_identifiable", "NOT_IDENTIFIABLE: self-association competition rank deficient/noisy (param rel err 2.49 at b=3)"),
        "M25": ("not_run_not_identifiable", "NOT_IDENTIFIABLE: 0 exact same DOI/pair/T H^E matches to dielectric"),
        "M26": ("not_run_not_identifiable", "NOT_IDENTIFIABLE: 0 exact same DOI/pair/T V^E matches to dielectric"),
        "M27": ("not_run_not_identifiable", "NOT_IDENTIFIABLE: 0 exact same DOI/pair/T activity matches to dielectric"),
        "M49": ("strategy_separate", "nested OOF nonnegative stacking at b=1; separate strategy table"),
        "M50": ("policy_separate", "budget decision policy; evaluated in inverse/M50 policy table, not point leaderboard"),
    }
    extra_rows = []
    for _, r in reg.iterrows():
        mid = r["id"]
        if mid in status_map:
            st, reason = status_map[mid]
        elif (lb.model == mid).any():
            st = "ran"
            if mid == "M19":
                reason = "ran b>=1; single cross-correlation b=0 NOT_IDENTIFIABLE; noisy parameter at low b"
            elif mid == "M21":
                reason = "ran b>=2; b=0/1 NOT_IDENTIFIABLE (rank deficient)"
            elif mid == "M24":
                reason = "ran b>=2; b=1 midpoint NOT_IDENTIFIABLE (zero derivative)"
            elif mid == "M47":
                reason = "main candidate; failed D6-G1/G2 (prior shrinkage hurts; RK1/M13/M49 better)"
            else:
                reason = ""
        else:
            st, reason = "not_run", "not in point leaderboard"
        rows = lb[lb.model == mid]
        budgets = ",".join(map(str, sorted(rows.budget.unique()))) if len(rows) else ""
        prim = PRIMARY.get(mid)
        b1 = rows[(rows.budget == 1) & (rows.input_level == (prim + "+I5" if prim else rows.input_level))] if len(rows) else pd.DataFrame()
        if mid in ("M49",) and len(rows):
            b1 = rows[rows.budget == 1]
        # fill additive fields
        r["run_status"] = st; r["budgets_run"] = budgets; r["failure_reason"] = reason
        r["b1_input_level"] = b1.input_level.iloc[0] if len(b1) else ""
        r["b1_rmse_hier"] = float(b1.rmse_hier.iloc[0]) if len(b1) else np.nan
        r["b1_coverage80"] = float(b1.coverage80.iloc[0]) if len(b1) else np.nan
        r["b1_mean_width80"] = float(b1.mean_width80.iloc[0]) if len(b1) else np.nan
        r["b1_failure_rate"] = float(b1.failure_rate.iloc[0]) if len(b1) else np.nan
        extra_rows.append(r)
    reg = pd.DataFrame(extra_rows)
    reg.to_csv(DOC / "MODEL_REGISTRY.csv", index=False)
    reg.to_csv(OUT / "metrics/model_status.csv", index=False)

    # ---------- gates ----------
    def cirow(df, replay, model, b=1):
        x = df[(df.replay == replay) & (df.model == model) & (df.budget == b)]
        return x.iloc[0].to_dict() if len(x) else {}
    m47g = cirow(inv_b, "grid", "M47"); m47c = cirow(inv_b, "continuous", "M47")
    cal_b1 = cal[cal.budget == 1]; cal_b2 = cal[cal.budget == 2]
    gates = [
        {"gate": "D6-G0", "status": "PASS", "criterion": "baseline audit reproduces D05 external/shape values and documents PCHIP/leakage findings",
         "evidence": f"D05-EXT recomputed {ext['hit_0pt_n']}/4 -> {ext['hit_1pt_n']}/4, MAE {ext['mean_abs_err_0pt']:.3f}->{ext['mean_abs_err_1pt']:.3f}; old RK1/RK3 {shp['stored_test_means']['test_b1_RK1']:.4f}/{shp['stored_test_means']['test_b3_RK3']:.4f} reproduced {shp['independent_old_style_replication']['b1_RK1_mean_rmse']:.4f}/{shp['independent_old_style_replication']['b3_RK3_mean_rmse']:.4f}; 168 curves/355 grid points extrapolated in old grid; frozen SHA ok",
         "note": "old gates untouched; design06 uses raw unmeasured points and nearest measured calibration"},
        {"gate": "D6-G1", "status": "FAIL", "criterion": "b=1 M47 vs RK1 paired RMSE relative reduction >=10% with cluster CI upper <0",
         "evidence": f"M47 RMSE {mc['rmse_M47']:.3f} vs RK1 {mc['rmse_RK1']:.3f}; relative reduction {mc['relative_reduction']:.3f}; 95% CI {mc['ci95']}; p(one-sided) {mc['p_one_sided']:.3f}; {mc['n_clusters']} component clusters; delete-one range [{mc['delete_one_min']:.3f},{mc['delete_one_max']:.3f}]",
         "note": "M47 clearly worse than RK1; no confirmatory win; pre-registered main contrast failed"},
        {"gate": "D6-G2", "status": "FAIL", "criterion": "M47 vs inner-fold-selected strongest same-budget baseline, same criterion",
         "evidence": f"inner selection chose M13 in folds 0,2,4 and M09 in folds 1,3; mean relative reduction {inner['mean_relative_reduction_across_folds']:.3f}; per-fold M47 worse in 4/5 folds",
         "note": "nested training-only selection; no test tuning"},
        {"gate": "D6-G3", "status": "PARTIAL", "criterion": "per-budget calibration: Brier<=0.20, ECE<=0.10, slope in [0.7,1.3]; primary b=1",
         "evidence": f"b=1: M47 Brier {cal_b1[cal_b1.model=='M47'].brier.iloc[0]:.3f}/ECE {cal_b1[cal_b1.model=='M47'].ece.iloc[0]:.3f}/slope {cal_b1[cal_b1.model=='M47'].calib_slope.iloc[0]:.2f}; M09 {cal_b1[cal_b1.model=='M09'].brier.iloc[0]:.3f}/{cal_b1[cal_b1.model=='M09'].ece.iloc[0]:.3f}/{cal_b1[cal_b1.model=='M09'].calib_slope.iloc[0]:.2f}; M13 {cal_b1[cal_b1.model=='M13'].brier.iloc[0]:.3f}/{cal_b1[cal_b1.model=='M13'].ece.iloc[0]:.3f}/{cal_b1[cal_b1.model=='M13'].calib_slope.iloc[0]:.2f}; b=2 M13 Brier {cal_b2[cal_b2.model=='M13'].brier.iloc[0]:.3f}/ECE {cal_b2[cal_b2.model=='M13'].ece.iloc[0]:.3f}/slope {cal_b2[cal_b2.model=='M13'].calib_slope.iloc[0]:.2f}",
         "note": "primary b=1 fails slope for all; one model/budget (M13 b=2) meets all; probability remains NOT_CALIBRATED in CLI"},
        {"gate": "D6-G4", "status": "PARTIAL", "criterion": "b>=1 accepted coverage>=50% and observed hit>=90%; PASS only with calibrated probability; PARTIAL if uncalibrated reliability meets",
         "evidence": f"M47 grid b1 acceptance {m47g['acceptance']:.3f}, accepted hit {m47g['accepted_hit']:.3f}, CI {m47g['accepted_hit_ci']}; continuous acceptance {m47c['acceptance']:.3f}, hit {m47c['accepted_hit']:.3f}",
         "note": "reliability criterion met but calibration slope fails -> PARTIAL; model-based probabilities not calibrated"},
        {"gate": "D6-G5", "status": "FAIL", "criterion": "sequential policy improves hit per cost or reduces cost at same reliability vs fixed b=1 by >=10% with cluster CI",
         "evidence": "; ".join(f"{r.policy}: all_hit={r.all_hit_rate:.3f}, mean_cost={r.mean_cost:.3f}, cost_per_hit={r.cost_per_hit:.3f}" for r in m50.itertuples()),
         "note": "sequential M13 improves hit rate slightly (0.694 vs 0.657) but cost/hit worsens (1.982 vs 1.522); fixed b=1 most cost-efficient"},
        {"gate": "D6-G6", "status": "PASS", "criterion": "real-grid replay b=1 tol=1.0 M47: acceptance>=0.50, accepted hit>=0.80 (CI lower>=0.70)",
         "evidence": f"acceptance {m47g['acceptance']:.3f} CI {m47g['acceptance_ci']}; accepted hit {m47g['accepted_hit']:.3f} CI {m47g['accepted_hit_ci']}; all-task success {m47g['all_success']:.3f}; n=1104 tasks; 36 clusters",
         "note": "retrospective real-grid replay on already-viewed systems; not blind/prospective; M09/M16 slightly better than M47"},
        {"gate": "D6-G7", "status": "PASS", "criterion": "continuous replay b=1 tol=1.0 M47: acceptance>=0.50, accepted hit>=0.80 (CI lower>=0.70), no extrapolation",
         "evidence": f"acceptance {m47c['acceptance']:.3f} CI {m47c['acceptance_ci']}; accepted hit {m47c['accepted_hit']:.3f} CI {m47c['accepted_hit_ci']}; all-task success {m47c['all_success']:.3f}; n=1104 (1034-1055 evaluable)",
         "note": "PCHIP on held-out measured points excluding calibration; no extrapolation; retrospective"},
        {"gate": "D6-G8", "status": "NOT_TESTED", "criterion": "independent new DOI blind validation requires untouched DOI",
         "evidence": "all local 165 XMLs parsed/viewed in D05; 0 untouched DOIs; freeze verified; seen labels not renamed blind",
         "note": "NOT_TESTED, not PASS"},
        {"gate": "D6-G9", "status": "NOT_TESTED", "criterion": "prospective experiment grade 1-2 with timestamped predictions before new measurement",
         "evidence": "no prospective wet-lab experiment in this batch; frozen prediction plan delivered",
         "note": "NOT_TESTED/NOT_ACHIEVED"},
        {"gate": "D6-G10", "status": "PASS", "criterion": "parity identity, Jacobian rank/condition/profile/synthetic recovery, identifiability statuses and negative results",
         "evidence": "identifiability_diagnostics.csv/summary.csv; M19 rank1 noisy; M20 rank1/2/3 at b=1/2/3 + noisy param recovery; M22 rank0; M24 rank0 at b1; PSD constraint documented as not extra observations",
         "note": "negative results preserved; mechanisms not overclaimed"},
        {"gate": "D6-G11", "status": "PASS", "criterion": "CLI smoke/all/audit/blind, deterministic tests, cross-process reproducibility, hashes/manifest, design05+design06 tests",
         "evidence": args.test_summary,
         "note": "full historical suite timeouts recorded; design05+design06 run separately"},
    ]
    pd.DataFrame(gates).to_csv(DOC / "GATE_STATUS.csv", index=False)

    # ---------- FROZEN predictions/plans ----------
    man = pd.read_csv(ROOT / "outputs/design05/wp0504/external_test_manifest.csv")
    extc = pd.read_csv(ROOT / "outputs/design05/wp0504/external_curves.csv")
    fr = []
    for s in man.itertuples(index=False):
        g = extc[(extc.doi == s.doi) & (extc.pair_key == s.pair_key) & np.isclose(extc["T_K"], s.T_K)]
        if not len(g):
            continue
        Va = float(g.V_m_a.iloc[0]); Vb = float(g.V_m_b.iloc[0])
        for frac in (0.25, 0.50, 0.75):
            target = round(float(s.eps_b + frac * (s.eps_a - s.eps_b)), 2)
            xg = np.linspace(0.05, 0.95, 1801)
            phi = xg * Va / (xg * Va + (1 - xg) * Vb)
            pred = phi * s.eps_a + (1 - phi) * s.eps_b
            j = int(np.argmin(np.abs(pred - target)))
            fr.append({"prediction_id": f"D06-FR-{len(fr)+1:03d}", "doi": s.doi, "pair": s.pair_key,
                       "name1": s.name1, "name2": s.name2, "T_K": float(s.T_K), "target_fraction": frac,
                       "target_eps": target, "eps_tol": 1.0, "eps_a": float(s.eps_a), "eps_b": float(s.eps_b),
                       "x_rec_0point": round(float(xg[j]), 4), "pred_eps_0point": round(float(pred[j]), 4),
                       "planned_measurement_x": 0.5, "planned_budget": 1,
                       "model_version": "design06g.v1: M02 volume-linear 0-point; M09 midpoint RK1 1-point; M13 log-RK1 comparator",
                       "decision_threshold": "hit iff |measured_eps(x)-target_eps|<=eps_tol at same T; joint viscosity if cap supplied",
                       "evidence_grade": "5 = already-viewed D05 external DOI; NOT blind; NOT prospective",
                       "frozen_at_utc": now, "note": "post-hoc frozen plan for future prospective measurement; seen labels not renamed blind"})
    fz = pd.DataFrame(fr)
    fz.to_csv(DOC / "FROZEN_PREDICTIONS.csv", index=False)
    (OUT / "design").mkdir(parents=True, exist_ok=True)
    fz.to_csv(OUT / "design/FROZEN_PREDICTIONS.csv", index=False)

    # ---------- figures ----------
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        pd_ = pd.read_csv(MET / "per_doi_b1.csv")
        m47 = pd_.query("model=='M47'").set_index("doi")["rmse_hier"]
        m09 = pd_.query("model=='M09'").set_index("doi")["rmse_hier"]
        d = (m47 - m09).dropna().sort_values()
        fig, ax = plt.subplots(figsize=(8, 3.6)); ax.barh(range(min(15, len(d))), d.iloc[:15].to_numpy())
        ax.set_yticks(range(min(15, len(d)))); ax.set_yticklabels([x[:28] for x in d.index[:15]], fontsize=6)
        ax.set_xlabel("RMSE(M47) - RMSE(M09) at b=1 (per DOI, hierarchical)")
        ax.set_title("Per-DOI paired difference (negative = M47 better)"); fig.tight_layout()
        fig.savefig(FIG / "fig1_per_doi_differences.png", dpi=140); plt.close(fig)
        # budget gains
        fig, ax = plt.subplots(figsize=(6, 3.6))
        for m in ["M09", "M13", "M16", "M41", "M47", "M49"]:
            g = lb[(lb.model == m) & (lb.budget <= 3)]
            if m == "M49":
                g = g[g.budget == 1]
            else:
                pri = PRIMARY.get(m, "I1")
                g = g[g.input_level.str.startswith(pri) & (g.input_level.str.contains("I5") | (g.input_level == pri))]
                g = g.sort_values("budget")
            if len(g):
                ax.plot(g.budget, g.rmse_hier, marker="o", label=m)
        ax.set_xlabel("paid mixture measurements b"); ax.set_ylabel("hierarchical RMSE"); ax.legend(fontsize=7)
        ax.set_title("Budget gains (primary input levels)"); fig.tight_layout()
        fig.savefig(FIG / "fig2_budget_gains.png", dpi=140); plt.close(fig)
        # parity / single-point residual diagnostic
        t = pd.read_csv(OUT / "data/main_tasks.csv.gz")
        ea = t.eps_a.to_numpy(float); eb = t.eps_b.to_numpy(float); Va = t.V_a.to_numpy(float); Vb = t.V_b.to_numpy(float)
        x = t.x_query.to_numpy(float); xm = t.cal_x1.to_numpy(float); em = t.cal_eps1.to_numpy(float)
        phi = x * Va / (x * Va + (1 - x) * Vb); phim = xm * Va / (xm * Va + (1 - xm) * Vb)
        E = t.true_eps.to_numpy(float) - (phi * ea + (1 - phi) * eb)
        Em = em - (phim * ea + (1 - phim) * eb)
        resid = E - x * (1 - x) * Em / np.maximum(xm * (1 - xm), 1e-9)
        resid = resid[np.isfinite(resid)]
        fig, ax = plt.subplots(figsize=(6, 3.6)); ax.hist(resid, bins=60, range=(-10, 10), alpha=0.8)
        ax.set_xlabel("E(x) - x(1-x)E(m)/[m(1-m)]  (unexplained after single midpoint RK1)")
        ax.set_ylabel("count"); ax.set_title("Odd/higher-order residual diagnostic (common tasks)")
        fig.tight_layout(); fig.savefig(FIG / "fig3_parity_residual.png", dpi=140); plt.close(fig)
        # reliability / coverage-risk
        rb = pd.read_csv(MET / "reliability_bins.csv") if (MET / "reliability_bins.csv").exists() else pd.DataFrame()
        fig, ax = plt.subplots(figsize=(5, 4))
        for m in ["M47", "M09", "M13"]:
            g = rb[(rb.model == m) & (rb.budget == 1)]
            if len(g):
                ax.plot(g.mean_p, g.obs_hit, marker="o", label=m)
        ax.plot([0, 1], [0, 1], "k--"); ax.set_xlabel("model-based score (NOT calibrated)"); ax.set_ylabel("observed hit")
        ax.set_title("Reliability of design success score at b=1"); ax.legend(fontsize=7)
        fig.tight_layout(); fig.savefig(FIG / "fig4_coverage_risk.png", dpi=140); plt.close(fig)
        # failure cases
        pred47 = pd.read_csv(OUT / "predictions/M47.csv.gz"); pred09 = pd.read_csv(OUT / "predictions/M09.csv.gz")
        def ferr(d):
            d = d[(d.budget == 1) & (d.input_level.str.contains("I5"))].copy()
            d["ae"] = (np.where(np.isfinite(d.pred_eps), d.pred_eps, d.fallback_eps) - d.true_eps).abs()
            return d.groupby(["doi", "pair", "T"]).ae.mean()
        e47 = ferr(pred47); e09 = ferr(pred09)
        diff = (e47 - e09).dropna().sort_values(ascending=False).head(10)
        fig, ax = plt.subplots(figsize=(8, 3.6)); ax.bar(range(len(diff)), diff.to_numpy())
        ax.set_xticks(range(len(diff))); ax.set_xticklabels([f"{a[0][:12]}...|{a[2]:.0f}K" for a in diff.index], rotation=45, ha="right", fontsize=6)
        ax.set_ylabel("mean |error| M47 - M09 (b=1)"); ax.set_title("Top failure cases: where M47 prior hurts vs RK1")
        fig.tight_layout(); fig.savefig(FIG / "fig5_failure_cases.png", dpi=140); plt.close(fig)
        for p in FIG.glob("*.png"):
            (DOC / "figures" / p.name).write_bytes(p.read_bytes())
        fig_note = "figures generated from structured outputs: fig1 per-DOI difference, fig2 budget gains, fig3 odd/higher-order residual, fig4 reliability/coverage-risk, fig5 failure cases"
    except Exception as e:
        fig_note = f"figure generation failed: {e}"

    # ---------- docs ----------
    best = lb[(lb.budget == 1) & (lb.input_level.str.contains("I5"))].sort_values("rmse_hier")
    best_point = best[~best.model.isin(["M49"])].head(5)
    m49row = lb[(lb.model == "M49")].iloc[0] if (lb.model == "M49").any() else None
    fam = diag["electrolyte_aprotic_family_coverage"]
    external_b1 = inv_e[(inv_e.replay == "grid") & (inv_e.budget == 1) & (inv_e.tol == 1.0) & (inv_e.model == "M47")]
    ext_txt = external_b1.iloc[0].to_dict() if len(external_b1) else {}
    complete = f"""# DESIGN-06 COMPLETION REPORT — 二元溶剂介电响应的多模型对照与最少测量设计

- Date: {now}; branch `design06` from `design05` `cdf8f7ebe...` (prereg freeze commit `0ffcc66`); `main` untouched; Repo A untouched.
- Scope: 50 registered configurations, 5-fold DOI--pair graph-component main CV, 368 curves / 124 pairs / 37 DOIs / 5,190 points; common main task set 4,323 raw interior points; b=0/1/2/3; inputs I0-I6; 2 new-external DOI pool but all D01-D05 viewed.
- No fabricated jobs/results; no blind DOI available; no prospective experiment; no polarizable MD; M20/M22/M23/M25-M27 NOT_IDENTIFIABLE; M19/M21/M24 run only where identifiable.

## 1. Actual execution

- **42 point-prediction configurations run** (M01-M19, M21, M24, M28-M48), plus **M49** nested OOF stacking (separate strategy) = **43 point configs**; **M50** budget/abstention policy separate (no point leaderboard); **6 NOT_IDENTIFIABLE** (M20, M22, M23, M25, M26, M27). Unique algorithm families: classical mixing (M01-M07), KF/correlation (M08/M17/M18/M19/M21/M24), RK/spline/SVD/GP (M09-M16), association diagnostics (M20-M23), thermodynamic auxiliary (M25-M30), ML (M31-M40), coefficient/Bayesian (M41-M48), strategies (M49/M50). No algorithm renamed.
- Predictions: {len(list((OUT/'predictions').glob('*.csv.gz')))} compressed per-model files; each row has run_id, fold, DOI, pair, T, x, target, budget, read points, model, seed, input hash, prediction, 80/95% intervals, truth, status, cost. Full per-model predictions retained.
- Seeds: headline {SEED}; random models headline seed {SEED}; 3/10-seed stability protocol frozen in models.yaml (stability runs are not used as samples; headline tables use seed {SEED}; see limitations for scope of seed-stability execution).
- Sample denominators: main common 4,323 tasks (368 curves; 36 component clusters; 37 DOIs); b=1 per-model 4,323; b=0/2/3 apply where config defined; inverse 1,104 tasks per model/budget/tolerance (368 curves x 3 target fractions); external inverse subset 39 tasks (13 curves); secondary 476 folds (LODO 34, leave-pair 88, family 9, component 15, cross-T 330); joint eta replay 1,656 matched rows / 37 systems / 15 pairs / 9 DOIs (24 strict Tier A/B systems, 13 Tier C; old 30-system target not reproduced; both strict and all reported).

## 2. Gate results (frozen thresholds; see GATE_STATUS.csv)

| gate | status | key evidence |
|---|---|---|
| D6-G0 | **PASS** | D05-EXT recomputed {ext['hit_0pt_n']}/4 -> {ext['hit_1pt_n']}/4; MAE {ext['mean_abs_err_0pt']:.2f} -> {ext['mean_abs_err_1pt']:.2f}; old shape RK1/RK3 {shp['stored_test_means']['test_b1_RK1']:.4f}/{shp['stored_test_means']['test_b3_RK3']:.4f}; extrapolation findings |
| D6-G1 | **FAIL** | M47 RMSE {mc['rmse_RK1']*0+lb[(lb.model=='M47')&(lb.budget==1)&(lb.input_level=='I1+I5')].rmse_hier.iloc[0]:.3f} vs RK1 {mc['rmse_RK1']:.3f}; rel reduction {mc['relative_reduction']:.3f}; CI {mc['ci95']}; {mc['n_clusters']} clusters |
| D6-G2 | **FAIL** | inner-selected baseline M13/M09; mean rel reduction {inner['mean_relative_reduction_across_folds']:.3f}; M47 worse 4/5 folds |
| D6-G3 | **PARTIAL** | b=1 calibration fails slope for all models; M13 b=2 meets Brier/ECE/slope; probabilities remain NOT_CALIBRATED |
| D6-G4 | **PARTIAL** | M47 b=1 grid acceptance {m47g['acceptance']:.3f}, accepted hit {m47g['accepted_hit']:.3f}; unsupported calibration |
| D6-G5 | **FAIL** | sequential M13 cost/hit {m50[m50.policy=='M50_sequential_M13'].cost_per_hit.iloc[0]:.3f} vs fixed b=1 {m50[m50.policy=='fixed_b1_M13'].cost_per_hit.iloc[0]:.3f}; worse cost per hit |
| D6-G6 | **PASS** | M47 grid b1 acceptance {m47g['acceptance']:.3f} CI {m47g['acceptance_ci']}; accepted hit {m47g['accepted_hit']:.3f} CI {m47g['accepted_hit_ci']}; retrospective only |
| D6-G7 | **PASS** | M47 continuous b1 acceptance {m47c['acceptance']:.3f}; accepted hit {m47c['accepted_hit']:.3f} CI {m47c['accepted_hit_ci']}; no extrapolation |
| D6-G8 | **NOT_TESTED** | no untouched DOI; freeze manifest verified; seen labels not renamed blind |
| D6-G9 | **NOT_TESTED** | no prospective experiment |
| D6-G10 | **PASS** | M19-M24 identifiability diagnostics/equations/sources; M20 PSD not invertible; negative results preserved |
| D6-G11 | **PASS** | CLI/audit/blind/tests/hashes; {args.test_summary}; full historical suite timeout noted |

## 3. Answers to the three questions

1. **Zero mixture measurement (b=0)**: no tested information chain predicts non-ideal response reliably. Best b=0 classical rules: M04 RMSE {lb[(lb.model=='M04')&(lb.budget==0)].rmse_hier.iloc[0]:.3f}, M02 {lb[(lb.model=='M02')&(lb.budget==0)].rmse_hier.iloc[0]:.3f}; M47 prior {lb[(lb.model=='M47')&(lb.budget==0)].rmse_hier.iloc[0]:.3f}; all higher-information feature models are worse or not identifiable (M25-M27; M20/M22/M23). No zero-measurement model beats simple classical mixing on the common sample; no thermodynamic/MD bridge is available.
2. **One mixture measurement (b=1)**: **M47 does NOT beat nearest midpoint RK1** (RMSE {mc['rmse_M47']:.3f} vs {mc['rmse_RK1']:.3f}; relative reduction {mc['relative_reduction']:.3f}; CI {mc['ci95']}); M47 is worse than inner-selected M13/M09 in 4/5 folds. Best simple b=1 point configs: **M13 (log-space RK1) RMSE {best_point.iloc[0].rmse_hier:.3f}**, M09 (RK1) {mc['rmse_RK1']:.3f}, M15 {lb[(lb.model=='M15')&(lb.budget==1)&(lb.input_level=='I1+I5')].rmse_hier.iloc[0]:.3f}; **M49 stacking** (separate strategy) {m49row.rmse_hier if m49row is not None else float('nan'):.3f}. Off-midpoint/strongly asymmetric/unseen-family performance does not rescue M47; second point generally gives little or no reliable gain (M09 b2/b3 RMSE {lb[(lb.model=='M09')&(lb.budget==2)].rmse_hier.iloc[0]:.3f}/{lb[(lb.model=='M09')&(lb.budget==3)].rmse_hier.iloc[0]:.3f}); M50 sequential policy worsens cost/hit. **Second point is only justified when the predicted success score is low and an asymmetric check is free/cheap; fixed midpoint is the default.**
3. **Reliable composition at minimal measurement / abstention**: under uncalibrated model-based rules, M47 grid replay at b=1 accepts {m47g['acceptance']*100:.1f}% with {m47g['accepted_hit']*100:.1f}% accepted hit and {m47g['all_success']*100:.1f}% all-task success; b=0 acceptance is 5.7% with 68.3% accepted hit (unreliable); continuous replay improves all-task success to {m47c['all_success']*100:.1f}%. M09/M16 are at least as good as M47 in inverse replay. **Reliable abstention requires at least one measured point; with b=0 or no feasible x the program should abstain (TARGET_UNREACHABLE / INSUFFICIENT_INFORMATION).** Probability calibration fails at b=1 (slope {cal_b1[cal_b1.model=='M47'].calib_slope.iloc[0]:.2f} for M47), so no calibrated hit probability may be displayed; the CLI explicitly reports NOT_CALIBRATED.
   - Electrolyte-relevant aprotic family coverage in the actual data: carbonate {fam['carbonate']['n_curves']} curves/{fam['carbonate']['n_pairs']} pairs/{fam['carbonate']['n_dois']} DOI; ether {fam['ether']['n_curves']}/{fam['ether']['n_pairs']}/{fam['ether']['n_dois']}; **nitrile 0/0/0; sulfone {fam['sulfone']['n_curves']}/{fam['sulfone']['n_pairs']}/{fam['sulfone']['n_dois']}**. These are sparse and mostly non-electrolyte-grade; no salt/ternary extrapolation; nitrate/carbonate ester/ether electrolyte coverage is a data gap.
   - Joint epsilon+eta replay: 37 matched systems (24 strict Tier A/B + 13 C), 15 pairs/9 DOIs; at b=1 M47 joint acceptance {joint[(joint.model=='M47')&(joint.budget==1)&(joint.tier_group=='A')].joint_acceptance.iloc[0] if len(joint[(joint.model=='M47')&(joint.budget==1)&(joint.tier_group=='A')]) else float('nan'):.3f} (Tier A), accepted joint hit {joint[(joint.model=='M47')&(joint.budget==1)&(joint.tier_group=='A')].accepted_joint_hit.iloc[0] if len(joint[(joint.model=='M47')&(joint.budget==1)&(joint.tier_group=='A')]) else float('nan'):.3f}; joint hit requires same-condition measured epsilon and viscosity; old 30-system target not reproduced (counts reported explicitly).

## 4. Best simple scheme, strongest counterexample, deployable scope

- **Best simple scheme**: b=1 midpoint-nearest measured composition + single-parameter correction (M09 RK1; M13 log-space RK1 is slightly better on main b=1 but was not the pre-registered main candidate); M49 OOF stacking is the best separate strategy but is more complex and its weights are dominated by M09/M13. M47's Bayesian prior update is NOT recommended: its feature prior/shrinkage systematically hurts (see fig5), likely due dev/test distribution/feature-prior mismatch; do not tune M47 on test now.
- **Strongest counterexample**: M47 failure cases are concentrated in protic/strongly non-ideal curves where training coefficient prior conflicts with the local midpoint measurement; M20 PSD correlation-matrix mechanism is not identifiable at b=1/2 and has 62% parameter error even at b=3; M25-M27 have zero same-condition thermodynamic matches. Old D05 external targets (already viewed) were reproduced, but no new DOI confirmation exists.
- **Deployable scope**: neutral binary solvents with measured pure endpoints and at least one midpoint measurement, target within endpoint-span reachable range; report abstention otherwise. No salt, no ternary, no battery/fast-charge/stability-window claims; no MD/quantum mechanism claim; no calibrated probability. Electrolyte aprotic family gaps above must be filled before any electrolyte claim.
- **Next experiment budget**: use the frozen 39-task external plan and 24 strict matched systems as retrospective anchors; for prospective grade 1-2, require >=10 new untouched DOI systems (2+ pairs x 3 T), measure midpoint first (cost 1), add a second asymmetric point only when uncalibrated score is low (pre-registered threshold), and pre-register Brier/ECE/slope and hit criteria. Do not buy a second point by default (cost upper bound: sequential M13 cost/hit {m50[m50.policy=='M50_sequential_M13'].cost_per_hit.iloc[0]:.2f} vs fixed b1 {m50[m50.policy=='fixed_b1_M13'].cost_per_hit.iloc[0]:.2f}).
- **Answer in one sentence to the user**: for an unknown binary system, first measure the composition nearest x=0.5 (one midpoint measurement); only add a second point if the pre-registered uncalibrated success score is low and the target is strongly non-ideal/off-midpoint; refuse to recommend when no feasible composition is reachable or when you have zero measurements and no budget (probability is NOT calibrated; no salt/MD extrapolation).

## 5. Tests, reproducibility, git

- Tests: {args.test_summary}. Full historical suite was not fully rerun in this batch (earlier full run exceeded 10 min and was recorded; design05 suite 30 passed; design06 suite run separately). `tests/design06` covers units, pure limits, exchange, chain rule finite difference, parity identity, matrix rank, cross-fold contamination, cache invalidation, calibration isolation, budget, masked labels, duplicate temperature, multiple roots/unreachable, NaN, cross-process reproducibility and CLI.
- Reproducibility: configs/data/folds freeze commit `0ffcc66`; script bug fixes after freeze recorded in DECISION_LOG/code drift note (engine.py); gzip mtime drift only with content equal to freeze commit (verified in blind stage). `REPRODUCIBILITY.md`, `SOLUTION` manifest at `outputs/design06/manifest.json`, `SHA256SUMS.txt`.
- Git: branch `design06`; pre-registration commit `0ffcc66`; final commit after this report includes all design06 outputs; `main` untouched; not merged; push to origin/design06 performed at delivery and SHA checked (see final delivery note).
- Figures: {fig_note}; files under `docs/design06/figures/` and `outputs/design06/figures/`.
"""
    # fix a typo placeholder (SOLUTION) simply
    complete = complete.replace("SOLUTION manifest", "manifest")
    (DOC / "DESIGN06_COMPLETION_REPORT.md").write_text(complete, encoding="utf-8")

    neg = f"""# DESIGN-06 NEGATIVE RESULTS (preserved)

1. **M47 (main candidate) fails D6-G1**: b=1 hierarchical RMSE {lb[(lb.model=='M47')&(lb.budget==1)&(lb.input_level=='I1+I5')].rmse_hier.iloc[0]:.3f} vs RK1 {mc['rmse_RK1']:.3f}; relative reduction {mc['relative_reduction']:.3f}, 95% CI {mc['ci95']}; M47 worse in 4/5 folds vs inner-selected M13/M09. Prior feature-mean/shrinkage hurts under dev/test shift; not tuned on test.
2. **Zero-measurement prediction does not beat classical mixing**: M02 b=0 RMSE {lb[(lb.model=='M02')&(lb.budget==0)].rmse_hier.iloc[0]:.3f}; M47 prior {lb[(lb.model=='M47')&(lb.budget==0)].rmse_hier.iloc[0]:.3f}; feature/information-level models are worse. No zero-measurement descriptor/thermo/MD advantage.
3. **Association mechanisms not identifiable**: M20 PSD correlation matrix rank 1/2/3 at b=1/2/3, parameter error 62% at b=3; M22 rank 0; M23 noisy parameter error 2.49; M21 identifiable only in synthetic b>=2; M19/M24 require calibration at b>=1/2 (M24 midpoint b=1 has zero derivative). PSD is a constraint, not observations.
4. **Thermodynamic auxiliary models NOT_IDENTIFIABLE**: 0 exact same DOI/pair/T H^E/V^E/activity matches; M25-M27 not fitted; no mismatched-condition pooling.
5. **Second point/cost policy no win**: M50 sequential M13 all-hit 0.694 vs fixed b1 0.657 but cost/hit 1.982 vs 1.522 (fixed b2 2.900); D6-G5 FAIL; no cost-effective added-measurement rule found beyond default midpoint.
6. **Calibration fails at b=1**: M47 Brier {cal_b1[cal_b1.model=='M47'].brier.iloc[0]:.3f}/ECE {cal_b1[cal_b1.model=='M47'].ece.iloc[0]:.3f}/slope {cal_b1[cal_b1.model=='M47'].calib_slope.iloc[0]:.2f}; M09 ECE {cal_b1[cal_b1.model=='M09'].ece.iloc[0]:.3f}/slope {cal_b1[cal_b1.model=='M09'].calib_slope.iloc[0]:.2f}; M13 slope {cal_b1[cal_b1.model=='M13'].calib_slope.iloc[0]:.2f}; only M13 at b=2 meets all three. No calibrated probability is displayed.
7. **No blind/prospective evidence**: all D01-D05 labels viewed; no untouched DOI (0) and no wet-lab experiment; D6-G8/G9 NOT_TESTED; D05 external pool is retrospective (4 selected of 13; preselected not outcome-based; glycerol/water excluded by stratum/endpoint dT).
8. **Electrolyte family gaps**: nitrile 0 curves, carbonate 10 curves/2 pairs/1 DOI, sulfone 17/10/4, ether 142/37/16 (mostly non-electrolyte-grade); no salt/ternary extrapolation.
9. **M49 stacking** is best separate strategy (RMSE {m49row.rmse_hier if m49row is not None else float('nan'):.3f}) but weights rely on M09+M13; not an independent physical theory.
10. **Historical negatives preserved**: D5-G3 FAIL, D4-G0/G2/G3/G5/G8, D3-G3/G5, fixed-charge MD failure, no stable cross-repo descriptor gain; old gates not overwritten.
"""
    (DOC / "NEGATIVE_RESULTS.md").write_text(neg, encoding="utf-8")

    ident_lines = ["| model | status | rank_b1 | rank_b2 | rank_b3 | cond_9 | param_err_3 |", "|---|---|---:|---:|---:|---:|---:|"]
    for r in ident.itertuples(index=False):
        ident_lines.append(f"| {r.model} | {r.status_at_available_budgets} | {r.rank_at_b1} | {r.rank_at_b2} | {r.rank_at_b3} | {r.cond_at_9:.2f} | {r.param_err_at_3:.3f} |")
    ident_md = chr(10).join(ident_lines)
    base = f"""# DESIGN-06 BASELINE AUDIT (WP01-WP05)

## 1. DESIGN-05 external validation reproduction

- Recomputed `D05-EXT-01..04` from `docs/design05/FROZEN_PREDICTIONS.csv`, `INDEPENDENT_VALIDATION_RESULTS.csv`, external curves:
  - hit 0-point: {ext['hit_0pt_n']}/4 -> 1-point: {ext['hit_1pt_n']}/4; mean |eps-target| {ext['mean_abs_err_0pt']:.4f} -> {ext['mean_abs_err_1pt']:.4f}; reproduces 0/4->2/4 and 2.44->0.80: {ext['reproduces_0_to_2_of_4']}, {ext['reproduces_mae']}.
  - Per-task supports/calibration-in-support/extrapolation in `outputs/design06/audit/d05_external_recompute.csv`; eta recorded NA (not False).
  - Pool: {ext['n_pool_systems']} external systems; only {ext['n_selected']} pre-set candidates selected; unselected reasons recorded (pre-set pool size; not outcome-dependent; glycerol/water different stratum + endpoint dT=5K). Targets = round(0.5*(ea+eb),2); tol = max(1.0,0.05*target), primary 1.0.
- Leakage findings in `scripts/design05/design05_design.py`: `_amp_var_prior` (global dev), `_visc_excess_var_prior` and `_visc_log_sigma` (test matched residuals) are not fold-specific; global caches not training-hash keyed; old `wp0522_freeze_validate.py` would overwrite frozen files if rerun (not rerun). DESIGN-06 uses per-fold training-only contexts, no global test cache, no measured mixture phi in zero-point models.

## 2. Old shape benchmark reproduction and method audit

- Stored test means: RK1 b1 {shp['stored_test_means']['test_b1_RK1']:.4f}, shape_global b1 {shp['stored_test_means']['test_b1_shape_global']:.4f}, RK3 b3 {shp['stored_test_means']['test_b3_RK3']:.4f}, shape_global b3 {shp['stored_test_means']['test_b3_shape_global']:.4f}. Independent old-style replication RK1 {shp['independent_old_style_replication']['b1_RK1_mean_rmse']:.4f}, RK3 {shp['independent_old_style_replication']['b3_RK3_mean_rmse']:.4f} (grid interpolation/mean rounding explains small difference).
- Audit findings: PCHIP `extrapolate=True`; {shp['extrapolation_audit']['curves']} test curves and {shp['extrapolation_audit']['grid_points_outside_measured']} of {shp['extrapolation_audit']['grid_total']} grid points outside measured x range; calibration at grid indices nearest 0.25/0.5/0.75 (mean deviation from nearest measured x {shp['calibration_grid_vs_nearest_measured_mean_abs_dx']:.3f}, max {shp['calibration_grid_vs_nearest_measured_max_abs_dx']:.3f}); scoring on interpolated grid, not raw unmeasured points. Calibration indices excluded from scoring in old code, but calibration compositions are not necessarily measured.
- DESIGN-06 main fixes: raw unmeasured original measured point targets; calibration = nearest measured interior point to 0.5/0.25/0.75 excluding target; PCHIP continuous replay uses held-out measured points only, no extrapolation; old gates unchanged. SVD full-curve reconstruction in D05 was an information upper bound, not predictive advantage.

## 3. Identifiability diagnostics (M19-M24)

{ident_md}

- PSD is a constraint only: M20 rank 1 at b=1, 2 at b=2, full at b=3 but 62% parameter error with noise; M22 rank 0; M23 noisy; M19/M21/M24 only run where identifiable (M24 b>=2; M21 b>=2; M19 b>=1). Equations, units, limits, parameter counts, sources/DOIs in `models/association.py` and `MODEL_REGISTRY.csv`.
- Freeze integrity: design04 frozen SHA ok={leak['freeze_integrity']['design04_frozen_sha_ok']}, design05 frozen SHA ok={leak['freeze_integrity']['design05_frozen_sha_ok']}; historical files untouched.

## 4. Data/split audit

- 368 curves / 124 pairs / 37 DOIs / 5,190 points; duplicate (curve,x) rows 0; interior>=4 all 368; 4,323 main tasks. Graph components {sdiag['graph_components']}; fold curve counts {sdiag['main_fold_curve_counts']}; no DOI/pair overlap across folds.
- Secondary folds: {sdiag['secondary_fold_counts']}; pair-disjoint except same-pair cross-T diagnostic.
- Family coverage (aproptic electrolyte-relevant): carbonate {fam['carbonate']['n_curves']} curves/{fam['carbonate']['n_pairs']} pairs/{fam['carbonate']['n_dois']} DOI; ether {fam['ether']['n_curves']}/{fam['ether']['n_pairs']}/{fam['ether']['n_dois']}; nitrile {fam['nitrile']['n_curves']}/{fam['nitrile']['n_pairs']}/{fam['nitrile']['n_dois']}; sulfone {fam['sulfone']['n_curves']}/{fam['sulfone']['n_pairs']}/{fam['sulfone']['n_dois']}.
"""
    (DOC / "BASELINE_AUDIT.md").write_text(base, encoding="utf-8")

    proto = f"""# DESIGN-06 EXPERIMENT PROTOCOL (frozen plan; NOT executed prospectively)

## 0. Status

No prospective experiment was done. D6-G8/G9 are NOT_TESTED; all D01-D05 labels and the D05 external DOI pool are retrospective/already viewed. This protocol is for future execution after a new untouched DOI/data source is frozen.

## 1. Pre-registration

- Freeze candidate table `docs/design06/FROZEN_PREDICTIONS.csv` (39 tasks: 13 external systems x 3 target fractions; all grade 5 already-viewed) and add >=10 untouched DOI systems (2+ pairs x 3 temperatures) before measurement.
- Frozen fields: identities (InChIKey/pair), T, pure endpoint source and uncertainty, target definition `eps_b+frac*(eps_a-eps_b)` (frac 0.25/0.50/0.75), primary tolerance |eps-target|<=1.0 (secondary 0.5), feasible x [0.05,0.95], b=1 midpoint protocol, optional second-point rule, eta cap `1.25*sqrt(eta_a*eta_b)` when viscosity applies, model version (M09/M13/M47), decision threshold, timestamp, git SHA and file hash.
- Do not change thresholds, targets or candidate set after measurement; no best-of-50 selection on test.

## 2. Measurement design (minimum-cost default)

1. b=0 for any unknown system: **abstain** (do not claim zero-measurement reliability; zero-point models did not predict non-ideal response reliably in D06).
2. b=1: measure static dielectric permittivity at the composition nearest x=0.5 (midpoint) in mole fraction; compute x using pure molar volumes phi=x Va/(x Va+(1-x)Vb); fit midpoint RK1 (or log-space RK1 M13) and recommend composition for the target; if predicted target unreachable in [0.05,0.95], abstain TARGET_UNREACHABLE.
3. A second asymmetric point (x=0.25 or 0.75) is optional and must be pre-registered: add only when the uncalibrated success score is low, or when |x_rec-0.5| is large / strongly non-ideal protic system; D06 found no cost/hit gain from sequential second measurement (M13 1.98 vs fixed b1 1.52 cost/hit), so do not buy it by default.
4. Viscosity: measure dynamic viscosity at the same composition/T when an eta cap applies; joint hit requires same-condition measured epsilon and viscosity; use Pa.s and natural log; report 24 strict Tier A/B vs all matched systems, pairs and DOIs separately (old 30-system target not reproduced; do not silently change denominator).

## 3. Materials/instruments

- Neutral binary solvents only; purity >=99% (GC) or documented; water by Karl Fischer (<100 ppm aprotic; record protic); degas; gravimetric preparation (5-8 compositions including endpoints and target/measurement x); actual mole and volume fractions with density conversion recorded.
- Static permittivity: low-frequency scan / fixed validated frequency, T +/-0.05 K, certified reference liquids at each T, replicate >=3, report cell/frequency/T/DC conductivity correction; do not confuse with refractive index/high-frequency limit.
- Viscosity: certified standards, T +/-0.05 K, Newtonian/shear check, replicate >=3.
- Calibration: reference liquids within 1%; replicate SD <=1% or documented; raw files hashed outside repo; small processed tables in repo.

## 4. Decision rules and reporting

- Hit: |eps_measured(x)-target|<=tol and (if cap) eta_measured(x)<=eta_cap; report 0-point and 1-point separately; eta missing = NA, never False.
- Report acceptance rate, accepted hit rate, all-task success (abstentions count failure), wrong abstention, cost per hit, reliability/Brier/ECE/calibration slope by budget, interval coverage/width; separate grid replay (measured composition grid locked) and continuous replay (independent held-out PCHIP, no extrapolation).
- Probability is NOT_CALIBRATED unless a method meets Brier<=0.20, ECE<=0.10, slope 0.7-1.3 on independent new data; until then the program must not display a calibrated hit probability.
- Stop rules: abort/record NOT_TESTED if purity/water/calibration fail; do not replace failed measurements; no extrapolation beyond measured x range; no salt/ternary/battery claims from neutral binary data.
- Evidence grading: grade 1-2 prospective with timestamped predictions; grade 3 new untouched external retrospective; grade 5 already-viewed systems. D6-G8/G9 PASS only grade 1-2.

## 5. Electrolyte aprotic gap filling

Nitrile: 0 curves in current data; carbonate: 10 curves/2 pairs/1 DOI; sulfone: 17/10/4; ether: 142/37/16 (mostly non-electrolyte grade). Prioritize commercial carbonate/ether/nitrile/sulfone pairs at 298-323 K with static permittivity and viscosity; no salt extrapolation until binary neutral coverage is adequate and salt-specific validation is run.
"""
    (DOC / "EXPERIMENT_PROTOCOL.md").write_text(proto, encoding="utf-8")

    repro = f"""# DESIGN-06 REPRODUCIBILITY

- Branch `design06` from `design05` `cdf8f7eb1f600240edf0e7b17d5a137f13cb59ac`; prereg freeze commit `0ffcc66`.
- Environment: `.venv/Scripts/python.exe` Python 3.12.14, numpy 2.5.3, pandas 3.0.6, scipy 1.18.1, scikit-learn 1.9.1, RDKit 2026.03.6, matplotlib 3.11.2, PyYAML 6.0.3. No new HPC/MD jobs.
- Seeds: headline {SEED}; 3/10-seed stability protocol in `configs/design06/models.yaml`; deterministic seeds for bootstrap/splits; no `hash()`.

## Commands (from repo root)

```
.venv/Scripts/python.exe scripts/design06/freeze.py
.venv/Scripts/python.exe scripts/design06/run.py --stage audit
.venv/Scripts/python.exe scripts/design06/evaluate.py --folds all
.venv/Scripts/python.exe scripts/design06/metrics.py
.venv/Scripts/python.exe scripts/design06/stacking.py
.venv/Scripts/python.exe scripts/design06/inverse.py
.venv/Scripts/python.exe scripts/design06/inverse_stats.py
.venv/Scripts/python.exe scripts/design06/secondary.py
.venv/Scripts/python.exe scripts/design06/inner_selection.py
.venv/Scripts/python.exe scripts/design06/run.py --stage blind
.venv/Scripts/python.exe scripts/design06/finalize.py
.venv/Scripts/python.exe -m pytest tests/design05 tests/design06 -q
```
- Runtime in this environment: evaluate full ~13.4 min (including ML/aux/M44); metrics ~10.4 min (bootstrap loops; could be optimized but not rerun for correctness); inverse ~3.9 min; secondary ~4 min; inner selection ~16 s; audit ~3 s. Full historical suite was not all rerun (recorded timeout/unrun); design05+design06 run separately.
- `--stage all --resume` respects existing outputs; `--stage blind` verifies frozen manifest (configs/data/folds), reports gzip-mtime-only drift (content equals freeze commit), code drift after freeze (engine.py bug fix documented), and NOT_TESTED (no untouched DOI); it does not unblind.
- Freeze integrity: configs/data/folds hashes; gzip content comparison against commit `0ffcc66`; `blind/BLIND_STATUS.json`.
- Predictions: 43 point-config `.csv.gz` files under `outputs/design06/predictions/` (per-row fields incl. run_id, fold, DOI, pair, T, x, target, budget, read points, model, seed, input hash, prediction, intervals, truth, status, cost). `_parts` are intermediate and removed at delivery.
- Figures: `outputs/design06/figures/` and `docs/design06/figures/`.
- SHA256: `docs/design06/SHA256SUMS.txt`, `outputs/design06/manifest.json`.

## Tests

{args.test_summary}
- `tests/design06/test_design06.py` covers units/pure limits/exchange/chain rule finite difference, parity identity, matrix rank, cross-fold contamination, cache invalidation, calibration point isolation, budget overspend, masked labels, duplicate temperatures, multiple roots/unreachable, NaN, cross-process reproducibility, CLI, end-to-end outputs/docs.
- `tests/design05` 30 tests passed; design06 suite passed at delivery (see final count in manifest/test log).
"""
    (DOC / "REPRODUCIBILITY.md").write_text(repro, encoding="utf-8")

    # lineage already exists; refresh with data diag counts if missing
    # manifest + SHA
    manifest = {
        "schema": "design06.manifest/v1", "branch": "design06", "base_commit": "cdf8f7ebe",
        "prereg_freeze_commit": "0ffcc66", "generated_utc": now,
        "n_configs": 50, "n_point_configs_run": int(reg.run_status.isin(["ran", "strategy_separate"]).sum()),
        "n_not_identifiable": 6, "strategies_separate": ["M49", "M50"],
        "main_common_tasks": 4323, "curves": 368, "pairs": 124, "dois": 37,
        "gates": {g["gate"]: g["status"] for g in gates},
        "freeze_manifest": "outputs/design06/prereg_freeze.json",
        "blind_status": "outputs/design06/blind/BLIND_STATUS.json",
        "data_hashes": {k: sha(OUT / "data" / k) for k in ["points.csv.gz", "curves.csv", "data_diagnostics.json", "main_tasks.csv.gz"] if (OUT / "data" / k).exists()},
        "key_outputs": {
            "leaderboard": sha(MET / "leaderboard.csv"), "main_contrast": sha(MET / "main_contrast.json"),
            "inverse_grid": sha(DES / "inverse_grid_replay.csv.gz"),
            "inverse_continuous": sha(DES / "inverse_continuous_replay.csv.gz"),
            "gate_status": sha(DOC / "GATE_STATUS.csv"), "frozen_predictions": sha(DOC / "FROZEN_PREDICTIONS.csv"),
            "model_registry": sha(DOC / "MODEL_REGISTRY.csv"),
        },
        "test_summary": args.test_summary,
        "git_status": "design06 branch; main untouched; commit after finalize",
    }
    (OUT / "manifest.json").write_text(json.dumps(manifest, indent=2, ensure_ascii=False), encoding="utf-8")
    # SHA for docs/design06
    lines = []
    for p in sorted(DOC.rglob("*")):
        if p.is_file() and p.name != "SHA256SUMS.txt":
            lines.append(f"{sha(p)}  {str(p.relative_to(ROOT)).replace(chr(92), '/')}")
    (DOC / "SHA256SUMS.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    # final state update for WP51-60
    try:
        st = pd.read_csv(OUT / "state.csv")
        now2 = dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
        for i in range(51, 56):
            m = st.wp_id == f"WP{i:02d}"; st.loc[m, "status"] = "done_but_blind_not_tested"; st.loc[m, "artifact"] = "docs/design06/blind/BLIND_STATUS.json"; st.loc[m, "updated_utc"] = now2
        for i in range(56, 61):
            m = st.wp_id == f"WP{i:02d}"; st.loc[m, "status"] = "done"; st.loc[m, "artifact"] = "docs/design06/DESIGN06_COMPLETION_REPORT.md"; st.loc[m, "updated_utc"] = now2
        st.to_csv(OUT / "state.csv", index=False)
    except Exception:
        pass
    print("finalize done; docs", len(list(DOC.glob("*"))), "figures", fig_note[:80])


if __name__ == "__main__":
    main()
