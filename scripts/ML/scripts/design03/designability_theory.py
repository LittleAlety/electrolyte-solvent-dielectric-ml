#!/usr/bin/env python
"""DESIGN-03C: physics-sufficiency and designability theory.

Builds design-time (pre-design) risk features for each frozen task, then evaluates
whether they predict design failure on the independent test set:
  H301: inverse sensitivity (|F_x|, contrast) + endpoint uncertainty determine risk
  H303: design-time-only risk score predicts failure (AUC / risk-coverage)
  H304: selective rejection improves hit rate at fixed coverage

Design-time features (no target-curve labels):
  - endpoint contrast |eps1-eps2|, relative |ln(e1/e2)|
  - endpoint uncertainty proxies: CRAFT/M0 endpoint errors where available (S0)
  - model disagreement: spread among mole/Licht/Looyenga predictions at x_rec
  - curvature proxy: |F_x| at x_rec (computed from endpoints only)
  - HBD / stratum / temperature band
  - distance to training (max Tanimoto to n=79 training set)
  - target position relative to endpoints (interpolation vs extrapolation)
  - rule spread in x_rec

Outcome: hit (budget 0, S1 experimental endpoints) and failure = not hit.

Outputs: outputs/design03/{designability_scores.csv, risk_coverage_curves.csv,
  information_level_ablation.csv, minimum_information_map.csv, designability_summary.json}
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs
from rdkit.Chem import AllChem

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OUT = ROOT / "outputs/design03"
IN01 = ROOT / "outputs/design01"
sys.path.insert(0, str(ROOT / "scripts/design01"))
from mix_utils import rules  # noqa: E402


def tanimoto_to_train():
    tr = pd.read_csv(ROOT / "outputs/innovation/innov2/innov2_expanded_g_eff.csv")
    die = pd.read_csv(ROOT / "data/dielectric_v04.csv").drop_duplicates("inchikey").set_index("inchikey")
    smis = [s for s in tr.inchikey.map(die.smiles).dropna().tolist()]
    fps = [AllChem.GetMorganFingerprintAsBitVect(Chem.MolFromSmiles(s), 2, nBits=2048)
           for s in smis if Chem.MolFromSmiles(s) is not None]
    return fps


def main():
    t = pd.read_csv(IN01 / "independent_mixture_testset.csv")
    t["group"] = t.doi + "|" + t.pair + "|" + t["T"].astype(str)
    tasks = pd.read_csv(IN01 / "inverse_design_tasks.csv")
    tasks = tasks[tasks.budget_measurements == 0].copy()
    craft = json.loads((IN01 / "testset_endpoint_craft_predictions.json").read_text(encoding="utf-8"))
    m0 = json.loads((IN01 / "testset_endpoint_m0_predictions.json").read_text(encoding="utf-8"))
    train_fps = tanimoto_to_train()
    smi = json.loads((IN01 / "testset_endpoint_smiles.json").read_text(encoding="utf-8"))
    max_sim = {}
    for ik, s in smi.items():
        m = Chem.MolFromSmiles(s)
        if m is None:
            max_sim[ik] = None
            continue
        fp = AllChem.GetMorganFingerprintAsBitVect(m, 2, nBits=2048)
        sims = DataStructs.BulkTanimotoSimilarity(fp, train_fps)
        max_sim[ik] = float(max(sims)) if sims else None

    gdata = {}
    for g, sub in t.groupby("group"):
        sub = sub.sort_values("x1")
        gdata[g] = {"e1": float(sub.eps1.iloc[0]), "e2": float(sub.eps2.iloc[0]),
                    "vm1": float(sub.mw1.iloc[0] / sub.rho1.iloc[0]),
                    "vm2": float(sub.mw2.iloc[0] / sub.rho2.iloc[0]),
                    "x": sub.x1.to_numpy(), "y": sub.epsilon_meas.to_numpy(),
                    "stratum": sub.stratum.iloc[0]}

    rows = []
    for _, task in tasks.iterrows():
        g = task.group; d = gdata[g]
        e1, e2, vm1, vm2 = d["e1"], d["e2"], d["vm1"], d["vm2"]
        xg = np.linspace(0.10, 0.90, 801)
        phig = xg * vm1 / (xg * vm1 + (1 - xg) * vm2)
        rr = rules(xg, phig, e1, e2)
        arr = rr["looyenga"]
        j = int(np.argmin(np.abs(arr - task.eps_target_center)))
        xrec = float(xg[j])
        # model disagreement at x_rec
        spread = float(max(rr[k][j] for k in ("mole_linear", "lichtenecker", "looyenga")) -
                       min(rr[k][j] for k in ("mole_linear", "lichtenecker", "looyenga")))
        # slope F_x (Looyenga)
        y0 = float(arr[j])
        y23 = y0 ** (2 / 3)
        fx = 3 * y23 * (e1 ** (1 / 3) - e2 ** (1 / 3))
        # rule spread in x_rec
        xs = []
        for k in ("mole_linear", "lichtenecker", "looyenga"):
            jj = int(np.argmin(np.abs(rr[k] - task.eps_target_center)))
            xs.append(float(xg[jj]))
        # design-time endpoint uncertainty proxies: CRAFT/M0 endpoint error vs measured (S0)
        ce1 = craft.get(task.ik1, {}).get("epsilon_craft"); ce2 = craft.get(task.ik2, {}).get("epsilon_craft")
        me1 = m0.get(task.ik1); me2 = m0.get(task.ik2)
        craft_end_err = None
        if ce1 and ce2:
            craft_end_err = float(0.5 * (abs(ce1 - e1) + abs(ce2 - e2)))
        m0_end_err = None
        if me1 and me2:
            m0_end_err = float(0.5 * (abs(me1 - e1) + abs(me2 - e2)))
        # interpolation position: target between endpoints?
        eps_lo, eps_hi = min(e1, e2), max(e1, e2)
        interp_pos = float((task.eps_target_center - eps_lo) / max(eps_hi - eps_lo, 1e-9))
        # actual outcome (S1 Looyenga, budget 0) from DESIGN-01.1 results
        rows.append({
            "task_id": task.task_id, "group": g, "doi": task.doi, "pair": task.pair,
            "stratum": task.stratum, "half_width_tier": task.half_width_tier,
            "x_star": float(task.x_star), "eps_target": float(task.eps_target_center),
            "eps1": e1, "eps2": e2,
            "contrast_abs": abs(e1 - e2), "contrast_rel": abs(np.log(e1 / e2)),
            "F_x": abs(float(fx)), "model_spread": spread, "rule_spread_x": max(xs) - min(xs),
            "craft_endpoint_err": craft_end_err, "m0_endpoint_err": m0_end_err,
            "max_tanimoto_train": float(np.mean([max_sim.get(task.ik1, np.nan),
                                                 max_sim.get(task.ik2, np.nan)])),
            "interp_position": interp_pos,
            "in_range": bool(eps_lo <= task.eps_target_center <= eps_hi),
        })
    df = pd.DataFrame(rows)

    # actual outcomes from design_benchmark_results (budget 0, S1_looyenga)
    res = pd.read_csv(IN01 / "design_benchmark_results.csv")
    res = res[(res.budget == 0) & (res.method == "S1_looyenga")][["task_id", "hit", "abs_dev"]]
    df = df.merge(res, on="task_id", how="left")
    df["fail"] = ~df.hit.astype(bool)
    df.to_csv(OUT / "designability_scores.csv", index=False)

    # ---- risk score: design-time only ----
    # simple normalized risk score combining contrast, model spread, rule spread, endpoint error proxy
    def z(s):
        s = pd.to_numeric(s, errors="coerce")
        return (s - s.mean()) / (s.std() + 1e-12)
    df["risk_score"] = (z(-df["F_x"]) + z(df["model_spread"]) + z(df["rule_spread_x"]) +
                        z(df["contrast_rel"])) / 4.0
    # AUC (design-time risk vs fail)
    from sklearn.metrics import roc_auc_score
    ok = df.risk_score.notna() & df.fail.notna()
    auc = float(roc_auc_score(df.loc[ok, "fail"], df.loc[ok, "risk_score"]))

    # risk-coverage curve
    cov_rows = []
    for frac in np.linspace(1.0, 0.1, 19):
        keep = int(round(frac * len(df)))
        sub = df.nsmallest(keep, "risk_score")
        cov_rows.append({"coverage": round(frac, 2), "n_keep": keep,
                         "hit_rate": float(sub.hit.mean()),
                         "fail_rate": float(sub.fail.mean())})
    cov = pd.DataFrame(cov_rows)
    cov.to_csv(OUT / "risk_coverage_curves.csv", index=False)

    # information-level ablation: use only subsets of features
    abl = []
    for name, cols in [
            ("endpoint_contrast_only", ["contrast_rel"]),
            ("sensitivity_only", ["F_x"]),
            ("disagreement_only", ["model_spread", "rule_spread_x"]),
            ("endpoint_error_proxy", ["craft_endpoint_err", "m0_endpoint_err"]),
            ("domain_only", ["max_tanimoto_train"]),
            ("all_design_time", ["F_x", "model_spread", "rule_spread_x", "contrast_rel",
                                 "craft_endpoint_err", "m0_endpoint_err", "max_tanimoto_train"])]:
        sub = df[cols].apply(pd.to_numeric, errors="coerce")
        sc = sub.apply(lambda s: z(s)).sum(axis=1)
        m = sc.notna() & df.fail.notna()
        a = float(roc_auc_score(df.loc[m, "fail"], sc[m])) if m.sum() > 10 else None
        abl.append({"feature_set": name, "n": int(m.sum()), "auc": a})
    abl_df = pd.DataFrame(abl)
    abl_df.to_csv(OUT / "information_level_ablation.csv", index=False)

    # minimum information map: per stratum, what is the AUC of the design-time score
    minmap = []
    for s, g in df.groupby("stratum"):
        m = g.risk_score.notna() & g.fail.notna()
        a = float(roc_auc_score(g.loc[m, "fail"], g.loc[m, "risk_score"])) if m.sum() > 10 else None
        minmap.append({"stratum": s, "n": int(m.sum()), "auc": a,
                       "hit_rate": float(g.hit.mean()),
                       "endpoint_err_median": float(g.m0_endpoint_err.median()) if g.m0_endpoint_err.notna().any() else None})
    pd.DataFrame(minmap).to_csv(OUT / "minimum_information_map.csv", index=False)

    summary = {"schema": "design03c.designability/v1",
               "n_tasks": int(len(df)),
               "hit_rate": float(df.hit.mean()),
               "risk_score_auc": auc,
               "risk_coverage": cov.to_dict(orient="records"),
               "ablation": abl,
               "minimum_information_map": minmap}
    (OUT / "designability_summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False),
                                                   encoding="utf-8")
    print("hit rate", round(df.hit.mean(), 3), "AUC", round(auc, 3))
    print(cov.to_string())
    print(abl_df.to_string())
    print(pd.DataFrame(minmap).to_string())


if __name__ == "__main__":
    main()
