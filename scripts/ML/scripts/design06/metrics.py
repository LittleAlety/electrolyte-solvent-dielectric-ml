#!/usr/bin/env python
"""DESIGN-06: combine prediction parts, compute hierarchical metrics and paired tests."""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
sys.path.insert(0, str(ROOT / "scripts/design06"))
OUT = ROOT / "outputs/design06"
PRED = OUT / "predictions"; PARTS = PRED / "_parts"
MET = OUT / "metrics"; MET.mkdir(parents=True, exist_ok=True)
SEED = 20261218
PRIMARY_INPUT = {
    **{f"M0{i}": "I1" for i in range(1, 9)},
    "M09": "I1", "M10": "I1", "M11": "I1", "M12": "I1", "M13": "I1", "M14": "I1",
    "M15": "I1", "M16": "I1", "M17": "I3", "M18": "I1", "M19": "I3", "M21": "I3", "M24": "I3",
    "M28": "I4", "M29": "I4", "M30": "I4", "M41": "I3", "M42": "I1", "M43": "I3",
    "M44": "I1+I3", "M45": "I3", "M46": "I1", "M47": "I1", "M48": "I3",
    **{f"M{i}": "I3" for i in range(31, 41)},
}


def hier_metric(df):
    """Hierarchical equal-weight MSE over T, pair, DOI; returns dict."""
    d = df.copy()
    d["pred_used"] = np.where(np.isfinite(d.pred_eps), d.pred_eps, d.fallback_eps)
    d["err2"] = (d.pred_used - d.true_eps) ** 2
    per_curve = d.groupby(["doi", "pair", "T", "curve_id"]).err2.mean().rename("mse_curve").reset_index()
    per_pair = per_curve.groupby(["doi", "pair"]).mse_curve.mean().rename("mse_pair").reset_index()
    per_doi = per_pair.groupby("doi").mse_pair.mean().rename("mse_doi").reset_index()
    hier = float(np.sqrt(per_doi.mse_doi.mean())) if len(per_doi) else np.nan
    micro = float(np.sqrt(d.err2.mean())) if len(d) else np.nan
    mae = float((d.pred_used - d.true_eps).abs().mean()) if len(d) else np.nan
    fail = (~np.isfinite(d.pred_eps)).mean() if len(d) else np.nan
    valid = np.isfinite(d.interval_lo80) & np.isfinite(d.interval_hi80)
    cov80 = float(((d.true_eps >= d.interval_lo80) & (d.true_eps <= d.interval_hi80))[valid].mean()) if valid.any() else np.nan
    valid95 = np.isfinite(d.interval_lo95) & np.isfinite(d.interval_hi95)
    cov95 = float(((d.true_eps >= d.interval_lo95) & (d.true_eps <= d.interval_hi95))[valid95].mean()) if valid95.any() else np.nan
    w80 = float((d.interval_hi80 - d.interval_lo80)[valid].mean()) if valid.any() else np.nan
    w95 = float((d.interval_hi95 - d.interval_lo95)[valid95].mean()) if valid95.any() else np.nan
    return {"n_tasks": int(len(d)), "n_fail": int((~np.isfinite(d.pred_eps)).sum()),
            "failure_rate": fail, "rmse_hier": hier, "rmse_micro": micro, "mae": mae,
            "coverage80": cov80, "coverage95": cov95, "mean_width80": w80, "mean_width95": w95}


def task_weights(df):
    """Hierarchical task weights: equal DOI, equal pair within DOI, equal T within pair, equal task within curve."""
    d = df.copy()
    # counts
    n_doi = d.groupby("doi").curve_id.nunique().rename("n_doi")
    n_pair = d.groupby(["doi", "pair"]).curve_id.nunique().rename("n_pair")
    n_Tp = d.groupby(["doi", "pair", "T"]).curve_id.nunique().rename("n_Tinpair")  # number of curves per T? use T groups
    n_tasks_curve = d.groupby("curve_id").size().rename("n_task_curve")
    d = d.join(n_doi, on="doi").join(n_pair, on=["doi", "pair"])
    # number of distinct T per pair
    nt = d.groupby(["doi", "pair"])["T"].transform("nunique")
    d["n_Tpair"] = nt
    d = d.join(n_tasks_curve, on="curve_id")
    d["w"] = 1.0 / (d.n_doi * d.n_pair * d.n_Tpair * d.n_task_curve)
    return d


def bootstrap_ratio(dfA, dfB, cluster_col, nboot=2000, seed=SEED):
    """Paired weighted RMSE relative reduction 1 - sqrt(MSE_A/MSE_B) with cluster bootstrap."""
    a = dfA[["curve_id", "task_id", "err2", "w", cluster_col]].copy()
    b = dfB[["curve_id", "task_id", "err2", "w", cluster_col]].copy()
    m = a.merge(b, on=["curve_id", "task_id", "w", cluster_col], suffixes=("_a", "_b"))
    if len(m) == 0:
        return {}
    m["wa"] = m.w * m.err2_a; m["wb"] = m.w * m.err2_b
    def red(sub):
        mse_a = sub.wa.sum() / sub.w.sum(); mse_b = sub.wb.sum() / sub.w.sum()
        return 1.0 - np.sqrt(mse_a / mse_b) if mse_b > 0 else np.nan, mse_a, mse_b
    r0, msea, mseb = red(m)
    clusters = m[cluster_col].unique()
    rng = np.random.default_rng(seed)
    draws = []
    for _ in range(nboot):
        pick = rng.integers(0, len(clusters), len(clusters))
        sub = pd.concat([m[m[cluster_col] == clusters[i]] for i in pick], ignore_index=True)
        rr, _, _ = red(sub)
        draws.append(rr)
    draws = np.array(draws, float)
    # delete-one-cluster range
    del_vals = []
    for c in clusters:
        rr, _, _ = red(m[m[cluster_col] != c])
        del_vals.append(rr)
    return {"relative_reduction": float(r0), "ci95": [float(np.quantile(draws, 0.025)), float(np.quantile(draws, 0.975))],
            "p_one_sided": float(np.mean(draws <= 0)), "n_clusters": int(len(clusters)),
            "delete_one_min": float(np.nanmin(del_vals)), "delete_one_max": float(np.nanmax(del_vals)),
            "mse_a": float(msea), "mse_b": float(mseb), "n_tasks": int(len(m))}


def main():
    models = [m["id"] for m in yaml.safe_load((ROOT / "configs/design06/models.yaml").read_text(encoding="utf-8"))["models"]]
    leader_rows = []; per_doi_rows = []
    for mid in models:
        parts = sorted(PARTS.glob(f"{mid}_f*.csv.gz"))
        if not parts:
            continue
        frames = []
        for p in parts:
            try:
                frames.append(pd.read_csv(p))
            except Exception as e:
                print("read fail", p, e)
        if not frames:
            continue
        df = pd.concat(frames, ignore_index=True)
        df.to_csv(PRED / f"{mid}.csv.gz", index=False, compression="gzip")
        # leaderboard per input_level x budget
        for (il, b), g in df.groupby(["input_level", "budget"]):
            mm = hier_metric(g)
            mm.update({"model": mid, "input_level": il, "budget": int(b),
                       "mean_cost": float(g.cost.mean())})
            leader_rows.append(mm)
        # per DOI at primary budget b=1 and primary input
        prim = PRIMARY_INPUT.get(mid)
        g1 = df[(df.budget == 1)]
        if prim is not None:
            g1p = g1[g1.input_level == prim + "+I5"]
            if len(g1p) == 0:
                g1p = g1[g1.input_level == prim]
        else:
            g1p = g1
        if len(g1p):
            g1p = task_weights(g1p)
            for doi, g in g1p.groupby("doi"):
                m2 = hier_metric(g)
                m2.update({"model": mid, "doi": doi, "input_level": g1p.input_level.iloc[0]})
                per_doi_rows.append(m2)
    leader = pd.DataFrame(leader_rows)
    leader.to_csv(MET / "leaderboard.csv", index=False)
    pd.DataFrame(per_doi_rows).to_csv(MET / "per_doi_b1.csv", index=False)

    # main contrast M47 vs RK1 at b=1, common tasks
    def load_primary(mid, budget, il=None):
        d = pd.read_csv(PRED / f"{mid}.csv.gz")
        d = d[d.budget == budget]
        if il is not None:
            d = d[d.input_level == il]
        return d
    m47 = load_primary("M47", 1, "I1+I5")
    rk1 = load_primary("M09", 1, "I1+I5")
    if len(m47) and len(rk1):
        folds = pd.read_csv(OUT / "folds/main_folds.csv").set_index("curve_id")[["component"]]
        a = task_weights(m47); b = task_weights(rk1)
        a = a.merge(folds, left_on="curve_id", right_index=True, how="left")
        b = b.merge(folds, left_on="curve_id", right_index=True, how="left")
        a["err2"] = (np.where(np.isfinite(a.pred_eps), a.pred_eps, a.fallback_eps) - a.true_eps) ** 2
        b["err2"] = (np.where(np.isfinite(b.pred_eps), b.pred_eps, b.fallback_eps) - b.true_eps) ** 2
        res = bootstrap_ratio(a, b, "component", nboot=2000, seed=SEED)
        res.update({"contrast": "M47_vs_M09_RK1_b1", "model_a": "M47", "model_b": "M09"})
        # base RMSE for reporting
        m47m = hier_metric(m47); rk1m = hier_metric(rk1)
        res.update({"rmse_M47": m47m["rmse_hier"], "rmse_RK1": rk1m["rmse_hier"],
                    "fail_M47": m47m["failure_rate"], "fail_RK1": rk1m["failure_rate"]})
        (MET / "main_contrast.json").write_text(json.dumps(res, indent=2, ensure_ascii=False), encoding="utf-8")
        # secondary comparisons at b=1 with primary input
        secondary = []
        for mid in ["M01", "M02", "M03", "M04", "M05", "M06", "M07", "M08", "M13", "M14", "M15",
                    "M16", "M17", "M18", "M41", "M42", "M45", "M46"]:
            try:
                g = load_primary(mid, 1)
                if len(g) == 0:
                    continue
                prim = PRIMARY_INPUT.get(mid)
                gg = g[g.input_level == prim + "+I5"] if prim else g
                if len(gg) == 0:
                    continue
                c = task_weights(gg).merge(folds, left_on="curve_id", right_index=True, how="left")
                c["err2"] = (np.where(np.isfinite(c.pred_eps), c.pred_eps, c.fallback_eps) - c.true_eps) ** 2
                rr = bootstrap_ratio(a, c, "component", nboot=1000, seed=SEED + 1)
                rr.update({"baseline": mid, "baseline_input_level": gg.input_level.iloc[0],
                           "rmse_M47": m47m["rmse_hier"],
                           "rmse_baseline": hier_metric(gg)["rmse_hier"]})
                secondary.append(rr)
            except Exception as e:
                print("secondary fail", mid, e)
        if secondary:
            sec = pd.DataFrame(secondary)
            # Holm correction on one-sided p-values
            sec = sec.sort_values("p_one_sided").reset_index(drop=True)
            m = len(sec); adj = []
            running = 0.0
            for i, p in enumerate(sec.p_one_sided):
                val = min(1.0, (m - i) * p)
                running = max(running, val)
                adj.append(running)
            sec["p_holm"] = adj
            sec.to_csv(MET / "secondary_contrasts_holm.csv", index=False)
    print("metrics done; models", len(leader.model.unique()) if len(leader) else 0,
          "leaderboard rows", len(leader))


if __name__ == "__main__":
    main()
