#!/usr/bin/env python
"""DESIGN-06 inner-fold selection of strongest same-budget baseline (nested, training-only)."""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
sys.path.insert(0, str(ROOT / "scripts/design06"))
import data as D  # noqa: E402
from models import engine as EN, mixing as MX, coefficient as CO  # noqa: E402
OUT = ROOT / "outputs/design06"; MET = OUT / "metrics"
SEED = 20261218
SHORTLIST = ["M01", "M02", "M03", "M04", "M05", "M06", "M07", "M08", "M09", "M13", "M14", "M15", "M16", "M17", "M18", "M41"]
PRIM = {"M01": "I1", "M02": "I1", "M03": "I1", "M04": "I1", "M05": "I1", "M06": "I1", "M07": "I1",
        "M08": "I1", "M09": "I1", "M13": "I1", "M14": "I1", "M15": "I1", "M16": "I1", "M17": "I3",
        "M18": "I1", "M41": "I3"}


def hier_mse(tasks, pred):
    d = tasks[["doi", "pair_key", "T", "curve_id", "true_eps"]].copy()
    d["err2"] = (np.asarray(pred, float) - d.true_eps.to_numpy(float)) ** 2
    d = d[np.isfinite(d.err2)]
    c = d.groupby(["doi", "pair_key", "T", "curve_id"]).err2.mean()
    p = c.groupby(level=[0, 1]).mean()
    dd = p.groupby(level=0).mean()
    return float(dd.mean())


def fast_boot(a, b, nboot=2000, seed=SEED):
    # a,b: merged DataFrames with w, err2_a, err2_b, component
    m = a.merge(b, on=["task_id", "w", "component"], suffixes=("_a", "_b"))
    m["sa"] = m.w * m.err2_a; m["sb"] = m.w * m.err2_b
    g = m.groupby("component")[["sa", "sb", "w"]].sum().to_numpy(float)
    def red(rows):
        sa = rows[:, 0].sum(); sb = rows[:, 1].sum(); w = rows[:, 2].sum()
        if sb <= 0 or w <= 0:
            return np.nan
        return 1 - np.sqrt((sa / w) / (sb / w))
    r0 = red(g)
    rng = np.random.default_rng(seed)
    draws = []
    for _ in range(nboot):
        pick = rng.integers(0, len(g), len(g))
        draws.append(red(g[pick]))
    return {"relative_reduction": float(r0), "ci95": [float(np.quantile(draws, 0.025)), float(np.quantile(draws, 0.975))],
            "n_clusters": int(len(g)), "delete_one_min": float(np.nanmin([red(np.delete(g, i, axis=0)) for i in range(len(g))])),
            "delete_one_max": float(np.nanmax([red(np.delete(g, i, axis=0)) for i in range(len(g))]))}


def main():
    curves, pts, aux, visc, diag = D.load_curves()
    folds = pd.read_csv(OUT / "folds/main_folds.csv").set_index("curve_id")
    tasks_all = pd.read_csv(OUT / "data/main_tasks.csv.gz")
    choices = []
    for k in range(5):
        test_ids = set(folds[folds.fold == k].index)
        tc = curves[curves.curve_id.isin(test_ids)]
        train = curves[(~curves.curve_id.isin(test_ids)) & (~curves.pair_key.isin(set(tc.pair_key)))].copy()
        train["fold"] = train.curve_id.map(folds.fold)
        train["component"] = train.curve_id.map(folds.component)
        # split training components to 3 inner folds
        comp = train.component.to_numpy(); size = pd.Series(comp).value_counts().to_dict()
        roots = sorted(size, key=lambda c: (-size[c], str(c)))
        load = [0, 0, 0]; rc = {}
        for c in roots:
            j = int(np.argmin(load)); rc[c] = j; load[j] += size[c]
        train["inner"] = [rc[c] for c in comp]
        fold_scores = {m: [] for m in SHORTLIST}
        for j in range(3):
            itr = train[train.inner != j]; ite = train[train.inner == j]
            itr_pts = pts[pts.curve_id.isin(set(itr.curve_id))]
            ctx = EN.build_context_light(itr, itr_pts, curves, seed=SEED)
            tte = tasks_all[tasks_all.curve_id.isin(set(ite.curve_id))].copy()
            if not len(tte):
                continue
            for m in SHORTLIST:
                if m == "M41":
                    pred, sd, info = CO.predict_coeff_model("M41", tte, ctx, 1)
                else:
                    pred, sd, st = EN.predict_physical(m, tte, ctx, 1)
                pred = np.where(np.isfinite(pred), pred, MX.fref_vol(tte.x_query.to_numpy(float), tte.V_a.to_numpy(float), tte.V_b.to_numpy(float), tte.eps_a.to_numpy(float), tte.eps_b.to_numpy(float)))
                fold_scores[m].append(hier_mse(tte, pred))
        means = {m: float(np.mean(v)) for m, v in fold_scores.items() if v}
        chosen = min(means, key=means.get)
        choices.append({"fold": k, "chosen_baseline": chosen, "inner_rmse": means,
                        "inner_n_folds": 3})
        print(f"fold {k} chosen {chosen} rmse {means[chosen]:.4f}", flush=True)
    rows = [{"fold": c["fold"], "chosen_baseline": c["chosen_baseline"],
             "inner_rmse_chosen": c["inner_rmse"][c["chosen_baseline"]],
             **{f"inner_rmse_{m}": c["inner_rmse"].get(m) for m in SHORTLIST}} for c in choices]
    pd.DataFrame(rows).to_csv(MET / "inner_selected_baseline.csv", index=False)
    # outer contrast: M47 vs each fold's chosen baseline (common tasks; choose baseline predictions)
    m47 = pd.read_csv(OUT / "predictions/M47.csv.gz")
    m47 = m47[(m47.budget == 1) & (m47.input_level == "I1+I5")].copy()
    m47 = m47.merge(folds[["component"]], left_on="curve_id", right_index=True, how="left")
    m47["fallback_eps"] = m47.fallback_eps
    m47["pred_used"] = np.where(np.isfinite(m47.pred_eps), m47.pred_eps, m47.fallback_eps)
    m47["err2"] = (m47.pred_used - m47.true_eps) ** 2
    # task weights via metrics logic (reimplement)
    tmp = m47[["doi", "pair", "T", "curve_id"]].drop_duplicates()
    tmp["pair_key"] = tmp.doi + "|" + tmp["pair"]
    cnt_doi = tmp.groupby("doi").curve_id.nunique().to_dict()
    cnt_pair = tmp.groupby(["doi", "pair"]).curve_id.nunique().to_dict()
    cnt_Tpair = tmp.groupby(["doi", "pair"])["T"].nunique().to_dict()
    cnt_curve = m47.groupby("curve_id").size().to_dict()
    m47["w"] = [1.0 / (cnt_doi[d] * cnt_pair[(d, p)] * cnt_Tpair[(d, p)] * cnt_curve[c])
                for d, p, c in zip(m47.doi, m47["pair"], m47.curve_id)]
    contrasts = []
    for c in rows:
        base = c["chosen_baseline"]
        bdf = pd.read_csv(OUT / f"predictions/{base}.csv.gz")
        bdf = bdf[(bdf.budget == 1)]
        il = PRIM[base] + "+I5"
        bdf = bdf[bdf.input_level == il]
        if not len(bdf):
            continue
        bdf = bdf.merge(folds[["component"]], left_on="curve_id", right_index=True, how="left")
        bdf["pred_used"] = np.where(np.isfinite(bdf.pred_eps), bdf.pred_eps, bdf.fallback_eps)
        bdf["err2"] = (bdf.pred_used - bdf.true_eps) ** 2
        sub47 = m47[m47.fold == c["fold"]].copy()
        subb = bdf[bdf.fold == c["fold"]].copy()
        # recompute weights within fold tasks to match task weighting? use global weights m47 and bdf
        subb["w"] = [1.0 / (cnt_doi[d] * cnt_pair[(d, p)] * cnt_Tpair[(d, p)] * cnt_curve[cu])
                     for d, p, cu in zip(subb.doi, subb["pair"], subb.curve_id)]
        r = fast_boot(sub47, subb, nboot=2000, seed=SEED)
        r.update({"fold": c["fold"], "baseline": base, "rmse_M47": float(np.sqrt(np.average(sub47.err2, weights=sub47.w))),
                  "rmse_baseline": float(np.sqrt(np.average(subb.err2, weights=subb.w)))})
        contrasts.append(r)
    pd.DataFrame(contrasts).to_csv(MET / "M47_vs_inner_selected_baseline.csv", index=False)
    # aggregate report (descriptive mean of fold reductions)
    if contrasts:
        agg = {"mean_relative_reduction_across_folds": float(np.mean([r["relative_reduction"] for r in contrasts])),
               "folds": contrasts,
               "note": "per-fold nested selection; no test-set tuning; M47 primary input I1+I5; baseline primary input per registry"}
        (MET / "M47_vs_inner_selected_baseline_summary.json").write_text(json.dumps(agg, indent=2, ensure_ascii=False), encoding="utf-8")
        print(json.dumps(agg, indent=1)[:800])


if __name__ == "__main__":
    main()
