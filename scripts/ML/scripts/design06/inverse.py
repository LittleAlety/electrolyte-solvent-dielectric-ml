#!/usr/bin/env python
"""DESIGN-06 inverse design replay, abstention, calibration, cost and M50 budget policy."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.interpolate import PchipInterpolator
from scipy.stats import norm

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
sys.path.insert(0, str(ROOT / "scripts/design06"))
import data as D  # noqa: E402
from models import mixing as MX, engine as EN, coefficient as CO  # noqa: E402

OUT = ROOT / "outputs/design06"
DES = OUT / "design"; DES.mkdir(parents=True, exist_ok=True)
MET = OUT / "metrics"; MET.mkdir(parents=True, exist_ok=True)
SEED = 20261218
MODELS = ["M02", "M04", "M09", "M13", "M16", "M47"]
CONT_MODELS = ["M02", "M09", "M13", "M16", "M47"]
FRACS = [0.25, 0.50, 0.75]
TOLS = [1.0, 0.5]
Z80 = 1.2815515655446004


def static_row(curve_row):
    return {
        "curve_id": curve_row["curve_id"], "x_query": 0.5,
        "eps_a": float(curve_row["eps_a"]), "eps_b": float(curve_row["eps_b"]),
        "V_a": float(curve_row["V_a"]), "V_b": float(curve_row["V_b"]),
        "T": float(curve_row["T"]), "mu_a_D": float(curve_row.get("mu_a_D", np.nan)),
        "mu_b_D": float(curve_row.get("mu_b_D", np.nan)), "pair_key": curve_row.get("pair_key", ""),
        "stratum": curve_row.get("stratum", ""), "hbd_sum": float(curve_row.get("hbd_sum", 0.0)),
        "is_water": float(curve_row.get("is_water", 0.0)),
    }


def predict_many(model, curve_row, xs, cal_x, cal_e, ctx, budget, pair_key=None):
    xs = np.asarray(xs, float)
    n = len(xs)
    base = static_row(curve_row)
    tasks = pd.DataFrame([base] * n)
    tasks["x_query"] = xs
    tasks["curve_id"] = curve_row["curve_id"]
    if pair_key is not None:
        tasks["pair_key"] = pair_key
    for k in (1, 2, 3):
        tasks[f"cal_x{k}"] = cal_x[k - 1] if k <= len(cal_x) else np.nan
        tasks[f"cal_eps{k}"] = cal_e[k - 1] if k <= len(cal_e) else np.nan
    tasks["task_id"] = [f"{curve_row['curve_id']}|inv|x={x:.6f}" for x in xs]
    tasks["true_eps"] = np.nan
    tasks["doi"] = curve_row.get("doi", ""); tasks["pair_key"] = tasks.pair_key
    tasks["stratum"] = curve_row.get("stratum", ""); tasks["split_origin"] = curve_row.get("split_origin", "")
    if model == "M47":
        pred, sd, info = CO.predict_coeff_model("M47", tasks, ctx, budget)
        return pred, sd
    pred, sd, status = EN.predict_physical(model, tasks, ctx, budget)
    return pred, sd


def p_hit(margin, sd, tol):
    sd = np.maximum(np.asarray(sd, float), 1e-9)
    margin = np.asarray(margin, float)
    return norm.cdf((tol - margin) / sd) - norm.cdf((-tol - margin) / sd)


def choose_cal(x_int, eps_int, budget):
    order = [0.5, 0.25, 0.75]
    avail = list(range(len(x_int)))
    cal = []
    for target in order[:budget]:
        if not avail:
            break
        j = min(avail, key=lambda i: (abs(x_int[i] - target), x_int[i]))
        cal.append(j); avail.remove(j)
    return cal, [i for i in range(len(x_int)) if i not in cal]


def main():
    curves, pts, aux, visc, diag = D.load_curves()
    folds = pd.read_csv(OUT / "folds/main_folds.csv")
    fmap = folds.set_index("curve_id")
    cp = pts[pts.interior == 1]
    # attach full static fields to curves
    cfull = curves.copy()
    if "hbd_sum" not in cfull.columns:
        cfull["hbd_sum"] = 0.0
    cfull["fold"] = cfull.curve_id.map(fmap.fold)
    cfull["component"] = cfull.curve_id.map(fmap.component)
    # contexts per fold (light)
    ctx_by_fold = {}
    for k in range(5):
        test_ids = set(folds[folds.fold == k].curve_id)
        tc = cfull[cfull.curve_id.isin(test_ids)]
        train = cfull[(~cfull.curve_id.isin(test_ids)) & (~cfull.pair_key.isin(set(tc.pair_key)))]
        tpts = pts[pts.curve_id.isin(set(train.curve_id))]
        ctx_by_fold[k] = EN.build_context_light(train, tpts, curves, seed=SEED)
    grid_rows = []
    cont_rows = []
    curv_by_id = cfull.set_index("curve_id")
    for k in range(5):
        ctx = ctx_by_fold[k]
        test_curves = cfull[cfull.fold == k]
        for cr in test_curves.itertuples(index=False):
            cid = cr.curve_id
            g = cp[cp.curve_id == cid].sort_values("x")
            x_int = g.x.to_numpy(float); eps_int = g.eps_meas.to_numpy(float)
            if len(x_int) < 4:
                continue
            crd = cr._asdict()
            # ensure static defaults
            crd["hbd_sum"] = float(getattr(cr, "hbd_sum", 0.0) if np.isfinite(getattr(cr, "hbd_sum", np.nan)) else 0.0)
            for b in range(4):
                cal_idx, cand_idx = choose_cal(x_int, eps_int, b)
                cal_x = [x_int[i] for i in cal_idx]; cal_e = [eps_int[i] for i in cal_idx]
                if len(cand_idx) == 0:
                    continue
                xc = x_int[cand_idx]; ec = eps_int[cand_idx]
                for model in MODELS:
                    if model == "M13" and b == 0:
                        continue
                    if model == "M47" and b == 0:
                        pass
                    pred, sd = predict_many(model, crd, xc, cal_x, cal_e, ctx, b)
                    sd = np.where(np.isfinite(sd), sd, 1.0)
                    # target fractions
                    for frac in FRACS:
                        target = float(crd["eps_b"] + frac * (crd["eps_a"] - crd["eps_b"]))
                        margin_all = np.abs(pred - target)
                        jbest = int(np.argmin(margin_all))
                        xstar = float(xc[jbest]); margin = float(margin_all[jbest]); sdv = float(sd[jbest])
                        truev = float(ec[jbest])
                        for tol in TOLS:
                            p = float(p_hit(margin, sdv, tol))
                            accepted = bool(p >= 0.5)
                            if margin > tol:
                                reason = "TARGET_UNREACHABLE"
                            elif not accepted:
                                reason = "INSUFFICIENT_INFORMATION"
                            else:
                                reason = ""
                            truth_hit = bool(abs(truev - target) <= tol)
                            oracle_hit = bool(np.any(np.abs(ec - target) <= tol))
                            grid_rows.append({
                                "fold": k, "curve_id": cid, "doi": crd.get("doi", ""), "pair": crd.get("pair_key", ""),
                                "T": float(crd["T"]), "stratum": crd.get("stratum", ""),
                                "split_origin": crd.get("split_origin", ""), "component": crd.get("component", ""),
                                "model": model, "budget": b, "frac": frac, "tol": tol, "x_star": xstar,
                                "pred_eps": float(pred[jbest]), "sd": sdv, "margin": margin,
                                "p_success": p, "accepted": accepted, "abstain_reason": reason,
                                "true_eps": truev, "hit": bool(accepted and truth_hit),
                                "accepted_hit": truth_hit if accepted else None,
                                "oracle_grid_hit": oracle_hit, "wrong_abstention": bool((not accepted) and oracle_hit),
                                "cal_x": ";".join(f"{x:.4f}" for x in cal_x),
                                "cal_eps": ";".join(f"{e:.4f}" for e in cal_e),
                                "grid_size": int(len(xc)), "x_min": float(xc.min()), "x_max": float(xc.max()),
                                "cost": float(b), "x_design": 0.5 if b >= 1 else np.nan,
                                "n_cal": b,
                            })
                # continuous replay only b=0,1 for selected models
                if b in (0, 1):
                    held = x_int[cand_idx]  # held-out measured points (no calibration)
                    if len(held) < 2:
                        continue
                    xg = np.round(np.arange(0.05, 0.951, 0.01), 6)
                    for model in CONT_MODELS:
                        if model == "M13" and b == 0:
                            continue
                        pred, sd = predict_many(model, crd, xg, cal_x, cal_e, ctx, b)
                        sd = np.where(np.isfinite(sd), sd, 1.0)
                        # true PCHIP on held-out measured points excluding calibration, no extrapolation
                        try:
                            pin = PchipInterpolator(held, eps_int[cand_idx], extrapolate=False)
                        except Exception:
                            pin = None
                        # oracle hit on dense held-out range
                        if pin is not None and held.max() > held.min():
                            xtrue = np.linspace(held.min(), held.max(), 401)
                            ytrue = pin(xtrue)
                        else:
                            xtrue = np.array([]); ytrue = np.array([])
                        for frac in FRACS:
                            target = float(crd["eps_b"] + frac * (crd["eps_a"] - crd["eps_b"]))
                            jbest = int(np.argmin(np.abs(pred - target)))
                            xstar = float(xg[jbest]); margin = float(abs(pred[jbest] - target)); sdv = float(sd[jbest])
                            inrange = bool(held.min() <= xstar <= held.max())
                            if not inrange:
                                truev = np.nan
                            else:
                                try:
                                    truev = float(pin(xstar))
                                except Exception:
                                    truev = np.nan
                            for tol in TOLS:
                                oracle_hit = bool(len(ytrue) and np.any(np.abs(ytrue - target) <= tol))
                                p = float(p_hit(margin, sdv, tol)) if inrange else 0.0
                                accepted = bool(inrange and p >= 0.5)
                                if not inrange:
                                    reason = "NO_EXTRAPOLATION"
                                elif margin > tol:
                                    reason = "TARGET_UNREACHABLE"
                                elif not accepted:
                                    reason = "INSUFFICIENT_INFORMATION"
                                else:
                                    reason = ""
                                truth_hit = bool(np.isfinite(truev) and abs(truev - target) <= tol)
                                cont_rows.append({
                                    "fold": k, "curve_id": cid, "doi": crd.get("doi", ""), "pair": crd.get("pair_key", ""),
                                    "T": float(crd["T"]), "stratum": crd.get("stratum", ""),
                                    "split_origin": crd.get("split_origin", ""), "component": crd.get("component", ""),
                                    "model": model, "budget": b, "frac": frac, "tol": tol, "x_star": xstar,
                                    "pred_eps": float(pred[jbest]), "sd": sdv, "margin": margin,
                                    "p_success": p, "accepted": accepted, "abstain_reason": reason,
                                    "true_eps": truev, "hit": bool(accepted and truth_hit),
                                    "accepted_hit": truth_hit if accepted else None,
                                    "oracle_hit": bool(oracle_hit), "wrong_abstention": bool((not accepted) and oracle_hit),
                                    "held_x_min": float(held.min()), "held_x_max": float(held.max()),
                                    "cal_x": ";".join(f"{x:.4f}" for x in cal_x),
                                    "cal_eps": ";".join(f"{e:.4f}" for e in cal_e),
                                    "cost": float(b), "n_cal": b,
                                })
        print(f"[inverse fold {k}] grid rows {len(grid_rows)} cont rows {len(cont_rows)}", flush=True)
    grid = pd.DataFrame(grid_rows); cont = pd.DataFrame(cont_rows)
    grid.to_csv(DES / "inverse_grid_replay.csv.gz", index=False, compression="gzip")
    cont.to_csv(DES / "inverse_continuous_replay.csv.gz", index=False, compression="gzip")
    # summaries
    def summarize(df, name):
        rows = []
        for (model, b, tol), g in df.groupby(["model", "budget", "tol"]):
            acc = g[g.accepted]
            rows.append({
                "replay": name, "model": model, "budget": int(b), "tol": float(tol),
                "n_tasks": len(g), "n_evaluable": int(g.true_eps.notna().sum()) if "true_eps" in g else len(g),
                "acceptance_rate": float(g.accepted.mean()),
                "accepted_hit_rate": float(acc.hit.mean()) if len(acc) else np.nan,
                "all_task_success": float(g.hit.mean()),
                "wrong_abstention_rate": float(g.wrong_abstention.mean()),
                "oracle_hit_rate": float(g.oracle_grid_hit.mean()) if "oracle_grid_hit" in g else float(g["oracle_hit"].mean()),
                "mean_cost": float(g.cost.mean()),
                "cost_per_hit": float(g.cost.sum() / max(g.hit.sum(), 1)),
                "n_external": int((g.split_origin == "external").sum()),
            })
        return pd.DataFrame(rows)
    sg = summarize(grid, "grid"); sc = summarize(cont, "continuous")
    sg.to_csv(MET / "inverse_grid_summary.csv", index=False)
    sc.to_csv(MET / "inverse_continuous_summary.csv", index=False)
    # calibration of model-based success probability (grid, tol=1.0); mark NOT_CALIBRATED globally
    cal_rows = []; rel_rows = []
    for (model, b, tol), g in grid[grid.tol == 1.0].groupby(["model", "budget", "tol"]):
        y = g.hit.astype(int).to_numpy(); p = np.clip(g.p_success.to_numpy(float), 1e-9, 1 - 1e-9)
        if len(np.unique(y)) < 2:
            continue
        bins = np.linspace(0, 1, 11); idx = np.clip(np.digitize(p, bins) - 1, 0, 9)
        ece = float(sum((idx == k).mean() * abs(y[idx == k].mean() - p[idx == k].mean()) for k in range(10) if (idx == k).any()))
        brier = float(np.mean((p - y) ** 2))
        logloss = float(-np.mean(y * np.log(p) + (1 - y) * np.log(1 - p)))
        try:
            from sklearn.linear_model import LogisticRegression
            z = np.log(p / (1 - p))
            cal = LogisticRegression(C=1e6).fit(z[:, None], y)
            slope = float(cal.coef_[0, 0]); intercept = float(cal.intercept_[0])
        except Exception:
            slope = intercept = np.nan
        cal_rows.append({"model": model, "budget": int(b), "tol": tol, "n": len(g),
                         "brier": brier, "logloss": logloss, "ece": ece,
                         "calib_slope": slope, "calib_intercept": intercept,
                         "acceptance_rate": float(g.accepted.mean()),
                         "hit_among_accepted": float(g[g.accepted].hit.mean()) if g.accepted.any() else np.nan})
        for k in range(10):
            m = idx == k
            if m.any():
                rel_rows.append({"model": model, "budget": int(b), "bin": k, "mean_p": float(p[m].mean()),
                                 "obs_hit": float(y[m].mean()), "n": int(m.sum())})
    pd.DataFrame(cal_rows).to_csv(MET / "calibration_inverse.csv", index=False)
    pd.DataFrame(rel_rows).to_csv(MET / "reliability_bins.csv", index=False)
    # M50 policy: use M13; b=1 midpoint; add second point if p1<0.8; else stop; compare fixed b1/b2
    pol_rows = []
    m13 = grid[grid.model == "M13"]
    b1 = m13[m13.budget == 1]; b2 = m13[m13.budget == 2]
    keys = ["curve_id", "doi", "pair", "T", "frac", "tol"]
    if len(b1) and len(b2):
        m = b1.merge(b2, on=keys, suffixes=("_1", "_2"))
        add = m.p_success_1.to_numpy(float) < 0.8
        cost = np.where(add, 2.0, 1.0)
        hit = np.where(add, m.hit_2.to_numpy(bool), m.hit_1.to_numpy(bool))
        pfin = np.where(add, m.p_success_2.to_numpy(float), m.p_success_1.to_numpy(float))
        acc = pfin >= 0.5
        pol_rows = pd.DataFrame({"curve_id": m.curve_id, "doi": m.doi, "pair": m.pair, "T": m["T"],
                                 "frac": m.frac, "tol": m.tol, "add_second": add, "cost": cost,
                                 "accepted": acc, "hit": acc & hit,
                                 "hit_fixed_b1": m.hit_1.to_numpy(bool),
                                 "hit_fixed_b2": m.hit_2.to_numpy(bool)})
        pol_rows.to_csv(DES / "M50_policy_rows.csv.gz", index=False, compression="gzip")
    if len(pol_rows):
        def pol_summary(name, hit, cost):
            return {"policy": name, "n": len(pol_rows), "all_hit_rate": float(np.mean(hit)),
                    "acceptance": float(pol_rows.accepted.mean()),
                    "hit_among_accepted": float(np.mean(hit[pol_rows.accepted.to_numpy(bool)])) if pol_rows.accepted.any() else np.nan,
                    "mean_cost": float(np.mean(cost)), "total_cost": float(np.sum(cost)),
                    "hits": int(np.sum(hit)), "cost_per_hit": float(np.sum(cost) / max(np.sum(hit), 1))}
        ps = pd.DataFrame([pol_summary("M50_sequential_M13", pol_rows.hit.to_numpy(bool), pol_rows.cost.to_numpy(float)),
                           pol_summary("fixed_b1_M13", pol_rows.hit_fixed_b1.to_numpy(bool), np.ones(len(pol_rows))),
                           pol_summary("fixed_b2_M13", pol_rows.hit_fixed_b2.to_numpy(bool), np.full(len(pol_rows), 2.0))])
        ps.to_csv(MET / "M50_policy_summary.csv", index=False)
    print("inverse done", len(grid), len(cont), "cal rows", len(cal_rows))
    print(pd.read_csv(MET / "inverse_grid_summary.csv").query("tol==1.0 and model in ['M47','M09','M13','M16']").round(3).to_string(index=False))
    print(pd.read_csv(MET / "calibration_inverse.csv").round(3).to_string(index=False))


if __name__ == "__main__":
    main()
