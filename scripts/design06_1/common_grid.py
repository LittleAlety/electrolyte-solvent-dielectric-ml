#!/usr/bin/env python
"""A07 common-unmeasured-grid replay (fixed validation grid across budgets) for M09/M13/M47.

Reads design06 outputs read-only; writes design06_1 only.  Common grid = measured interior
points excluding the union of design calibration points for b=1,2,3 (nearest 0.5,0.25,0.75).
This isolates the mechanical grid-shrink effect from the historical dynamic-grid replay.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts/design06"))
import data as D6DATA  # noqa: E402  (only functions used; no load that writes)
from models import engine as EN, coefficient as CO, mixing as MX  # noqa: E402

D6 = ROOT / "outputs/design06"; OUT = ROOT / "outputs/design06_1/decision"; OUT.mkdir(parents=True, exist_ok=True)
SEED = 20261218


def design_cal(x_int, b):
    avail = list(range(len(x_int))); out = []
    for target in [0.5, 0.25, 0.75][:b]:
        if not avail:
            break
        j = min(avail, key=lambda i: (abs(x_int[i] - target), x_int[i]))
        out.append(j); avail.remove(j)
    return out


def p_hit(margin, sd, tol=1.0):
    sd = max(float(sd), 1e-9)
    return float(norm.cdf((tol - margin) / sd) - norm.cdf((-tol - margin) / sd))


def main():
    curves = pd.read_csv(D6 / "data/curves.csv")
    pts = pd.read_csv(D6 / "data/points.csv.gz")
    folds = pd.read_csv(D6 / "folds/main_folds.csv")
    fmap = folds.set_index("curve_id")
    curves["fold"] = curves.curve_id.map(fmap.fold)
    cp = pts[pts.interior == 1]
    # contexts per fold (light; read-only)
    ctx_by_fold = {}
    for k in range(5):
        test_ids = set(folds[folds.fold == k].curve_id)
        tc = curves[curves.curve_id.isin(test_ids)]
        train = curves[(~curves.curve_id.isin(test_ids)) & (~curves.pair_key.isin(set(tc.pair_key)))]
        tpts = pts[pts.curve_id.isin(set(train.curve_id))]
        # ensure static needed columns exist
        for c in ["mu_a_D", "mu_b_D", "hbd_sum", "is_water"]:
            if c not in train.columns:
                train[c] = 0.0 if c != "mu_a_D" and c != "mu_b_D" else np.nan
        ctx_by_fold[k] = EN.build_context_light(train, tpts, curves, seed=SEED)
    rows = []
    for k in range(5):
        ctx = ctx_by_fold[k]
        tc = curves[curves.fold == k]
        for cr in tc.itertuples(index=False):
            cid = cr.curve_id
            g = cp[cp.curve_id == cid].sort_values("x")
            x_int = g.x.to_numpy(float); e_int = g.eps_meas.to_numpy(float)
            if len(x_int) < 4:
                continue
            cal3 = design_cal(x_int, 3)
            common_idx = [i for i in range(len(x_int)) if i not in cal3]
            if len(common_idx) == 0:
                continue
            xc = x_int[common_idx]; ec = e_int[common_idx]
            crd = cr._asdict()
            for b in range(4):
                cal_idx = design_cal(x_int, b)
                cal_x = [x_int[i] for i in cal_idx]; cal_e = [e_int[i] for i in cal_idx]
                for model in ["M09", "M13", "M47"]:
                    if model == "M13" and b == 0:
                        continue
                    # build tasks at common grid
                    base = {"curve_id": cid, "eps_a": float(cr.eps_a), "eps_b": float(cr.eps_b),
                            "V_a": float(cr.V_a), "V_b": float(cr.V_b), "T": float(crd["T"]),
                            "mu_a_D": float(getattr(cr, "mu_a_D", np.nan)), "mu_b_D": float(getattr(cr, "mu_b_D", np.nan)),
                            "pair_key": str(cr.pair_key), "stratum": str(cr.stratum),
                            "hbd_sum": float(getattr(cr, "hbd_sum", 0.0) if np.isfinite(getattr(cr, "hbd_sum", np.nan)) else 0.0),
                            "is_water": float(getattr(cr, "is_water", 0.0))}
                    tasks = pd.DataFrame([base] * len(xc))
                    tasks["x_query"] = xc
                    for j in (1, 2, 3):
                        tasks[f"cal_x{j}"] = cal_x[j - 1] if j <= len(cal_x) else np.nan
                        tasks[f"cal_eps{j}"] = cal_e[j - 1] if j <= len(cal_e) else np.nan
                    tasks["task_id"] = [f"{cid}|cg|x={x:.5f}" for x in xc]
                    tasks["true_eps"] = np.nan
                    tasks["doi"] = cr.doi; tasks["split_origin"] = cr.split_origin
                    if model == "M47":
                        pred, sd, info = CO.predict_coeff_model("M47", tasks, ctx, b)
                    else:
                        pred, sd, st = EN.predict_physical(model, tasks, ctx, b)
                    for frac in (0.25, 0.5, 0.75):
                        target = float(cr.eps_b + frac * (cr.eps_a - cr.eps_b))
                        jbest = int(np.argmin(np.abs(pred - target)))
                        margin = float(abs(pred[jbest] - target)); sdv = float(sd[jbest]) if np.isfinite(sd[jbest]) else 1.0
                        p = p_hit(margin, sdv, 1.0); accepted = bool(p >= 0.5)
                        truth = bool(abs(ec[jbest] - target) <= 1.0)
                        oracle = bool(np.any(np.abs(ec - target) <= 1.0))
                        rows.append({"fold": k, "curve_id": cid, "doi": cr.doi, "pair": cr.pair_key,
                                     "T": float(crd["T"]), "split_origin": cr.split_origin,
                                     "model": model, "budget": b, "frac": frac, "tol": 1.0,
                                     "x_star": float(xc[jbest]), "pred_eps": float(pred[jbest]),
                                     "true_eps": float(ec[jbest]), "margin": margin, "sd": sdv,
                                     "p_success_uncalibrated": p, "accepted": accepted,
                                     "hit": bool(accepted and truth), "accepted_hit": truth if accepted else None,
                                     "oracle_common_hit": oracle, "wrong_abstention": bool((not accepted) and oracle),
                                     "grid_size": len(xc), "x_min": float(xc.min()), "x_max": float(xc.max()),
                                     "cost": float(b), "n_cal": b,
                                     "abstain_reason": "" if accepted else ("TARGET_UNREACHABLE" if margin > 1.0 else "INSUFFICIENT_INFORMATION")})
        print("fold", k, "rows", len(rows), flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(OUT / "common_grid_replay.csv.gz", index=False, compression="gzip")
    summ = df.groupby(["model", "budget"]).agg(
        n=("hit", "size"), acceptance=("accepted", "mean"),
        accepted_hit=("hit", lambda s: float(s.mean()) if len(s) else np.nan),
        all_success=("hit", "mean"), oracle_common_hit=("oracle_common_hit", "mean"),
        wrong_abstention=("wrong_abstention", "mean"), grid_size=("grid_size", "mean")).reset_index()
    # accepted_hit above is not conditional; recompute conditional
    cond = df[df.accepted].groupby(["model", "budget"]).hit.mean().rename("accepted_hit_cond").reset_index()
    summ = summ.drop(columns=["accepted_hit"]).merge(cond, on=["model", "budget"], how="left")
    summ.to_csv(OUT / "common_grid_summary.csv", index=False)
    print(summ.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
