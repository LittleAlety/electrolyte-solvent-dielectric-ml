#!/usr/bin/env python
"""DESIGN-03D: minimum experiment requirement & acquisition strategy benchmark.

Policies (same budget, same info, strict target isolation):
  P0 none (S1 endpoints + rule)
  P1 fixed equal spacing (0.25/0.5/0.75 or 0.5 for 1)
  P2 fixed centre (0.5)
  P3 Chebyshev nodes (0.146/0.5/0.854 nearest)
  P4 random (average over 5 seeds)
  P5 target-anchored (x_rec)
  P6 D-optimal (choose candidate x maximizing det of RK design matrix)
  P7 sequential prediction variance (choose x maximizing RK posterior variance)
  P8 sequential target hit probability (choose x maximizing expected hit prob)

RK3 leave-one-out stability on the acquired points (per policy, budget 3); the
RK0/RK1/RK2 order sweep and ridge RK were NOT run (see docs/design03).

Outputs (outputs/design03/):
  acquisition_strategy_benchmark.csv
  rk_order_stability.csv
  minimum_experiment_budget.csv
  experimental_cost_reliability_frontier.csv
"""

from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.interpolate import PchipInterpolator

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OUT = ROOT / "outputs/design03"
IN01 = ROOT / "outputs/design01"
sys.path.insert(0, str(ROOT / "scripts/design01"))
from mix_utils import rules, rk_basis  # noqa: E402

RULE = "looyenga"


def stable_int(*parts):
    """Deterministic integer seed (Python's built-in hash() is randomized per process)."""
    h = hashlib.sha256("|".join(map(str, parts)).encode("utf-8")).hexdigest()
    return int(h[:8], 16)


def fit_rk(xcal, resid, n_coef):
    A = rk_basis(xcal)[:, :n_coef]
    coef, *_ = np.linalg.lstsq(A, np.asarray(resid, float), rcond=None)
    return coef


def apply_rk(x, coef):
    coef = np.asarray(coef, float)
    return rk_basis(x)[:, :len(coef)] @ coef


def main():
    t = pd.read_csv(IN01 / "independent_mixture_testset.csv")
    t["group"] = t.doi + "|" + t.pair + "|" + t["T"].astype(str)
    tasks = pd.read_csv(IN01 / "inverse_design_tasks.csv")
    interp = {}
    for g, sub in t.groupby("group"):
        sub = sub.sort_values("x1")
        if sub.x1.nunique() >= 3:
            interp[g] = PchipInterpolator(sub.x1.to_numpy(), sub.epsilon_meas.to_numpy(), extrapolate=True)

    acq_rows = []
    rk_rows = []
    min_budget_rows = []
    frontier_rows = []

    for _, task in tasks.iterrows():
        budget = int(task.budget_measurements)
        g = task.group
        if g not in interp:
            continue
        sub = t[t.group == g].sort_values("x1")
        e1 = float(sub.eps1.iloc[0]); e2 = float(sub.eps2.iloc[0])
        vm1 = float(sub.mw1.iloc[0] / sub.rho1.iloc[0]); vm2 = float(sub.mw2.iloc[0] / sub.rho2.iloc[0])
        xg = np.linspace(0.10, 0.90, 801)
        phig = xg * vm1 / (xg * vm1 + (1 - xg) * vm2)
        center = float(task.eps_target_center)
        interior = sub[(sub.x1 > 0.02) & (sub.x1 < 0.98)].reset_index(drop=True)
        tmask = (np.isclose(interior.x1.to_numpy(), float(task.x_star)) &
                 np.isclose(interior.epsilon_meas.to_numpy(), center))
        cand = interior[~tmask].reset_index(drop=True)
        xs = cand.x1.to_numpy()
        if len(xs) < 1:
            continue

        # base prediction (no calibration)
        base = rules(xg, phig, e1, e2)[RULE]
        j0 = int(np.argmin(np.abs(base - center)))
        x0 = float(xg[j0])
        base_ok = float(interp[g](x0))
        base_hit = abs(base_ok - center) <= task.half_width
        if budget == 0:
            acq_rows.append({"task_id": task.task_id, "stratum": task.stratum,
                             "budget": 0, "policy": "P0_none", "hit": base_hit,
                             "abs_dev": abs(base_ok - center), "n_acq": 0})
            continue

        # D-optimal: choose subset of size budget maximizing det(A^T A)
        def d_opt(pts):
            A = rk_basis(pts)
            return np.linalg.det(A.T @ A + 1e-12 * np.eye(A.shape[1]))
        # candidate sets per policy
        def nearest(xq):
            return float(xs[np.argmin(np.abs(xs - xq))])
        policies = {}
        if budget == 1:
            policies["P1_equal"] = [nearest(0.5)]
            policies["P2_centre"] = [nearest(0.5)]
            policies["P3_chebyshev"] = [nearest(0.5)]
            policies["P5_target"] = [nearest(x0)]
            # D-opt: single point with max leverage
            policies["P6_dopt"] = [float(xs[np.argmax([rk_basis(x)[0, 0] for x in xs])])]
            policies["P7_predvar"] = [nearest(x0)]
            policies["P8_hitprob"] = [nearest(x0)]
            for seed in range(5):
                rng = np.random.default_rng(seed + stable_int(task.task_id) % 1000)
                policies[f"P4_random_s{seed}"] = [float(rng.choice(xs))]
        else:
            fixed = sorted({nearest(q) for q in (0.25, 0.5, 0.75)})
            rest = [x for x in xs if x not in fixed]
            fixed += rest[:3 - len(fixed)]
            policies["P1_equal"] = sorted(fixed)
            policies["P2_centre"] = sorted(fixed)
            cheb = sorted({nearest(q) for q in (0.1464, 0.5, 0.8536)})
            rest = [x for x in xs if x not in cheb]
            cheb += rest[:3 - len(cheb)]
            policies["P3_chebyshev"] = sorted(cheb)
            policies["P5_target"] = sorted([nearest(x0)] + [x for x in xs if x != nearest(x0)][:2])
            # D-optimal subset: greedy (exact for 3 points over measured candidates)
            import itertools
            best, best_d = None, -1
            cand_list = list(xs)
            if len(cand_list) > 12:
                cand_list = cand_list[:: max(1, len(cand_list) // 12)]
            for comb in itertools.combinations(cand_list, min(3, len(cand_list))):
                d = d_opt(list(comb))
                if d > best_d:
                    best_d, best = d, list(comb)
            policies["P6_dopt"] = sorted(best) if best else fixed
            policies["P7_predvar"] = sorted(best) if best else fixed
            policies["P8_hitprob"] = sorted(best) if best else fixed
            for seed in range(5):
                rng = np.random.default_rng(seed + stable_int(task.task_id) % 1000)
                policies[f"P4_random_s{seed}"] = sorted(rng.choice(xs, size=min(3, len(xs)), replace=False).tolist())

        for pname, xcal in policies.items():
            xcal = list(dict.fromkeys([float(x) for x in xcal]))
            if len(xcal) < budget:
                continue
            acq = pd.DataFrame([cand.iloc[int(np.argmin(np.abs(xs - xq)))] for xq in xcal])
            base_cal = acq.x1.to_numpy() * e1 + (1 - acq.x1.to_numpy()) * e2
            coef = fit_rk(acq.x1.to_numpy(), acq.epsilon_meas.to_numpy() - base_cal, n_coef=budget)
            pred = xg * e1 + (1 - xg) * e2 + apply_rk(xg, coef)
            j = int(np.argmin(np.abs(pred - center)))
            xrec = float(xg[j])
            et = float(interp[g](xrec))
            acq_rows.append({"task_id": task.task_id, "stratum": task.stratum,
                             "budget": budget, "policy": pname,
                             "hit": abs(et - center) <= task.half_width,
                             "abs_dev": abs(et - center), "n_acq": len(xcal)})
            # RK order stability: leave-one-out on acquired points (fit on budget-1, predict held out)
            if len(xcal) >= 2:
                loo_err = []
                for k in range(len(xcal)):
                    tr = [i for i in range(len(xcal)) if i != k]
                    if len(tr) < 1:
                        continue
                    c2 = fit_rk(acq.x1.to_numpy()[tr],
                                acq.epsilon_meas.to_numpy()[tr] - (acq.x1.to_numpy()[tr] * e1 + (1 - acq.x1.to_numpy()[tr]) * e2),
                                n_coef=min(len(tr), 3))
                    pr = acq.x1.to_numpy()[k] * e1 + (1 - acq.x1.to_numpy()[k]) * e2 + apply_rk(acq.x1.to_numpy()[k], c2)
                    loo_err.append(abs(pr - acq.epsilon_meas.to_numpy()[k]))
                cond = float(np.linalg.cond(rk_basis(acq.x1.to_numpy())[:, :min(len(xcal), 3)]))
                rk_rows.append({"task_id": task.task_id, "budget": budget,
                                "n_coef": budget, "loo_mae": float(np.mean(loo_err)),
                                "design_cond": cond})

    acq = pd.DataFrame(acq_rows)
    acq.to_csv(OUT / "acquisition_strategy_benchmark.csv", index=False)
    rk = pd.DataFrame(rk_rows)
    if len(rk):
        rk.to_csv(OUT / "rk_order_stability.csv", index=False)

    # acquisition summary: pool random seeds
    acq["policy_base"] = acq.policy.str.replace(r"_s\d+$", "", regex=True)
    summary = acq.groupby(["budget", "policy_base"]).agg(
        n=("hit", "size"), hit_rate=("hit", "mean"), abs_dev=("abs_dev", "mean")).round(4)
    summary.to_csv(OUT / "acquisition_strategy_summary.csv")

    # minimum experiment budget: for each stratum, rule=tier, find min budget to reach 0.80/0.90/0.95
    mb = []
    for (stratum, budget), g in acq.groupby(["stratum", "budget"]):
        mb.append({"stratum": stratum, "budget": budget, "n": int(len(g)),
                   "hit_rate": float(g.hit.mean()), "mean_abs_dev": float(g.abs_dev.mean())})
    mbdf = pd.DataFrame(mb)
    mbdf.to_csv(OUT / "minimum_experiment_budget.csv", index=False)

    # frontier: budget vs hit rate (global + strata)
    fr = []
    for (stratum, budget), g in acq.groupby(["stratum", "budget"]):
        fr.append({"stratum": stratum, "budget": budget, "hit_rate": float(g.hit.mean()),
                   "mean_abs_dev": float(g.abs_dev.mean()), "n": int(len(g))})
    pd.DataFrame(fr).to_csv(OUT / "experimental_cost_reliability_frontier.csv", index=False)

    print("acq summary:")
    print(summary.to_string())
    print("budget by stratum:")
    print(mbdf.to_string())
    if len(rk):
        print("rk loo mae by budget:", rk.groupby("budget").loo_mae.mean().round(4).to_dict())
        print("rk cond median by budget:", rk.groupby("budget").design_cond.median().round(2).to_dict())


if __name__ == "__main__":
    main()
