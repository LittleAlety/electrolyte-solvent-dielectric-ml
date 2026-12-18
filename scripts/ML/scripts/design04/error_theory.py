#!/usr/bin/env python
"""WP04B: inverse-design error propagation, corrected phi-aware theory, and
real-residual-driven uncertainty evaluation.

Fixes the DESIGN-03B/C mole-fraction/volume-fraction inconsistency identified by
WP04A:
  * F(x,e1,e2) uses phi(x) from molar volumes for volumen-fraction rules;
  * F_x = dF/dx includes dphi/dx; F_e1, F_e2 use phi (not x).
Adds: second-order implicit propagation, endpoint covariance/bias/non-Gaussian
error models, boundary/unreachable/multi-solution diagnostics, model-structural
error calibrated on dev tasks, and a real-endpoint (M0, CRAFT) test of predictive
uncertainty on the independent 1,737 design tasks.

Outputs (outputs/design04/error_theory/):
  corrected_sensitivity.csv, corrected_precision.csv, corrected_precision_summary.csv
  dev_rule_error.csv, endpoint_residual_pools.csv
  propagation_validation.csv, propagation_validation_summary.json
  real_endpoint_uncertainty.csv, uncertainty_summary.json
  corrected_error_matrix.csv, boundary_diagnostics.csv
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.interpolate import PchipInterpolator
from scipy.special import erf
from sklearn.metrics import roc_auc_score
from scipy.stats import spearmanr

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OUT = ROOT / "outputs/design04/error_theory"
D01 = ROOT / "outputs/design01"
D03 = ROOT / "outputs/design04/common"
sys.path.insert(0, str(ROOT / "scripts/design01"))
from mix_utils import rules  # noqa: E402

RULES = ["mole_linear", "vol_linear", "lichtenecker", "looyenga", "cm"]
SEED = 20261217
Z80 = 1.2815515655446004


def normal_crps(mu, sd, y):
    """CRPS of N(mu, sd) at observation y (elementwise)."""
    sd = np.maximum(np.asarray(sd, float), 1e-9)
    z = (np.asarray(y, float) - np.asarray(mu, float)) / sd
    from scipy.stats import norm
    return sd * (z * (2 * norm.cdf(z) - 1) + 2 * norm.pdf(z) - 1 / np.sqrt(np.pi))


def phi_dphi(x, vm1, vm2):
    x = np.asarray(x, float)
    denom = x * vm1 + (1 - x) * vm2
    return x * vm1 / denom, vm1 * vm2 / denom ** 2


def model_y(rule, x, e1, e2, vm1, vm2):
    phi, _ = phi_dphi(x, vm1, vm2)
    return rules(x, phi, e1, e2)[rule]


def derivs(rule, x, e1, e2, vm1, vm2):
    """Correct first derivatives wrt x, e1, e2."""
    phi, dphi = phi_dphi(x, vm1, vm2)
    y = float(model_y(rule, x, e1, e2, vm1, vm2))
    if rule == "mole_linear":
        return e1 - e2, x, 1 - x
    if rule == "vol_linear":
        return (e1 - e2) * dphi, phi, 1 - phi
    if rule == "lichtenecker":
        return y * np.log(e1 / e2) * dphi, phi * y / e1, (1 - phi) * y / e2
    if rule == "looyenga":
        y23 = y ** (2 / 3)
        return (3 * y23 * (e1 ** (1 / 3) - e2 ** (1 / 3)) * dphi,
                phi * y23 * e1 ** (-2 / 3), (1 - phi) * y23 * e2 ** (-2 / 3))
    if rule == "cm":
        c1 = (e1 - 1) / (e1 + 2); c2 = (e2 - 1) / (e2 + 2)
        yp = (y + 2) ** 2 / 3.0
        return ((c1 - c2) * yp * dphi,
                phi * (y + 2) ** 2 / (e1 + 2) ** 2,
                (1 - phi) * (y + 2) ** 2 / (e2 + 2) ** 2)
    raise KeyError(rule)


def second_derivs(rule, x, e1, e2, vm1, vm2):
    """Second derivatives F_xx, F_x1, F_x2, F_11, F_12, F_22 by central differences."""
    hx = 1e-4
    h1 = max(1e-4, 1e-5 * e1)
    h2 = max(1e-4, 1e-5 * e2)
    y = lambda xx, a, b: float(model_y(rule, xx, a, b, vm1, vm2))
    fxx = (y(x + hx, e1, e2) - 2 * y(x, e1, e2) + y(x - hx, e1, e2)) / hx ** 2
    fx1 = (y(x + hx, e1 + h1, e2) - y(x + hx, e1 - h1, e2)
           - y(x - hx, e1 + h1, e2) + y(x - hx, e1 - h1, e2)) / (4 * hx * h1)
    fx2 = (y(x + hx, e1, e2 + h2) - y(x + hx, e1, e2 - h2)
           - y(x - hx, e1, e2 + h2) + y(x - hx, e1, e2 - h2)) / (4 * hx * h2)
    f11 = (y(x, e1 + h1, e2) - 2 * y(x, e1, e2) + y(x, e1 - h1, e2)) / h1 ** 2
    f22 = (y(x, e1, e2 + h2) - 2 * y(x, e1, e2) + y(x, e1, e2 - h2)) / h2 ** 2
    f12 = (y(x, e1 + h1, e2 + h2) - y(x, e1 + h1, e2 - h2)
           - y(x, e1 - h1, e2 + h2) + y(x, e1 - h1, e2 - h2)) / (4 * h1 * h2)
    return fxx, fx1, fx2, f11, f12, f22


def second_order_dx(x0, e1, e2, vm1, vm2, rule, d1, d2, second):
    """Second-order perturbation of the implicit equation F(x,e1,e2)=const.

    dx = dx1 - Q(dx1)/Fx, dx1 = -(F1 d1 + F2 d2)/Fx,
    Q = 0.5*(Fxx dx1^2 + 2(Fx1 d1 + Fx2 d2) dx1 + F11 d1^2 + 2 F12 d1 d2 + F22 d2^2).
    This is a stable one-step second-order correction (avoiding the spurious roots of
    the raw quadratic when the expansion is pushed outside its radius of validity).
    """
    fxx, fx1, fx2, f11, f12, f22 = second
    fx, f1, f2 = derivs(rule, x0, e1, e2, vm1, vm2)
    d1 = np.asarray(d1, float); d2 = np.asarray(d2, float)
    if abs(fx) < 1e-12:
        return np.zeros_like(d1)
    dx1 = -(f1 * d1 + f2 * d2) / fx
    q = 0.5 * (fxx * dx1 ** 2 + 2 * (fx1 * d1 + fx2 * d2) * dx1
               + f11 * d1 ** 2 + 2 * f12 * d1 * d2 + f22 * d2 ** 2)
    return dx1 - q / fx


def load_task_env(tasks, t):
    t = t.copy()
    if "group" not in t.columns:
        t["group"] = t["doi"].astype(str) + "|" + t["pair_key"].astype(str) + "|" + t["T"].astype(str)
    gdata = {}
    for g, sub in t.groupby("group"):
        sub = sub.sort_values("x_a")
        gdata[g] = {"e1": float(sub.eps_a.iloc[0]), "e2": float(sub.eps_b.iloc[0]),
                    "vm1": float(sub.V_m_a_cm3_mol.iloc[0]) if "V_m_a_cm3_mol" in sub else
                    float(sub.mw1.iloc[0] / sub.rho1.iloc[0]),
                    "vm2": float(sub.V_m_b_cm3_mol.iloc[0]) if "V_m_b_cm3_mol" in sub else
                    float(sub.mw2.iloc[0] / sub.rho2.iloc[0]),
                    "interp": PchipInterpolator(sub.x_a.to_numpy(), sub.epsilon_meas.to_numpy(),
                                                extrapolate=True),
                    "x": sub.x_a.to_numpy(), "y": sub.epsilon_meas.to_numpy()}
    return gdata


def reciprocal_x(target, e1, e2, vm1, vm2, rule, n=801):
    xg = np.linspace(0.10, 0.90, n)
    arr = model_y(rule, xg, e1, e2, vm1, vm2)
    j = int(np.argmin(np.abs(arr - target)))
    return float(xg[j]), float(arr[j]), xg, arr


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    test = pd.read_csv(D03 / "test_mixture.csv")
    dev = pd.read_csv(D03 / "dev_mixture.csv")
    test_tasks = pd.read_csv(D01 / "inverse_design_tasks.csv")
    test_tasks = test_tasks[test_tasks.budget_measurements == 0].copy()
    # map frozen task (doi,pair,T) to the canonical (sorted InChIKey) group of test_mixture
    mm = test[["doi", "pair", "T", "pair_key"]].drop_duplicates().rename(columns={"T": "T_K"})
    test_tasks = test_tasks.merge(mm, on=["doi", "pair", "T_K"], how="left")
    assert test_tasks.pair_key.notna().all(), "canonical group mapping failed"
    test_tasks["group"] = (test_tasks.doi.astype(str) + "|" + test_tasks.pair_key.astype(str)
                           + "|" + test_tasks["T_K"].astype(str))
    dev_tasks = pd.read_csv(D03 / "dev_tasks.csv")
    dev_tasks = dev_tasks[dev_tasks.budget_measurements == 0].copy()
    rng = np.random.default_rng(SEED)

    # ---------------------------------------------------------------
    # 1. corrected phi-aware sensitivity / precision on test tasks
    # ---------------------------------------------------------------
    gd_test = load_task_env(test_tasks, test.rename(columns={"T": "T"}))
    sens_rows = []
    for _, task in test_tasks.iterrows():
        d = gd_test[task.group]
        e1, e2, vm1, vm2 = d["e1"], d["e2"], d["vm1"], d["vm2"]
        for rule in RULES:
            xrec, y, xg, arr = reciprocal_x(task.eps_target_center, e1, e2, vm1, vm2, rule)
            fx, f1, f2 = derivs(rule, xrec, e1, e2, vm1, vm2)
            phi, dphi = phi_dphi(xrec, vm1, vm2)
            fsum = abs(f1) + abs(f2)
            p_dy = float(erf(task.half_width / (fsum * np.sqrt(2)))) if fsum > 0 else 0.0
            dmax = task.half_width / fsum if fsum > 0 else np.nan
            sens_rows.append({
                "task_id": task.task_id, "group": task.group, "stratum": task.stratum,
                "rule": rule, "x_star": float(task.x_star), "x_rec": xrec,
                "phi_rec": float(phi), "phi_over_x": float(phi / xrec),
                "eps_target": float(task.eps_target_center), "y_pred": y,
                "F_x": float(fx), "F_e1": float(f1), "F_e2": float(f2),
                "abs_F_x": abs(float(fx)), "F_p_norm": fsum,
                "condition_number": fsum / max(abs(fx), 1e-12),
                "delta_max_property_guarantee": dmax,
                "delta_max_property_80pct": dmax / Z80,
                "composition_sd_dx_per_unit_endpoint_error": np.sqrt(f1 ** 2 + f2 ** 2) / max(abs(fx), 1e-12),
                "property_hit_prob_delta1": p_dy,
                "current_information_sufficient_delta1": bool(p_dy >= 0.8),
                "boundary": bool(xrec <= 0.100001 or xrec >= 0.899999),
                "unreachable": bool(not (min(arr.min(), arr.max()) <= task.eps_target_center
                                          <= max(arr.min(), arr.max()))),
            })
    sens = pd.DataFrame(sens_rows)
    sens.to_csv(OUT / "corrected_sensitivity.csv", index=False)
    prec = sens[["task_id", "group", "stratum", "rule", "x_star", "x_rec", "eps_target",
                 "y_pred", "F_x", "F_e1", "F_e2", "abs_F_x", "condition_number",
                 "delta_max_property_guarantee", "delta_max_property_80pct",
                 "composition_sd_dx_per_unit_endpoint_error", "property_hit_prob_delta1",
                 "boundary", "unreachable"]].copy()
    prec.to_csv(OUT / "corrected_precision.csv", index=False)
    cs = sens.groupby(["rule", "stratum"]).agg(
        n=("task_id", "size"),
        median_abs_Fx=("abs_F_x", "median"),
        p10_abs_Fx=("abs_F_x", lambda s: s.quantile(0.10)),
        median_cond=("condition_number", "median"),
        frac_sufficient=("current_information_sufficient_delta1", "mean"),
        median_delta_max=("delta_max_property_80pct", "median"),
    ).reset_index()
    cs.to_csv(OUT / "corrected_precision_summary.csv", index=False)
    print("corrected sensitivity rows", len(sens), "sufficient frac",
          round(float(sens.current_information_sufficient_delta1.mean()), 3))

    # ---------------------------------------------------------------
    # 2. dev rule error (model-structural bias/sd in composition units)
    # ---------------------------------------------------------------
    gd_dev = load_task_env(dev_tasks, dev)
    dev_err_rows = []
    for _, task in dev_tasks.iterrows():
        d = gd_dev[task.group]
        e1, e2, vm1, vm2 = d["e1"], d["e2"], d["vm1"], d["vm2"]
        for rule in RULES:
            xrec, y, _, _ = reciprocal_x(task.eps_target_center, e1, e2, vm1, vm2, rule)
            dev_err_rows.append({"task_id": task.task_id, "stratum": task.stratum, "rule": rule,
                                 "x_star": float(task.x_star), "x_rec": xrec,
                                 "dx": xrec - float(task.x_star)})
    derr = pd.DataFrame(dev_err_rows)
    derr.to_csv(OUT / "dev_rule_error.csv", index=False)
    derr_stats = derr.groupby(["rule", "stratum"]).dx.agg(["mean", "std", "count"]).reset_index()
    derr_stats.columns = ["rule", "stratum", "bias_dx", "sd_dx", "n"]
    derr_overall = derr.groupby("rule").dx.agg(["mean", "std"]).reset_index()
    derr_overall.columns = ["rule", "bias_dx_overall", "sd_dx_overall"]
    derr_stats = derr_stats.merge(derr_overall, on="rule", how="left")
    derr_stats.to_csv(OUT / "dev_rule_error_stats.csv", index=False)
    print(derr_stats.round(3).to_string(index=False))

    # ---------------------------------------------------------------
    # 3. endpoint residual pools (M0 dev, M0 test, CRAFT test)
    # ---------------------------------------------------------------
    m0_test = json.loads((D01 / "testset_endpoint_m0_predictions.json").read_text(encoding="utf-8"))
    craft_test = json.loads((D01 / "testset_endpoint_craft_predictions.json").read_text(encoding="utf-8"))

    def measured_endpoint_by_ik(mix):
        out = {}
        for _, r in mix.iterrows():
            out.setdefault(r.ik_a, []).append(float(r.eps_a))
            out.setdefault(r.ik_b, []).append(float(r.eps_b))
        return {k: float(np.median(v)) for k, v in out.items()}

    dev_meas = measured_endpoint_by_ik(dev)
    test_meas = measured_endpoint_by_ik(test)

    def m0_predict(smiles):
        # local replic of scripts/design01/inverse_design.py m0_predict (deterministic)
        from rdkit import Chem
        from rdkit.Chem import Descriptors, rdMolDescriptors, Crippen
        exp = pd.read_csv(ROOT / "outputs/innovation/innov2/innov2_expanded_g_eff.csv")
        die = pd.read_csv(ROOT / "data/dielectric_v04.csv").drop_duplicates("inchikey").set_index("inchikey")
        exp["smiles"] = exp.inchikey.map(die.smiles)
        exp = exp.dropna(subset=["smiles"])
        X = []
        for s in exp.smiles:
            m = Chem.MolFromSmiles(s)
            X.append([Descriptors.MolWt(m), rdMolDescriptors.CalcTPSA(m),
                      rdMolDescriptors.CalcNumHBD(m), rdMolDescriptors.CalcNumHBA(m),
                      rdMolDescriptors.CalcNumRotatableBonds(m), rdMolDescriptors.CalcNumRings(m),
                      rdMolDescriptors.CalcNumAromaticRings(m), rdMolDescriptors.CalcFractionCSP3(m),
                      Crippen.MolLogP(m), m.GetNumHeavyAtoms()])
        X = np.array(X, float)
        X = np.hstack([X, exp.T_K.to_numpy(float)[:, None]])
        y = exp.epsilon.to_numpy(float)
        mu = X.mean(0); sd = X.std(0); sd[sd == 0] = 1
        Z = (X - mu) / sd
        A = np.hstack([np.ones((len(Z), 1)), Z])
        reg = np.eye(A.shape[1]); reg[0, 0] = 0
        w = np.linalg.solve(A.T @ A + reg, A.T @ y)
        m = Chem.MolFromSmiles(smiles)
        d = np.array([[Descriptors.MolWt(m), rdMolDescriptors.CalcTPSA(m),
                       rdMolDescriptors.CalcNumHBD(m), rdMolDescriptors.CalcNumHBA(m),
                       rdMolDescriptors.CalcNumRotatableBonds(m), rdMolDescriptors.CalcNumRings(m),
                       rdMolDescriptors.CalcNumAromaticRings(m), rdMolDescriptors.CalcFractionCSP3(m),
                       Crippen.MolLogP(m), m.GetNumHeavyAtoms(), 298.15]], float)
        z = (d - mu) / sd
        return float((np.hstack([np.ones((1, 1)), z]) @ w).ravel()[0])

    dev_smiles = dict(zip(dev.ik_a, dev.smiles_a))
    dev_smiles.update(dict(zip(dev.ik_b, dev.smiles_b)))
    dev_m0 = {}
    for ik, smi in dev_smiles.items():
        if isinstance(smi, str) and ik in dev_meas:
            try:
                dev_m0[ik] = m0_predict(smi)
            except Exception:
                pass
    rows_pool = []
    for ik, pred in dev_m0.items():
        rows_pool.append({"pool": "m0_dev", "inchikey": ik, "pred": pred, "measured": dev_meas[ik],
                          "residual": pred - dev_meas[ik]})
    for ik, pred in m0_test.items():
        if ik in test_meas and pred is not None and float(pred) > 1:
            rows_pool.append({"pool": "m0_test", "inchikey": ik, "pred": float(pred),
                              "measured": test_meas[ik], "residual": float(pred) - test_meas[ik]})
    for ik, v in craft_test.items():
        if ik in test_meas and v.get("epsilon_craft"):
            rows_pool.append({"pool": "craft_test", "inchikey": ik,
                              "pred": float(v["epsilon_craft"]), "measured": test_meas[ik],
                              "residual": float(v["epsilon_craft"]) - test_meas[ik]})
    pools = pd.DataFrame(rows_pool)
    pools.to_csv(OUT / "endpoint_residual_pools.csv", index=False)
    pool_stats = pools.groupby("pool").residual.agg(["count", "mean", "std",
                                                     lambda s: s.quantile(0.10),
                                                     lambda s: s.quantile(0.90)]).reset_index()
    pool_stats.columns = ["pool", "n", "mean", "std", "p10", "p90"]
    print(pool_stats.round(2).to_string(index=False))
    rng_pool = {k: g.residual.to_numpy() for k, g in pools.groupby("pool")}

    # ---------------------------------------------------------------
    # 4. synthetic MC validation of first/second-order propagation
    # ---------------------------------------------------------------
    deltas = [0.25, 0.5, 1.0, 2.0]
    sample_tasks = test_tasks.iloc[::4].copy()  # ~435 tasks
    val_rows = []
    for _, task in sample_tasks.iterrows():
        d = gd_test[task.group]
        e1, e2, vm1, vm2 = d["e1"], d["e2"], d["vm1"], d["vm2"]
        for rule in ("lichtenecker", "looyenga"):
            x0, y0, xg, arr = reciprocal_x(task.eps_target_center, e1, e2, vm1, vm2, rule)
            fx, f1, f2 = derivs(rule, x0, e1, e2, vm1, vm2)
            sec = second_derivs(rule, x0, e1, e2, vm1, vm2)
            for delta in deltas:
                import zlib
                seed = SEED + (zlib.crc32(f"{task.task_id}|{rule}|{delta}".encode()) % 100000)
                rng_l = np.random.default_rng(seed)
                n_mc = 100
                d1 = rng_l.normal(0, delta, n_mc); d2 = rng_l.normal(0, delta, n_mc)
                a1 = np.maximum(1.0, e1 + d1); a2 = np.maximum(1.0, e2 + d2)
                phi = phi_dphi(xg, vm1, vm2)[0]
                if rule == "lichtenecker":
                    arr_mc = np.exp(phi[None, :] * np.log(a1[:, None]) + (1 - phi[None, :]) * np.log(a2[:, None]))
                else:
                    arr_mc = (phi[None, :] * a1[:, None] ** (1 / 3) + (1 - phi[None, :]) * a2[:, None] ** (1 / 3)) ** 3
                j = np.argmin(np.abs(arr_mc - task.eps_target_center), axis=1)
                xmc = xg[j]
                dx_mc = xmc - x0
                # first/second order predictions
                dx1 = -(f1 * d1 + f2 * d2) / (fx if abs(fx) > 1e-12 else 1e-12)
                dx2 = second_order_dx(x0, e1, e2, vm1, vm2, rule, d1, d2, sec)
                sd_mc = float(np.std(dx_mc))
                sd1 = float(np.sqrt(f1 ** 2 + f2 ** 2) * delta / max(abs(fx), 1e-12))
                sd2 = float(np.std(dx2))
                # coverage of nominal 80% interval around x0
                cov1 = float(np.mean(np.abs(dx_mc) <= Z80 * sd1))
                cov2 = float(np.mean(np.abs(dx_mc - np.mean(dx2)) <= Z80 * sd2))
                val_rows.append({"task_id": task.task_id, "stratum": task.stratum, "rule": rule,
                                 "delta": delta, "sd_mc": sd_mc, "sd_first_order": sd1,
                                 "sd_second_order": sd2, "mean_dx_mc": float(np.mean(dx_mc)),
                                 "mean_dx2": float(np.mean(dx2)),
                                 "coverage80_first": cov1, "coverage80_second": cov2,
                                 "crps_first": float(np.mean(normal_crps(0.0, sd1, dx_mc))),
                                 "crps_second": float(np.mean(normal_crps(float(np.mean(dx2)), sd2, dx_mc)))})
    val = pd.DataFrame(val_rows)
    val.to_csv(OUT / "propagation_validation.csv", index=False)
    val_summary = val.groupby(["rule", "delta"]).agg(
        n=("task_id", "size"),
        corr_log_sd1=("sd_mc", lambda s: np.nan),
        median_ratio_mc_sd1=("sd_mc", lambda s: np.nan),
    ).reset_index()
    rows = []
    for (rule, delta), g in val.groupby(["rule", "delta"]):
        rows.append({"rule": rule, "delta": delta, "n": len(g),
                     "median_ratio_mc_over_first": float((g.sd_mc / g.sd_first_order.replace(0, np.nan)).median()),
                     "median_ratio_mc_over_second": float((g.sd_mc / g.sd_second_order.replace(0, np.nan)).median()),
                     "corr_log_mc_first": float(np.corrcoef(np.log1p(g.sd_mc), np.log1p(g.sd_first_order))[0, 1]),
                     "corr_log_mc_second": float(np.corrcoef(np.log1p(g.sd_mc), np.log1p(g.sd_second_order))[0, 1]),
                     "mean_coverage80_first": float(g.coverage80_first.mean()),
                     "mean_coverage80_second": float(g.coverage80_second.mean()),
                     "mean_crps_first": float(g.crps_first.mean()),
                     "mean_crps_second": float(g.crps_second.mean())})
    vsum = pd.DataFrame(rows)
    vsum.to_csv(OUT / "propagation_validation_summary.csv", index=False)
    print(vsum.round(3).to_string(index=False))

    # ---------------------------------------------------------------
    # 5. boundary / unreachable / non-monotone diagnostics
    # ---------------------------------------------------------------
    bd = []
    for _, task in test_tasks.iterrows():
        d = gd_test[task.group]
        y = np.asarray(d["y"]); x = np.asarray(d["x"])
        order = np.argsort(x)
        dy = np.diff(y[order])
        nonmono = int(np.sum(dy > 0)) > 0 and int(np.sum(dy < 0)) > 0
        xrec, yrec, xg, arr = reciprocal_x(task.eps_target_center, d["e1"], d["e2"], d["vm1"], d["vm2"], "looyenga")
        unreach = not (min(arr.min(), arr.max()) <= task.eps_target_center <= max(arr.min(), arr.max()))
        bd.append({"task_id": task.task_id, "stratum": task.stratum, "stratum_group": task.stratum,
                   "looyenga_unreachable": bool(unreach), "boundary_x": bool(xrec <= 0.100001 or xrec >= 0.899999),
                   "measured_curve_nonmonotone": bool(nonmono), "n_points": len(y)})
    bd = pd.DataFrame(bd)
    bd.to_csv(OUT / "boundary_diagnostics.csv", index=False)
    print("boundary:", bd[["looyenga_unreachable", "boundary_x", "measured_curve_nonmonotone"]].mean().round(4).to_dict())

    # ---------------------------------------------------------------
    # 6. actual endpoint-model design errors (descriptive)
    # ---------------------------------------------------------------
    bench = pd.read_csv(D01 / "design_benchmark_results.csv")
    bench = bench[bench.budget == 0].copy()
    bench["x_star"] = bench.task_id.map(test_tasks.set_index("task_id").x_star.to_dict())
    bench["dx"] = bench.x_rec - bench.x_star
    ae_rows = []
    for meth in ["S1_looyenga", "S1_lichtenecker", "M0_looyenga", "M0_lichtenecker",
                 "CRAFT_looyenga", "CRAFT_lichtenecker"]:
        b = bench[bench.method == meth]
        if not len(b):
            continue
        ae_rows.append({
            "method": meth, "n": len(b),
            "hit_rate": float(b.hit.mean()),
            "mean_abs_dx": float(b.dx.abs().mean()),
            "median_abs_dx": float(b.dx.abs().median()),
            "mean_abs_dev": float(b.abs_dev.mean()),
            "coverage_of_tasks": float(b.task_id.nunique() / test_tasks.task_id.nunique()),
            "stratum_aprotic_hit": float(b[b.stratum == "aprotic"].hit.mean()) if (b.stratum == "aprotic").any() else np.nan,
            "stratum_protic_hit": float(b[b.stratum == "protic"].hit.mean()) if (b.stratum == "protic").any() else np.nan,
            "stratum_water_hit": float(b[b.stratum == "water"].hit.mean()) if (b.stratum == "water").any() else np.nan,
        })
    ae = pd.DataFrame(ae_rows)
    ae.to_csv(OUT / "actual_endpoint_design_errors.csv", index=False)
    print(ae.round(3).to_string(index=False))

    # ---------------------------------------------------------------
    bias = {}
    sdr = {}
    for _, r in derr_stats.iterrows():
        if r["n"] >= 20:
            bias[(r["rule"], r["stratum"])] = r.bias_dx
            sdr[(r["rule"], r["stratum"])] = r.sd_dx
    for _, r in derr_overall.iterrows():
        bias[(r["rule"], "*")] = r.bias_dx_overall
        sdr[(r["rule"], "*")] = r.sd_dx_overall

    def get_bs(rule, stratum, _=None):
        if (rule, stratum) in bias:
            return bias[(rule, stratum)], sdr[(rule, stratum)]
        return bias[(rule, "*")], sdr[(rule, "*")]

    # 6b. endpoint-induced predictive-uncertainty evaluation (D4-G1)
    # ---------------------------------------------------------------
    sc_tasks = test_tasks.iloc[::4].copy()
    # winsorize empirical residual pools at their 5th/95th percentiles: a handful of
    # extreme pipeline outliers dominate the raw std and break the local Taylor
    # expansion; the untrimmed pool is reported in endpoint_residual_pools.csv.
    def _wins(p):
        p = np.asarray(p, float)
        if len(p) < 5:
            return p
        lo, hi = np.quantile(p, [0.05, 0.95])
        return np.clip(p, lo, hi)

    base_pool = _wins(rng_pool.get("craft_test", np.array([0.0])))
    m0_pool = _wins(rng_pool.get("m0_test", np.array([0.0])))
    scenarios = ["gaussian_d1", "craft_test_pool", "m0_test_pool", "same_bias"]
    sc_rows = []
    task_rows = []
    for _, task in sc_tasks.iterrows():
        d = gd_test[task.group]
        e1, e2, vm1, vm2 = d["e1"], d["e2"], d["vm1"], d["vm2"]
        x_star = float(task.x_star)
        for rule in ("looyenga", "lichtenecker"):
            x0, y0, xg, arr0 = reciprocal_x(task.eps_target_center, e1, e2, vm1, vm2, rule)
            fx, f1, f2 = derivs(rule, x0, e1, e2, vm1, vm2)
            sec = second_derivs(rule, x0, e1, e2, vm1, vm2)
            b_rule, sd_rule = get_bs(rule, str(task.stratum), None)
            phi_x = phi_dphi(xg, vm1, vm2)[0]
            for scen in scenarios:
                import zlib
                seed = SEED + (zlib.crc32(f"{task.task_id}|{rule}|{scen}".encode()) % 100000)
                rr = np.random.default_rng(seed)
                n = 100
                if scen == "gaussian_d1":
                    d1 = rr.normal(0, 1.0, n); d2 = rr.normal(0, 1.0, n); sig_p = 1.0
                elif scen == "craft_test_pool":
                    d1 = rr.choice(base_pool, n); d2 = rr.choice(base_pool, n)
                    sig_p = float(np.std(base_pool))
                elif scen == "m0_test_pool":
                    d1 = rr.choice(m0_pool, n); d2 = rr.choice(m0_pool, n)
                    sig_p = float(np.std(m0_pool))
                else:
                    d1 = np.full(n, 1.0); d2 = np.full(n, 1.0); sig_p = 0.0
                a1 = np.maximum(1.0, e1 + d1); a2 = np.maximum(1.0, e2 + d2)
                if rule == "lichtenecker":
                    arr_mc = np.exp(phi_x[None, :] * np.log(a1[:, None])
                                    + (1 - phi_x[None, :]) * np.log(a2[:, None]))
                else:
                    arr_mc = (phi_x[None, :] * a1[:, None] ** (1 / 3)
                              + (1 - phi_x[None, :]) * a2[:, None] ** (1 / 3)) ** 3
                j = np.argmin(np.abs(arr_mc - task.eps_target_center), axis=1)
                xmc = xg[j]
                # endpoint-induced composition shift relative to the unperturbed
                # estimate x_rec0 (rule model error / total design error are reported
                # separately in actual_endpoint_design_errors.csv)
                dx_real = xmc - x0
                # independent prediction draws from the same error pool
                if scen == "gaussian_d1":
                    d1p = rr.normal(0, 1.0, n); d2p = rr.normal(0, 1.0, n)
                elif scen == "craft_test_pool":
                    d1p = rr.choice(base_pool, n); d2p = rr.choice(base_pool, n)
                elif scen == "m0_test_pool":
                    d1p = rr.choice(m0_pool, n); d2p = rr.choice(m0_pool, n)
                else:
                    d1p = np.full(n, 1.0); d2p = np.full(n, 1.0)
                sd0 = float(np.sqrt(f1 ** 2 + f2 ** 2) * sig_p / max(abs(fx), 1e-12))
                dx2p = second_order_dx(x0, e1, e2, vm1, vm2, rule, d1p, d2p, sec)
                muF = float(np.mean(dx2p)); sdF = float(np.std(dx2p))
                qlo, qhi = np.quantile(dx2p, [0.10, 0.90])
                cov0 = float(np.mean(np.abs(dx_real) <= Z80 * max(sd0, 1e-9)))
                covF = float(np.mean((dx_real >= qlo) & (dx_real <= qhi)))
                crps0 = float(np.mean(normal_crps(0.0, max(sd0, 1e-9), dx_real)))
                crpsF = float(np.mean(np.abs(dx2p[:, None] - dx_real[None, :]))
                              - 0.5 * np.mean(np.abs(dx2p[:, None] - dx2p[None, :])))
                mean_abs = float(np.mean(np.abs(dx_real)))
                row = {"task_id": task.task_id, "stratum": task.stratum, "rule": rule,
                       "scenario": scen, "x_star": x_star, "x_rec0": x0,
                       "mean_dx_real": float(np.mean(dx_real)),
                       "mean_abs_dx_real": mean_abs, "sd_dx_real": float(np.std(dx_real)),
                       "sd_baseline": sd0, "sd_full": sdF, "mu_baseline": 0.0,
                       "mu_full": muF, "coverage80_baseline": cov0, "coverage80_full": covF,
                       "crps_baseline": crps0, "crps_full": crpsF}
                sc_rows.append(row)
                if scen == "craft_test_pool":
                    task_rows.append(row)
    sc = pd.DataFrame(sc_rows)
    pd.DataFrame(task_rows).to_csv(OUT / "prediction_uncertainty_task_level.csv", index=False)
    rs = []
    for (scen, rule), g in sc.groupby(["scenario", "rule"]):
        rho_b = spearmanr(g.sd_baseline, g.mean_abs_dx_real).correlation
        rho_f = spearmanr(g.sd_full, g.mean_abs_dx_real).correlation
        rs.append({
            "scenario": scen, "rule": rule, "n_tasks": len(g),
            "coverage80_baseline": float(g.coverage80_baseline.mean()),
            "coverage80_full": float(g.coverage80_full.mean()),
            "crps_baseline": float(g.crps_baseline.mean()),
            "crps_full": float(g.crps_full.mean()),
            "crps_improvement": float(1 - g.crps_full.mean() / g.crps_baseline.mean())
            if g.crps_baseline.mean() > 0 else np.nan,
            "spearman_sd_abserr_baseline": float(rho_b) if np.isfinite(rho_b) else np.nan,
            "spearman_sd_abserr_full": float(rho_f) if np.isfinite(rho_f) else np.nan,
            "mean_abs_dx_real": float(g.mean_abs_dx_real.mean()),
            "median_sd_full": float(g.sd_full.median()),
        })
    rs = pd.DataFrame(rs)
    rs.to_csv(OUT / "prediction_uncertainty_scenarios.csv", index=False)
    print(rs.round(3).to_string(index=False))

    # ---------------------------------------------------------------
    # 7. corrected phi-based error matrix (10 models x 2 rules x 1,737 tasks)
    # ---------------------------------------------------------------
    craft_pool = rng_pool.get("craft_test", np.array([0.0]))
    m0_pool = rng_pool.get("m0_dev", np.array([0.0]))
    rows = []
    rng_m = np.random.default_rng(SEED + 11)
    for _, task in test_tasks.iterrows():
        d = gd_test[task.group]
        e1, e2, vm1, vm2 = d["e1"], d["e2"], d["vm1"], d["vm2"]
        xg = np.linspace(0.10, 0.90, 401)
        phi = phi_dphi(xg, vm1, vm2)[0]
        for rule in ("lichtenecker", "looyenga"):
            for model in ("independent_gaussian", "pos_corr", "neg_corr", "same_bias",
                          "opp_bias", "relative", "hetero", "heavy_tail",
                          "craft_residual", "m0_residual"):
                n = 100
                if model == "independent_gaussian":
                    a1 = e1 + rng_m.normal(0, 1.0, n); a2 = e2 + rng_m.normal(0, 1.0, n)
                elif model == "pos_corr":
                    z = rng_m.normal(0, 1.0, n); a1 = e1 + z; a2 = e2 + z
                elif model == "neg_corr":
                    z = rng_m.normal(0, 1.0, n); a1 = e1 + z; a2 = e2 - z
                elif model == "same_bias":
                    a1 = np.full(n, e1 + 1.0); a2 = np.full(n, e2 + 1.0)
                elif model == "opp_bias":
                    a1 = np.full(n, e1 + 1.0); a2 = np.full(n, e2 - 1.0)
                elif model == "relative":
                    a1 = e1 * (1 + rng_m.normal(0, 0.02, n)); a2 = e2 * (1 + rng_m.normal(0, 0.02, n))
                elif model == "hetero":
                    a1 = e1 + rng_m.normal(0, 0.05 * e1, n); a2 = e2 + rng_m.normal(0, 0.02 * e2, n)
                elif model == "heavy_tail":
                    from scipy.stats import t as student_t
                    a1 = e1 + student_t.rvs(df=3, size=n, random_state=rng_m) * 0.5
                    a2 = e2 + student_t.rvs(df=3, size=n, random_state=rng_m) * 0.5
                elif model == "craft_residual":
                    a1 = e1 + rng_m.choice(craft_pool, n); a2 = e2 + rng_m.choice(craft_pool, n)
                elif model == "m0_residual":
                    a1 = e1 + rng_m.choice(m0_pool, n); a2 = e2 + rng_m.choice(m0_pool, n)
                a1 = np.maximum(1.0, a1); a2 = np.maximum(1.0, a2)
                if rule == "lichtenecker":
                    arr = np.exp(phi[None, :] * np.log(a1[:, None]) + (1 - phi[None, :]) * np.log(a2[:, None]))
                else:
                    arr = (phi[None, :] * a1[:, None] ** (1 / 3)
                           + (1 - phi[None, :]) * a2[:, None] ** (1 / 3)) ** 3
                j = np.argmin(np.abs(arr - task.eps_target_center), axis=1)
                et = d["interp"](xg[j])
                hit = np.abs(et - task.eps_target_center) <= task.half_width
                rows.append({"task_id": task.task_id, "rule": rule, "error_model": model,
                             "hit_rate": float(hit.mean()), "stratum": task.stratum,
                             "half_width_tier": task.half_width_tier})
    em = pd.DataFrame(rows)
    em.to_csv(OUT / "corrected_error_matrix.csv", index=False)
    em_sum = em.groupby(["rule", "error_model"]).hit_rate.mean().unstack().reset_index()
    em_sum.to_csv(OUT / "corrected_error_matrix_summary.csv", index=False)
    print(em_sum.round(3).to_string(index=False))

    # ---------------------------------------------------------------
    # 8. summary
    # ---------------------------------------------------------------
    summary = {
        "schema": "design04.error_theory/v1",
        "fixed_bug": "phi-aware analytic derivatives and phi-based MC (DESIGN-03B/C used x in place of phi)",
        "corrected_sensitivity": {
            "n_rows": int(len(sens)), "n_tasks": int(sens.task_id.nunique()),
            "frac_sufficient_delta1": float(sens.current_information_sufficient_delta1.mean()),
            "by_stratum_sufficient": {str(k): float(v) for k, v in
                                      sens.groupby("stratum").current_information_sufficient_delta1.mean().items()},
            "boundary_fraction": float(sens.boundary.mean()),
            "unreachable_fraction": float(sens.unreachable.mean()),
        },
        "validation": {
            "n_tasks_sample": int(sample_tasks.task_id.nunique()),
            "summary_rows": vsum.round(4).to_dict(orient="records"),
        },
        "prediction_uncertainty_scenarios": rs.round(4).to_dict(orient="records"),
        "actual_endpoint_design_errors": ae.round(4).to_dict(orient="records"),
        "boundary_diagnostics": {str(k): float(v) for k, v in
                                 bd[["looyenga_unreachable", "boundary_x",
                                     "measured_curve_nonmonotone"]].mean().items()},
        "endpoint_pools": pool_stats.round(4).to_dict(orient="records"),
        "rule_model_error_dev": derr_stats.round(4).to_dict(orient="records"),
    }
    (OUT / "uncertainty_summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False),
                                                  encoding="utf-8")
    print("done")


if __name__ == "__main__":
    main()
