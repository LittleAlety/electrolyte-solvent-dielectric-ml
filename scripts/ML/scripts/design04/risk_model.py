#!/usr/bin/env python
"""WP04B: design-time risk prediction and probability calibration.

Protocol (pre-registered in DESIGN04_MASTER_PLAN.md):
  * fit/select on dev tasks (built with the same frozen task rule on the 13-DOI dev
    mixture set); evaluate on the 1,737 independent test tasks (22 DOI).
  * features are strictly design-time: endpoints, task target interval, chemistry/
    descriptors, model disagreement; NO x_star, NO target-point measurement, NO
    curve labels from the target system.
  * compare contrast / |F_x| / parameter uncertainty / property sensitivity /
    chemical family / microphysical descriptors / physical-constrained combination.
  * metrics: AUC, Brier, ECE, calibration slope/intercept, risk-coverage, hit at
    fixed coverage, coverage at fixed hit rate.

Outputs (outputs/design04/risk/):
  dev_task_labels.csv, test_task_labels.csv, task_features.csv
  risk_model_benchmark.csv, risk_coverage_curves.csv, calibration_curves.csv
  risk_test_predictions.csv, risk_summary.json
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.interpolate import PchipInterpolator
from sklearn.linear_model import LogisticRegression, Ridge
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
from sklearn.model_selection import GroupKFold
from sklearn.metrics import roc_auc_score, brier_score_loss
from rdkit import Chem
from rdkit.Chem import Descriptors, rdMolDescriptors, Crippen

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OUT = ROOT / "outputs/design04/risk"
OUT.mkdir(parents=True, exist_ok=True)
D01 = ROOT / "outputs/design01"
D03 = ROOT / "outputs/design04/common"
sys.path.insert(0, str(ROOT / "scripts/design01"))
from mix_utils import rules  # noqa: E402

SEED = 20261217
RULES = ["mole_linear", "lichtenecker", "looyenga"]
HG = ROOT / "data/design04/repoA_handoff"


def mol_desc(smi):
    m = Chem.MolFromSmiles(smi) if isinstance(smi, str) else None
    if m is None:
        return {}
    return {
        "MW": Descriptors.MolWt(m), "TPSA": rdMolDescriptors.CalcTPSA(m),
        "HBD": rdMolDescriptors.CalcNumHBD(m), "HBA": rdMolDescriptors.CalcNumHBA(m),
        "RotB": rdMolDescriptors.CalcNumRotatableBonds(m),
        "Rings": rdMolDescriptors.CalcNumRings(m),
        "AroRings": rdMolDescriptors.CalcNumAromaticRings(m),
        "Fsp3": rdMolDescriptors.CalcFractionCSP3(m), "LogP": Crippen.MolLogP(m),
        "Heavy": m.GetNumHeavyAtoms(),
    }


def phi_dphi(x, vm1, vm2):
    denom = x * vm1 + (1 - x) * vm2
    return x * vm1 / denom, vm1 * vm2 / denom ** 2


def derivs(rule, x, e1, e2, vm1, vm2):
    phi, dphi = phi_dphi(x, vm1, vm2)
    y = float(rules(x, phi, e1, e2)[rule])
    if rule == "mole_linear":
        return e1 - e2, x, 1 - x
    if rule == "lichtenecker":
        return y * np.log(e1 / e2) * dphi, phi * y / e1, (1 - phi) * y / e2
    y23 = y ** (2 / 3)
    return (3 * y23 * (e1 ** (1 / 3) - e2 ** (1 / 3)) * dphi,
            phi * y23 * e1 ** (-2 / 3), (1 - phi) * y23 * e2 ** (-2 / 3))


def nearest_grid(target, e1, e2, vm1, vm2, rule, n=801):
    xg = np.linspace(0.10, 0.90, n)
    phi, _ = phi_dphi(xg, vm1, vm2)
    arr = rules(xg, phi, e1, e2)[rule]
    j = int(np.argmin(np.abs(arr - target)))
    return float(xg[j]), float(arr[j]), xg


def label_tasks(tasks, mix, rule="looyenga"):
    """Compute hit labels by the frozen procedure (S1 endpoints + rule + measured curve)."""
    mix = mix.copy()
    mix["group"] = mix.doi.astype(str) + "|" + mix.pair_key.astype(str) + "|" + mix["T"].astype(str)
    groups = {}
    for g, sub in mix.groupby("group"):
        sub = sub.sort_values("x_a")
        groups[g] = (PchipInterpolator(sub.x_a.to_numpy(), sub.epsilon_meas.to_numpy(),
                                       extrapolate=True), sub)
    rows = []
    for _, task in tasks.iterrows():
        g = task.group
        interp, sub = groups[g]
        e1 = float(sub.eps_a.iloc[0]); e2 = float(sub.eps_b.iloc[0])
        vm1 = float(sub.V_m_a_cm3_mol.iloc[0]); vm2 = float(sub.V_m_b_cm3_mol.iloc[0])
        xrec, y, xg = nearest_grid(task.eps_target_center, e1, e2, vm1, vm2, rule)
        et = float(interp(xrec))
        rows.append({"task_id": task.task_id, "group": g, "doi": task.doi,
                     "stratum": task.stratum, "x_star": float(task.x_star),
                     "x_rec": xrec, "eps_target": float(task.eps_target_center),
                     "half_width": float(task.half_width), "eps_true": et,
                     "hit": bool(abs(et - task.eps_target_center) <= task.half_width),
                     "abs_dev": abs(et - task.eps_target_center)})
    return pd.DataFrame(rows)


def load_molecule_table():
    dev = pd.read_csv(D03 / "dev_mixture.csv")
    test = pd.read_csv(D03 / "test_mixture.csv")
    u = pd.read_csv(HG / "cross_repo_identity_union.csv")
    c239 = pd.read_csv(HG / "core239_microphysics.csv")
    w21 = pd.read_csv(HG / "w21_246_microphysics.csv")
    smi = {}
    for d in (dev, test):
        for a, b in zip(d.ik_a, d.smiles_a):
            if isinstance(b, str):
                smi.setdefault(a, b)
        for a, b in zip(d.ik_b, d.smiles_b):
            if isinstance(b, str):
                smi.setdefault(a, b)
    for ik, s in zip(u.inchikey, u.canonical_smiles):
        if isinstance(s, str):
            smi.setdefault(ik, s)
    rows = []
    c239 = c239.set_index("inchikey")
    w21 = w21.set_index("inchikey")
    for ik, s in smi.items():
        r = {"inchikey": ik}
        r.update(mol_desc(s))
        if ik in c239.index:
            row = c239.loc[ik]
            for c in ["gfn2_dipole_D", "gfn2_polarizability_au", "gfn2_homo_ev",
                      "gfn2_lumo_ev", "gfn2_gap_ev", "orca_sp_dipole_D",
                      "orca_sp_polarizability_au", "orca_sp_gap_ev",
                      "orca_opt_dipole_D", "orca_opt_polarizability_au"]:
                r[c] = row.get(c, np.nan)
        if ik in w21.index:
            row = w21.loc[ik]
            for c in ["gfn2_homo_free_water_ev", "gfn2_homo_li_water_ev",
                      "gfn2_D_orb_gas_ev", "gfn2_D_IP_gas_ev", "gfn2_D_orb_water_ev",
                      "gfn2_D_IP_water_ev", "gfn2_environment_amp_free_ev",
                      "gfn2_environment_amp_li_ev"]:
                r[c] = row.get(c, np.nan)
        rows.append(r)
    return pd.DataFrame(rows)


def endpoint_error_proxy(dev, mols):
    """Pre-design endpoint error magnitude proxy: train on dev pure molecules only.

    Target: |M0 residual| on dev pure-component epsilon endpoints (M0 is a pure-
    structure model, design-time available).  Features: structural/GFN2 descriptors.
    """
    m0_test = json.loads((D01 / "testset_endpoint_m0_predictions.json").read_text(encoding="utf-8"))
    dev_meas = {}
    for _, r in dev.iterrows():
        dev_meas.setdefault(r.ik_a, []).append(float(r.eps_a))
        dev_meas.setdefault(r.ik_b, []).append(float(r.eps_b))
    dev_meas = {k: float(np.median(v)) for k, v in dev_meas.items()}
    # M0 predictions for dev: use innovation n79 CRAFT? No, M0 predictions from testset JSON
    # only cover test molecules; generate M0 for dev needs m0_predict; use sklearn linear model
    # fitted on the same public expanded g_eff table (design01 m0_predict).
    from sklearn.linear_model import Ridge as _Ridge
    exp = pd.read_csv(ROOT / "outputs/innovation/innov2/innov2_expanded_g_eff.csv")
    die = pd.read_csv(ROOT / "data/dielectric_v04.csv").drop_duplicates("inchikey").set_index("inchikey")
    exp["smiles"] = exp.inchikey.map(die.smiles)
    exp = exp.dropna(subset=["smiles"])
    Xtr = []
    for s in exp.smiles:
        d = mol_desc(s)
        Xtr.append([d.get(k, np.nan) for k in ["MW", "TPSA", "HBD", "HBA", "RotB",
                                               "Rings", "AroRings", "Fsp3", "LogP", "Heavy"]]
                   + [298.15])
    Xtr = np.array(Xtr, float)
    ytr = exp.epsilon.to_numpy(float)
    mu = Xtr.mean(0); sd = Xtr.std(0); sd[sd == 0] = 1
    m0 = _Ridge(alpha=1.0, fit_intercept=True)
    m0.fit((Xtr - mu) / sd, ytr)
    # dev molecules' residuals
    smi = {}
    for _, r in dev.iterrows():
        if isinstance(r.smiles_a, str):
            smi.setdefault(r.ik_a, r.smiles_a)
        if isinstance(r.smiles_b, str):
            smi.setdefault(r.ik_b, r.smiles_b)
    X = []
    for ik, s in smi.items():
        if ik not in dev_meas:
            continue
        d = mol_desc(s)
        xrow = [d.get(k, np.nan) for k in ["MW", "TPSA", "HBD", "HBA", "RotB",
                                           "Rings", "AroRings", "Fsp3", "LogP", "Heavy"]]
        xrow.append(298.15)
        pred = float(m0.predict((np.array(xrow)[None, :] - mu) / sd)[0])
        X.append({"inchikey": ik, "m0_pred": pred, "measured": dev_meas[ik],
                  "abs_err": abs(pred - dev_meas[ik]), "signed_err": pred - dev_meas[ik]})
    ep = pd.DataFrame(X)
    # fit proxy on molecule descriptors (no labels of test)
    feats = ["MW", "TPSA", "HBD", "HBA", "RotB", "Rings", "AroRings", "Fsp3", "LogP", "Heavy"]
    mm = ep.merge(mols, on="inchikey", how="left")
    mm = mm.dropna(subset=feats)
    if len(mm) >= 8:
        reg = make_pipeline(StandardScaler(), Ridge(alpha=10.0))
        reg.fit(mm[feats].to_numpy(float), mm.abs_err.to_numpy(float))
        pred_all = reg.predict(mols[feats].fillna(mols[feats].median()).to_numpy(float))
        mols = mols.copy()
        mols["pred_endpoint_abs_err"] = pred_all
    else:
        mols = mols.copy()
        mols["pred_endpoint_abs_err"] = np.nan
    return mols, ep


def build_features(tasks, labels, mols, dev_rule_stats):
    mix = None
    # group geometry is attached to labels? use labels for x_rec, and tasks for endpoints
    feats = []
    mm = mols.set_index("inchikey")
    for _, task in tasks.iterrows():
        # endpoints and geometry from task columns if available; else look up from tasks (dev)
        e1 = float(task.eps_a); e2 = float(task.eps_b)
        # molar volumes: dev has V_m_a_cm3_mol; test tasks lack -> retrieve from common mixture via group
        vm1 = task.get("V_m_a_cm3_mol", np.nan); vm2 = task.get("V_m_b_cm3_mol", np.nan)
        feats.append({
            "task_id": task.task_id, "group": task.group, "doi": task.doi,
            "stratum": task.stratum, "T_K": float(task.T_K if "T_K" in task else task["T"]),
            "eps_a": e1, "eps_b": e2, "vm_a": vm1, "vm_b": vm2,
            "eps_target": float(task.eps_target_center), "half_width": float(task.half_width),
            "half_width_tier": float(task.half_width_tier), "hbd_a": task.get("hbd_a", np.nan),
            "hbd_b": task.get("hbd_b", np.nan),
        })
    f = pd.DataFrame(feats)
    # geometry for test tasks: map canonical group -> vm from test_mixture
    return f


def main():
    dev = pd.read_csv(D03 / "dev_mixture.csv")
    test = pd.read_csv(D03 / "test_mixture.csv")
    dev_tasks = pd.read_csv(D03 / "dev_tasks.csv")
    dev_tasks = dev_tasks[dev_tasks.budget_measurements == 0].copy()
    test_tasks_raw = pd.read_csv(D01 / "inverse_design_tasks.csv")
    test_tasks_raw = test_tasks_raw[test_tasks_raw.budget_measurements == 0].copy()

    # canonical group mapping for test tasks
    mm = test[["doi", "pair", "T", "pair_key"]].drop_duplicates().rename(columns={"T": "T_K"})
    tt = test_tasks_raw.merge(mm, on=["doi", "pair", "T_K"], how="left")
    assert tt.pair_key.notna().all()
    tt["group"] = tt.doi.astype(str) + "|" + tt.pair_key.astype(str) + "|" + tt["T_K"].astype(str)
    # attach molar volumes and hbd/smiles for both splits
    geo = test[["doi", "pair_key", "T", "V_m_a_cm3_mol", "V_m_b_cm3_mol",
                "hbd_a", "hbd_b", "smiles_a", "smiles_b", "eps_a", "eps_b",
                "ik_a", "ik_b"]].copy()
    geo["group"] = geo.doi.astype(str) + "|" + geo.pair_key.astype(str) + "|" + geo["T"].astype(str)
    geo = geo.drop(columns=["doi", "pair_key", "T"])
    tt = tt.merge(geo.drop_duplicates("group"), on="group", how="left")
    # attach molar volumes to dev tasks (build_tasks does not carry them)
    dgeo = dev[["doi", "pair_key", "T", "V_m_a_cm3_mol", "V_m_b_cm3_mol"]].copy()
    dgeo["group"] = dgeo.doi.astype(str) + "|" + dgeo.pair_key.astype(str) + "|" + dgeo["T"].astype(str)
    dev_tasks = dev_tasks.merge(dgeo.drop_duplicates("group").drop(columns=["doi", "pair_key", "T"]),
                                on="group", how="left")
    assert dev_tasks.V_m_a_cm3_mol.notna().all() and tt.V_m_a_cm3_mol.notna().all()

    # labels
    dev_lab = label_tasks(dev_tasks, dev, rule="looyenga")
    test_lab = label_tasks(tt, test, rule="looyenga")
    # cross-check test labels against frozen benchmark
    bench = pd.read_csv(D01 / "design_benchmark_results.csv")
    bench0 = bench[(bench.budget == 0) & (bench.method == "S1_looyenga")][["task_id", "hit", "abs_dev", "x_rec"]]
    chk = test_lab.merge(bench0, on="task_id", suffixes=("", "_bench"))
    agree = float((chk.hit.astype(int) == chk.hit_bench.astype(int)).mean())
    print("test label agreement with frozen benchmark:", round(agree, 4), "n", len(chk))
    dev_lab.to_csv(OUT / "dev_task_labels.csv", index=False)
    test_lab.to_csv(OUT / "test_task_labels.csv", index=False)

    # molecules & endpoint-error proxy
    mols = load_molecule_table()
    mols, ep = endpoint_error_proxy(dev, mols)
    ep.to_csv(OUT / "dev_endpoint_error_proxy.csv", index=False)

    # dev rule-bias stats (for physical combination feature)
    from scipy.stats import spearmanr
    # build features for both
    def task_features(tasks):
        rows = []
        for _, task in tasks.iterrows():
            e1 = float(task.eps_a); e2 = float(task.eps_b)
            vm1 = float(task.V_m_a_cm3_mol); vm2 = float(task.V_m_b_cm3_mol)
            target = float(task.eps_target_center); half = float(task.half_width)
            xg = np.linspace(0.10, 0.90, 801)
            phi, dphi = phi_dphi(xg, vm1, vm2)
            rr = rules(xg, phi, e1, e2)
            arr = rr["looyenga"]
            j = int(np.argmin(np.abs(arr - target)))
            x = float(xg[j]); y0 = float(arr[j])
            fx, f1, f2 = derivs("looyenga", x, e1, e2, vm1, vm2)
            # second derivative proxy via finite difference of F_x? use curvature of rule wrt x
            h = 1e-3
            fx_p = derivs("looyenga", min(0.999, x + h), e1, e2, vm1, vm2)[0]
            fx_m = derivs("looyenga", max(0.001, x - h), e1, e2, vm1, vm2)[0]
            fxx = (fx_p - fx_m) / (2 * h) if 0.001 < x < 0.999 else 0.0
            spread = float(max(rr[k][j] for k in RULES) - min(rr[k][j] for k in RULES))
            xs = []
            for k in RULES:
                jj = int(np.argmin(np.abs(rr[k] - target)))
                xs.append(float(xg[jj]))
            rule_spread_x = float(max(xs) - min(xs))
            lo, hi = min(e1, e2), max(e1, e2)
            interp_pos = float((target - lo) / max(hi - lo, 1e-9))
            fsum = abs(f1) + abs(f2)
            row = {
                "task_id": task.task_id, "group": task.group, "doi": task.doi,
                "stratum": task.stratum, "T_K": float(task.T_K),
                "eps_target": target, "half_width": half,
                "contrast_abs": abs(e1 - e2), "contrast_rel": abs(np.log(e1 / e2)),
                "target_rel_pos": interp_pos, "in_range": float(lo <= target <= hi),
                "abs_F_x": abs(fx), "F_p_norm": fsum, "condition": fsum / max(abs(fx), 1e-12),
                "curvature_rel": abs(fxx) / max(abs(fx), 1e-12),
                "comp_sd_per_unit_endpoint": np.sqrt(f1 ** 2 + f2 ** 2) / max(abs(fx), 1e-12),
                "margin_half_over_Fp": half / max(fsum, 1e-12),
                "model_spread": spread, "rule_spread_x": rule_spread_x,
                "hbd_a": float(task.hbd_a), "hbd_b": float(task.hbd_b),
                "hbd_sum": float(task.hbd_a) + float(task.hbd_b),
                "is_water": float("water" == task.stratum),
                "x_rec_looyenga": x,
            }
            rows.append(row)
        return pd.DataFrame(rows)

    fdev = task_features(dev_tasks)
    ftest = task_features(tt)
    # attach dev rule bias/sd by stratum (from dev labels)
    dev_rule_stats = dev_lab.assign(dx=dev_lab.x_rec - dev_lab.x_star).groupby("stratum").dx.agg(
        dev_bias="mean", dev_sd="std").reset_index()
    fdev = fdev.merge(dev_rule_stats, on="stratum", how="left")
    ftest = ftest.merge(dev_rule_stats, on="stratum", how="left")

    # molecule descriptors aggregated to task
    desc_cols = ["MW", "TPSA", "HBD", "HBA", "RotB", "Rings", "AroRings", "Fsp3", "LogP",
                 "Heavy", "gfn2_dipole_D", "gfn2_polarizability_au", "gfn2_gap_ev",
                 "orca_sp_dipole_D", "orca_sp_polarizability_au", "orca_sp_gap_ev",
                 "gfn2_D_orb_gas_ev", "gfn2_D_IP_gas_ev", "pred_endpoint_abs_err"]
    m = mols.set_index("inchikey")
    for c in desc_cols:
        if c not in m.columns:
            m[c] = np.nan
        m[c] = pd.to_numeric(m[c], errors="coerce")

    def attach_mol(f, tasks):
        out = []
        for (_, r), (_, t) in zip(f.iterrows(), tasks.iterrows()):
            ika, ikb = t.ik_a, t.ik_b
            va = m.loc[ika] if ika in m.index else pd.Series(dtype=float)
            vb = m.loc[ikb] if ikb in m.index else pd.Series(dtype=float)
            d = {}
            for c in desc_cols:
                xa = float(va.get(c, np.nan)); xb = float(vb.get(c, np.nan))
                d[f"{c}_mean"] = np.nanmean([xa, xb]) if np.isfinite([xa, xb]).any() else np.nan
                d[f"{c}_diff"] = abs(xa - xb) if np.isfinite(xa) and np.isfinite(xb) else np.nan
            out.append(d)
        return pd.concat([f.reset_index(drop=True), pd.DataFrame(out)], axis=1)

    fdev = attach_mol(fdev, dev_tasks.reset_index(drop=True))
    ftest = attach_mol(ftest, tt.reset_index(drop=True))

    # labels merge
    fdev = fdev.merge(dev_lab[["task_id", "hit", "abs_dev", "x_rec", "eps_true"]], on="task_id", how="left")
    ftest = ftest.merge(test_lab[["task_id", "hit", "abs_dev", "x_rec", "eps_true"]], on="task_id", how="left")
    fdev["fail"] = ~fdev.hit.astype(bool)
    ftest["fail"] = ~ftest.hit.astype(bool)
    fdev.to_csv(OUT / "dev_task_features.csv", index=False)
    ftest.to_csv(OUT / "test_task_features.csv", index=False)
    print("dev fail rate", round(float(fdev.fail.mean()), 3), "test fail rate", round(float(ftest.fail.mean()), 3))

    # feature sets (name -> columns)
    fsets = {
        "S1_contrast": ["contrast_abs", "contrast_rel"],
        "S2_sensitivity": ["abs_F_x", "curvature_rel"],
        "S3_param_uncertainty": ["F_p_norm", "comp_sd_per_unit_endpoint", "margin_half_over_Fp"],
        "S4_property_sensitivity": ["F_p_norm", "margin_half_over_Fp", "half_width", "target_rel_pos"],
        "S5_chemical_family": ["hbd_sum", "hbd_a", "hbd_b", "is_water", "T_K",
                               "MW_mean", "TPSA_mean", "LogP_mean", "HBD_mean", "HBA_mean"],
        "S6_microphysical": ["gfn2_dipole_D_mean", "gfn2_dipole_D_diff",
                             "gfn2_polarizability_au_mean", "gfn2_polarizability_au_diff",
                             "gfn2_gap_ev_mean", "gfn2_gap_ev_diff",
                             "orca_sp_dipole_D_mean", "orca_sp_polarizability_au_mean",
                             "orca_sp_gap_ev_mean", "pred_endpoint_abs_err_mean"],
        "S7_physical_combination": ["contrast_rel", "abs_F_x", "F_p_norm", "condition",
                                    "rule_spread_x", "model_spread", "margin_half_over_Fp",
                                    "pred_endpoint_abs_err_mean", "dev_sd", "dev_bias",
                                    "target_rel_pos", "half_width", "hbd_sum", "is_water"],
    }
    # missing-value handling: fill by dev median; add missing indicator for S6
    def prep(fset_cols, train, test):
        Xtr = train[fset_cols].apply(pd.to_numeric, errors="coerce").copy()
        Xte = test[fset_cols].apply(pd.to_numeric, errors="coerce").copy()
        med = Xtr.median()
        miss_tr = Xtr.isna().astype(int)
        miss_te = Xte.isna().astype(int)
        Xtr = Xtr.fillna(med); Xte = Xte.fillna(med)
        if fset_cols == fsets["S6_microphysical"]:
            # add missingness indicators (same columns for both)
            add = [c for c in Xtr.columns if miss_tr[c].mean() > 0.05]
            Xtr = pd.concat([Xtr, miss_tr[add].add_suffix("_missing")], axis=1)
            Xte = pd.concat([Xte, miss_te[add].add_suffix("_missing")], axis=1)
        return Xtr.to_numpy(float), Xte.to_numpy(float)

    def ece_score(y, p, n_bins=10):
        bins = np.linspace(0, 1, n_bins + 1)
        idx = np.clip(np.digitize(p, bins) - 1, 0, n_bins - 1)
        e = 0.0
        for b in range(n_bins):
            ms = idx == b
            if ms.sum() > 0:
                e += ms.mean() * abs(y[ms].mean() - p[ms].mean())
        return float(e)

    # group CV on dev for C selection + OOF calibration
    groups = fdev.doi.to_numpy()
    gkf = GroupKFold(n_splits=min(5, len(np.unique(groups))))
    bench_rows = []
    test_pred_rows = None
    primary_pred = None
    primary_name = "S7_physical_combination"
    for name, cols in fsets.items():
        Xtr, Xte = prep(cols, fdev, ftest)
        ytr = fdev.fail.astype(int).to_numpy()
        yte = ftest.fail.astype(int).to_numpy()
        best_c, best_ll = 1.0, np.inf
        oof = np.zeros(len(ytr))
        for C in (0.01, 0.1, 1.0, 10.0):
            p_oof = np.zeros(len(ytr))
            for tr, va in gkf.split(Xtr, ytr, groups):
                clf = make_pipeline(StandardScaler(), LogisticRegression(C=C, max_iter=2000))
                clf.fit(Xtr[tr], ytr[tr])
                p_oof[va] = clf.predict_proba(Xtr[va])[:, 1]
            ll = -np.mean(ytr * np.log(np.clip(p_oof, 1e-9, 1)) + (1 - ytr) * np.log(np.clip(1 - p_oof, 1e-9, 1)))
            if ll < best_ll:
                best_ll, best_c, oof = ll, C, p_oof
        # calibration (Platt) on OOF logit
        from sklearn.linear_model import LogisticRegression as LR
        z_oof = np.log(np.clip(oof, 1e-6, 1 - 1e-6) / (1 - np.clip(oof, 1e-6, 1 - 1e-6)))
        cal = LR(C=1e6).fit(z_oof[:, None], ytr)
        clf = make_pipeline(StandardScaler(), LogisticRegression(C=best_c, max_iter=2000))
        clf.fit(Xtr, ytr)
        p_raw = clf.predict_proba(Xte)[:, 1]
        z_te = np.log(np.clip(p_raw, 1e-6, 1 - 1e-6) / (1 - np.clip(p_raw, 1e-6, 1 - 1e-6)))
        p = cal.predict_proba(z_te[:, None])[:, 1]
        auc = float(roc_auc_score(yte, p)) if len(np.unique(yte)) > 1 else np.nan
        brier = float(brier_score_loss(yte, p))
        ece = ece_score(yte, p)
        # calibration slope/intercept on test (linear on p)
        from sklearn.linear_model import LinearRegression
        lin = LinearRegression().fit(p[:, None], yte)
        slope = float(lin.coef_[0]); intercept = float(lin.intercept_)
        # risk-coverage
        order = np.argsort(-p)  # keep highest p_hit first (lowest risk)
        keep_hits = yte[order], (~yte.astype(bool))[order]
        cov_rows = []
        for cov in np.round(np.arange(0.1, 1.01, 0.05), 2):
            k = max(1, int(round(cov * len(yte))))
            hit_rate = float(yte[order][:k].mean())
            cov_rows.append({"feature_set": name, "coverage": float(cov), "n_keep": k,
                             "hit_rate": hit_rate})
        # metrics at fixed coverage 0.5 / hit rate threshold
        k50 = max(1, int(round(0.5 * len(yte))))
        hit50 = float(yte[order][:k50].mean())
        # smallest coverage achieving hit_rate >= 0.9 (if any)
        cov90 = None
        for cov, row in [(r["coverage"], r["hit_rate"]) for r in cov_rows]:
            if row >= 0.9:
                cov90 = cov
                break
        bench_rows.append({
            "feature_set": name, "model": "logistic_platt", "n_dev": len(ytr), "n_test": len(yte),
            "C": best_c, "dev_logloss": best_ll, "dev_fail_rate": float(ytr.mean()),
            "test_fail_rate": float(yte.mean()), "auc": auc, "brier": brier, "ece": ece,
            "calib_intercept": intercept, "calib_slope": slope,
            "hit_at_coverage_0.5": hit50,
            "coverage_needed_for_hit_0.9": cov90,
        })
        for r in cov_rows:
            r["model"] = "logistic_platt"
        if test_pred_rows is None:
            test_pred_rows = []
        for tid, pp, yy in zip(ftest.task_id, p, yte):
            test_pred_rows.append({"feature_set": name, "task_id": tid, "pred_hit_prob": float(pp),
                                   "hit": int(yy)})
        if name == primary_name:
            primary_pred = pd.DataFrame({"task_id": ftest.task_id, "stratum": ftest.stratum,
                                         "doi": ftest.doi, "pred_hit_prob": p, "hit": yte,
                                         "pred_fail_prob": 1 - p, "abs_dev": ftest.abs_dev})

    bench = pd.DataFrame(bench_rows)
    bench.to_csv(OUT / "risk_model_benchmark.csv", index=False)
    preds = pd.DataFrame(test_pred_rows)
    preds.to_csv(OUT / "risk_test_predictions.csv", index=False)
    primary_pred.to_csv(OUT / "risk_primary_predictions.csv", index=False)

    # risk coverage for a simple baseline: design03 risk score (composite from
    # designability_scores) evaluated on the same test tasks
    try:
        ds = pd.read_csv(ROOT / "outputs/design03/designability_scores.csv")
        dsu = ds.merge(ftest[["task_id", "fail"]], on="task_id", suffixes=("", "_new"))

        def _z(s):
            s = pd.to_numeric(s, errors="coerce")
            return (s - s.mean()) / (s.std() + 1e-12)

        risk_d3 = ((_z(-dsu.F_x) + _z(dsu.model_spread) + _z(dsu.rule_spread_x)
                    + _z(dsu.contrast_rel)) / 4.0)
        order = np.argsort(risk_d3.to_numpy())
        y = dsu.fail_new.astype(int).to_numpy()
        cov_rows = []
        for cov in np.round(np.arange(0.1, 1.01, 0.05), 2):
            k = max(1, int(round(cov * len(y))))
            cov_rows.append({"feature_set": "D3_risk_score_baseline", "coverage": float(cov),
                             "n_keep": k, "hit_rate": float(1 - y[order][:k].mean()),
                             "model": "design03_composite"})
        pd.DataFrame(cov_rows).to_csv(OUT / "baseline_d3_risk_coverage.csv", index=False)
    except Exception as e:
        print("D3 baseline coverage skipped:", e)

    # calibration curves for primary
    p = primary_pred.pred_hit_prob.to_numpy()
    y = primary_pred.hit.to_numpy().astype(float)
    bins = np.linspace(0, 1, 11)
    idx = np.clip(np.digitize(p, bins) - 1, 0, 9)
    crow = []
    for b in range(10):
        ms = idx == b
        crow.append({"bin": b, "pred_mean": float(p[ms].mean()) if ms.any() else np.nan,
                     "obs_hit_rate": float(y[ms].mean()) if ms.any() else np.nan,
                     "n": int(ms.sum())})
    pd.DataFrame(crow).to_csv(OUT / "calibration_curves.csv", index=False)

    # summary
    prim = bench[bench.feature_set == primary_name].iloc[0].to_dict()
    summary = {
        "schema": "design04.risk/v1",
        "primary_feature_set": primary_name,
        "primary": prim,
        "test_label_agreement_with_frozen_benchmark": agree,
        "dev_fail_rate": float(fdev.fail.mean()), "test_fail_rate": float(ftest.fail.mean()),
        "n_dev_tasks": len(fdev), "n_test_tasks": len(ftest),
        "D3_G3_original_threshold": {
            "hit_at_coverage_0.5": float(prim["hit_at_coverage_0.5"]),
            "threshold": 0.90,
            "met": bool(prim["hit_at_coverage_0.5"] >= 0.90),
            "note": "D3-G3 remains FAIL unless >=0.90 at 50% coverage",
        },
        "D4_G3_criteria": {
            "brier_le_0.20": bool(prim["brier"] <= 0.20),
            "ece_le_0.10": bool(prim["ece"] <= 0.10),
            "calib_slope_in_0.7_1.3": bool(0.7 <= prim["calib_slope"] <= 1.3),
        },
        "note": "features are design-time only; dev-trained, independent 21-DOI test; "
                "calibration uses dev OOF Platt scaling; no multiple-comparison correction across feature sets",
    }
    (OUT / "risk_summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False),
                                           encoding="utf-8")
    print(bench.round(3).to_string(index=False))
    print(json.dumps(summary, indent=1)[:1500])


if __name__ == "__main__":
    main()
