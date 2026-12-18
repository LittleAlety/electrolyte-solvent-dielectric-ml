#!/usr/bin/env python
"""INNOVATION-5: leave-one-family-out (LOFO) evaluation on n=79 and a family-based
L4 rejection policy evaluated on the two external sets (NBS514 73, COMBAT 8).

LOFO asks: how well do the models do on a *previously unseen chemical family*?
That is the relevant test for the L4 decision "our training data does not cover
this chemistry -> request experiment".

Policy evaluated:
  accept iff family(compound) is present in the n=79 training families.
Metrics: acceptance coverage, MAE accepted / rejected, share of |error|>10,
compared with accept-all.

Outputs: outputs/innovation/innov5/lofo_family_policy.json
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import Crippen, Descriptors, rdMolDescriptors

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
sys.path.insert(0, str(ROOT / "scripts/innovation"))
from innov2_g_eff import epsilon_from_g  # noqa: E402
from family_analysis import family  # noqa: E402

OUT = ROOT / "outputs/innovation/innov5"
TR = ROOT / "outputs/innovation/innov2/innov2_expanded_g_eff.csv"
DIE = ROOT / "data/dielectric_v04.csv"
DFT = ROOT / "outputs/b100/dft_descriptors_b100.csv"
NB = ROOT / "outputs/innovation/innov1/structure_model_on_nbs514_predictions.csv"
CB = ROOT / "outputs/innovation/innov1/combat_m0_predictions.csv"


def desc(smiles):
    rows = []
    for s in smiles:
        m = Chem.MolFromSmiles(s) if isinstance(s, str) and s else None
        if m is None:
            rows.append([np.nan] * 10); continue
        rows.append([Descriptors.MolWt(m), rdMolDescriptors.CalcTPSA(m),
                     rdMolDescriptors.CalcNumHBD(m), rdMolDescriptors.CalcNumHBA(m),
                     rdMolDescriptors.CalcNumRotatableBonds(m), rdMolDescriptors.CalcNumRings(m),
                     rdMolDescriptors.CalcNumAromaticRings(m),
                     rdMolDescriptors.CalcFractionCSP3(m), Crippen.MolLogP(m),
                     m.GetNumHeavyAtoms()])
    return np.array(rows, float)


def fit_ridge(X, y, alpha=1.0):
    mu = X.mean(0); sd = X.std(0); sd[sd == 0] = 1.0
    Z = (X - mu) / sd
    A = np.hstack([np.ones((len(Z), 1)), Z])
    reg = np.eye(A.shape[1]) * alpha; reg[0, 0] = 0.0
    w = np.linalg.solve(A.T @ A + reg, A.T @ y)
    return mu, sd, w


def apply_ridge(m, s, w, X):
    Z = (X - m) / s
    return np.hstack([np.ones((len(Z), 1)), Z]) @ w


def main():
    exp = pd.read_csv(TR)
    die = pd.read_csv(DIE).drop_duplicates("inchikey").set_index("inchikey")
    dft = pd.read_csv(DFT).drop_duplicates("inchikey").set_index("inchikey")
    exp["smiles"] = exp.inchikey.map(die.smiles)
    exp["gap"] = exp.inchikey.map(dft.dft_homo_lumo_gap_ev)
    exp = exp.dropna(subset=["smiles", "gap"]).reset_index(drop=True)
    exp["family"] = [family(s) for s in exp.smiles]
    n = len(exp)
    train_fams = set(exp.family)

    Xs = desc(exp.smiles.tolist())
    T = exp.T_K.to_numpy(float); y = exp.epsilon.to_numpy(float)
    muD = exp.mu_D_dft.to_numpy(float); rho = exp.density_kg_m3.to_numpy(float)
    mw = exp.mw_g_mol.to_numpy(float); einf = exp.eps_inf.to_numpy(float)
    g = exp.g_eff.to_numpy(float)
    X0 = np.hstack([Xs, T[:, None]])
    X1 = np.hstack([Xs, T[:, None], muD[:, None], exp.gap.to_numpy(float)[:, None]])

    # ---------- LOFO: hold out all molecules of a family ----------
    fams = sorted(train_fams)
    lofo = {}
    pooled_err_M0, pooled_err_M1, pooled_err_M4 = [], [], []
    pooled_y = []
    for fam in fams:
        te = (exp.family == fam).to_numpy()
        tr = ~te
        if te.sum() == 0 or tr.sum() < 5:
            continue
        ytr = y[tr]
        m0, s0, w0 = fit_ridge(X0[tr], ytr)
        p0 = apply_ridge(m0, s0, w0, X0[te])
        m1, s1, w1 = fit_ridge(X1[tr], ytr)
        p1 = apply_ridge(m1, s1, w1, X1[te])
        lg = np.log(np.maximum(g[tr], 1e-9))
        mg, sg, wg = fit_ridge(X1[tr], lg)
        plog = np.clip(apply_ridge(mg, sg, wg, X1[te]), lg.min(), lg.max())
        p4 = np.array([epsilon_from_g(math.exp(plog[i]), muD[te][i], rho[te][i],
                                      mw[te][i] / 1000.0, T[te][i], einf[te][i])
                       for i in range(int(te.sum()))])
        yte = y[te]
        lofo[fam] = {"n": int(te.sum()),
                     "M0_MAE": float(np.abs(p0 - yte).mean()),
                     "M1_MAE": float(np.abs(p1 - yte).mean()),
                     "M4_MAE": float(np.abs(p4 - yte).mean())}
        pooled_err_M0 += list(np.abs(p0 - yte)); pooled_err_M1 += list(np.abs(p1 - yte))
        pooled_err_M4 += list(np.abs(p4 - yte)); pooled_y += list(yte)

    res = {
        "schema": "innov5.lofo_family_policy/v1",
        "n": int(n),
        "train_families": sorted(train_fams),
        "lofo_per_family": lofo,
        "lofo_overall": {
            "n": int(len(pooled_y)),
            "M0_MAE": float(np.mean(pooled_err_M0)),
            "M1_MAE": float(np.mean(pooled_err_M1)),
            "M4_MAE": float(np.mean(pooled_err_M4)),
            "LOOCV_reference": {"M0": 11.036, "M1": 9.525, "M4": 6.963},
        },
    }

    # ---------- external family gate ----------
    nb = pd.read_csv(NB)
    nb["family"] = [family(s) for s in nb.smiles]
    nb["seen_family"] = nb.family.isin(train_fams)
    nb["abs_err"] = np.abs(nb.eps_pred_M0_train79 - nb.dielectric)

    cb = pd.read_csv(CB)
    cb["family"] = [family(s) for s in cb.smiles]
    cb["seen_family"] = cb.family.isin(train_fams)
    has = cb.De.notna()
    cbnew = cb[has & (~cb.in_v04)].copy()
    cbnew["abs_err"] = np.abs(cbnew.eps_pred_M0 - cbnew.De)

    def gate(df, err_col):
        acc = df[df.seen_family]; rej = df[~df.seen_family]
        out = {"n": int(len(df)), "n_accept": int(len(acc)), "n_reject": int(len(rej)),
               "accept_coverage": float(len(acc) / len(df)) if len(df) else None,
               "MAE_accept_all": float(df[err_col].mean()) if len(df) else None,
               "MAE_accept": float(acc[err_col].mean()) if len(acc) else None,
               "MAE_reject": float(rej[err_col].mean()) if len(rej) else None,
               "share_err_gt_10_accept_all": float((df[err_col] > 10).mean()) if len(df) else None,
               "share_err_gt_10_accept": float((acc[err_col] > 10).mean()) if len(acc) else None,
               "max_err_accept": float(acc[err_col].max()) if len(acc) else None,
               "rejected_families": sorted(rej.family.unique().tolist()),
               "min_family_support_accept": int(min(
                   (exp.family == f).sum() for f in acc.family.unique())) if len(acc) else None}
        return out

    res["external_nbs514_family_gate_M0"] = gate(nb, "abs_err")
    res["external_combat8_family_gate_M0"] = gate(cbnew, "abs_err")
    res["external_combat56_negative_predictions"] = int((cb.eps_pred_M0 < 0).sum())
    res["caveats"] = [
        "LOFO removes an entire chemical family; families with small n (2-4) give noisy per-family MAE",
        "family classification is a single-label SMARTS heuristic",
        "NBS514 compilation-disjoint but not primary-source independent; COMBAT8 has De conflicts (NMA/ACN excluded elsewhere)",
        "family gate only tests seen vs unseen family labels; within-family failures (e.g. HCN nitrile) still occur",
    ]
    (OUT / "lofo_family_policy.json").write_text(
        json.dumps(res, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(res, indent=1, ensure_ascii=False)[:5000])


if __name__ == "__main__":
    main()
