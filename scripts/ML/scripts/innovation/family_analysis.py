#!/usr/bin/env python
"""INNOVATION-1/2/5: chemical-family stratification of the n=79 set and the external
NBS514 (73) / COMBAT (8) checks, plus a Morgan-fingerprint ridge alternative to the
descriptor M0 model.

Findings to verify:
  * which families the n=79 training set covers;
  * per-family LOOCV MAE of M0 (structure), M1 (structure+DFT), M4 (predicted g);
  * which external molecules belong to families absent from the training set;
  * whether a Morgan-fingerprint ridge improves in-distribution and external MAE.

Outputs:
  outputs/innovation/innov1/family_analysis.json
  outputs/innovation/innov1/family_analysis_predictions.csv
"""

from __future__ import annotations

import json
import math
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import Crippen, Descriptors, rdFingerprintGenerator, rdMolDescriptors

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
sys.path.insert(0, str(ROOT / "scripts/innovation"))
from innov2_g_eff import epsilon_from_g  # noqa: E402

OUT = ROOT / "outputs/innovation/innov1"
TR = ROOT / "outputs/innovation/innov2/innov2_expanded_g_eff.csv"
DIE = ROOT / "data/dielectric_v04.csv"
DFT = ROOT / "outputs/b100/dft_descriptors_b100.csv"
NB_PRED = OUT / "structure_model_on_nbs514_predictions.csv"
CB_PRED = OUT / "combat_m0_predictions.csv"

FAMILY_SMARTS = [
    ("amide", "[CX3](=O)[NX3]"),
    ("phosphate", "[PX4](=O)"),
    ("sulfone", "[#16](=O)(=O)"),
    ("sulfite", "[#16](=O)([OX2])[OX2]"),
    ("sulfoxide", "[#16](=O)"),
    ("carbonate", "[CX3](=O)([OX2])[OX2]"),
    ("carboxylic_acid", "[CX3](=O)[OX2H]"),
    ("ester", "[CX3](=O)[OX2][#6]"),
    ("ketone", "[#6][CX3](=O)[#6]"),
    ("aldehyde", "[CX3H1](=O)[#6]"),
    ("nitrile", "[CX2]#N"),
    ("nitro", "[N+](=O)[O-]"),
    ("alcohol", "[OX2H]"),
    ("ether", "[OD2]([#6])[#6]"),
    ("halide", "[#6][F,Cl,Br,I]"),
    ("disulfide", "[#16X2][#16X2]"),
    ("aromatic", "a"),
]


def family(smiles, name=""):
    m = Chem.MolFromSmiles(smiles) if isinstance(smiles, str) and smiles else None
    if m is None:
        return "unknown"
    for fam, sm in FAMILY_SMARTS:
        if m.HasSubstructMatch(Chem.MolFromSmarts(sm)):
            return fam
    return "alkane"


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


def apply_ridge(mu, sd, w, X):
    Z = (X - mu) / sd
    return np.hstack([np.ones((len(Z), 1)), Z]) @ w


def main():
    exp = pd.read_csv(TR)
    die = pd.read_csv(DIE).drop_duplicates("inchikey").set_index("inchikey")
    dft = pd.read_csv(DFT).drop_duplicates("inchikey").set_index("inchikey")
    exp["smiles"] = exp.inchikey.map(die.smiles)
    exp["gap"] = exp.inchikey.map(dft.dft_homo_lumo_gap_ev)
    exp = exp.dropna(subset=["smiles", "gap"]).reset_index(drop=True)
    n = len(exp)
    exp["family"] = [family(s) for s in exp.smiles]
    train_fams = set(exp.family)

    # LOOCV point predictions for M0, M1, M4
    Xs = desc(exp.smiles.tolist())
    T = exp.T_K.to_numpy(float)
    y = exp.epsilon.to_numpy(float)
    muD = exp.mu_D_dft.to_numpy(float); rho = exp.density_kg_m3.to_numpy(float)
    mw = exp.mw_g_mol.to_numpy(float); einf = exp.eps_inf.to_numpy(float)
    g = exp.g_eff.to_numpy(float)
    X0 = np.hstack([Xs, T[:, None]])
    X1 = np.hstack([Xs, T[:, None], muD[:, None], exp.gap.to_numpy(float)[:, None]])
    p0 = np.zeros(n); p1 = np.zeros(n); p4 = np.zeros(n)
    for i in range(n):
        tr = np.ones(n, bool); tr[i] = False
        m, s, w = fit_ridge(X0[tr], y[tr]); p0[i] = apply_ridge(m, s, w, X0[i:i + 1])[0]
        m, s, w = fit_ridge(X1[tr], y[tr]); p1[i] = apply_ridge(m, s, w, X1[i:i + 1])[0]
        lg = np.log(np.maximum(g[tr], 1e-9))
        m, s, w = fit_ridge(X1[tr], lg)
        pl = float(np.clip(apply_ridge(m, s, w, X1[i:i + 1])[0], lg.min(), lg.max()))
        p4[i] = epsilon_from_g(math.exp(pl), muD[i], rho[i], mw[i] / 1000.0, T[i], einf[i])
    exp["M0_pred"] = p0; exp["M1_pred"] = p1; exp["M4_pred"] = p4
    exp["M0_abs"] = np.abs(p0 - y); exp["M1_abs"] = np.abs(p1 - y); exp["M4_abs"] = np.abs(p4 - y)

    fam_stats = {}
    for fam, gg in exp.groupby("family"):
        fam_stats[fam] = {"n": int(len(gg)),
                          "M0_MAE": float(gg.M0_abs.mean()),
                          "M1_MAE": float(gg.M1_abs.mean()),
                          "M4_MAE": float(gg.M4_abs.mean())}

    # external: NBS514
    nbp = pd.read_csv(NB_PRED)
    nbp["family"] = [family(s) for s in nbp.smiles]
    nbp["in_train_family"] = nbp.family.isin(train_fams)
    nbp["abs_err"] = np.abs(nbp.eps_pred_M0_train79 - nbp.dielectric)

    nb_fam = {fam: {"n": int(len(gg)), "MAE": float(gg.abs_err.mean()),
                    "in_train_family": bool(fam in train_fams)}
              for fam, gg in nbp.groupby("family")}
    nb_supported = nbp[nbp.in_train_family]; nb_unseen = nbp[~nbp.in_train_family]

    # external: COMBAT (new 8 + all 56 for families)
    cbp = pd.read_csv(CB_PRED)
    cbp["family"] = [family(s) for s in cbp.smiles]
    cbp["in_train_family"] = cbp.family.isin(train_fams)
    has = cbp.De.notna()
    newm = has & (~cbp.in_v04)
    cb_new = cbp[newm].copy()
    cb_new["abs_err"] = np.abs(cb_new.eps_pred_M0 - cb_new.De)
    cb_fam = {fam: {"n": int(len(gg)), "MAE": float(gg.abs_err.mean()),
                    "in_train_family": bool(fam in train_fams)}
              for fam, gg in cb_new.groupby("family")}
    cb_sup = cb_new[cb_new.in_train_family]; cb_un = cb_new[~cb_new.in_train_family]

    # Morgan fingerprint ridge alternative (dual form)
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)

    def fps(smiles):
        X = np.zeros((len(smiles), 2048))
        for i, s in enumerate(smiles):
            m = Chem.MolFromSmiles(s)
            if m is not None:
                X[i] = gen.GetCountFingerprintAsNumPy(m)
        return np.hstack([X, (np.zeros((len(X), 1)))])  # placeholder

    def dual_pred(Xtr, ytr, Xte, alpha):
        xm = Xtr.mean(0); ym = ytr.mean()
        Z = Xtr - xm; yc = ytr - ym
        K = Z @ Z.T
        a = np.linalg.solve(K + alpha * np.eye(len(Z)), yc)
        return (Xte - xm) @ Z.T @ a + ym

    Xf_tr = fps(exp.smiles.tolist())[:, :-1]
    Xf_tr = np.hstack([Xf_tr, (T / 100.0)[:, None]])
    nbdf = pd.read_csv(OUT / "nbs514_independent_benchmark_v1.csv")
    nb_smiles = nbdf.smiles.tolist()
    nb_T = nbdf.T_K.to_numpy(float)
    Xf_nb = np.hstack([fps(nb_smiles)[:, :-1], (nb_T / 100.0)[:, None]])
    cbp_smiles = cbp.smiles.tolist()
    cbT = cbp["T_used"].to_numpy(float)
    Xf_cb = np.hstack([fps(cbp_smiles)[:, :-1], (cbT / 100.0)[:, None]])

    fp_res = {}
    for alpha in (10.0, 50.0, 200.0):
        # LOOCV
        n_ = len(y); pr = np.zeros(n_)
        for i in range(n_):
            m = np.ones(n_, bool); m[i] = False
            pr[i] = dual_pred(Xf_tr[m], y[m], Xf_tr[i:i + 1], alpha)[0]
        nb_true = pd.read_csv(OUT / "nbs514_independent_benchmark_v1.csv").dielectric.to_numpy(float)
        prnb = dual_pred(Xf_tr, y, Xf_nb, alpha)
        prcb = dual_pred(Xf_tr, y, Xf_cb, alpha)
        e8 = prcb[newm.to_numpy()] - cb_new.De.to_numpy()
        fp_res[str(alpha)] = {
            "LOOCV_MAE": float(np.abs(pr - y).mean()),
            "NBS514_MAE": float(np.abs(prnb - nb_true).mean()),
            "COMBAT8_MAE": float(np.abs(e8).mean()),
            "n_negative_all56": int((prcb < 0).sum()),
        }

    res = {
        "schema": "innov1/5.family_analysis/v1",
        "n": n,
        "family_counts_train": dict(Counter(exp.family).most_common()),
        "per_family_LOOCV_MAE": fam_stats,
        "external_nbs514": {
            "n": int(len(nbp)),
            "per_family": nb_fam,
            "n_in_train_family": int(len(nb_supported)),
            "MAE_in_train_family": float(nb_supported.abs_err.mean()) if len(nb_supported) else None,
            "n_unseen_family": int(len(nb_unseen)),
            "MAE_unseen_family": float(nb_unseen.abs_err.mean()) if len(nb_unseen) else None,
        },
        "external_combat_new8": {
            "n": int(len(cb_new)),
            "per_family": cb_fam,
            "n_in_train_family": int(len(cb_sup)),
            "MAE_in_train_family": float(cb_sup.abs_err.mean()) if len(cb_sup) else None,
            "n_unseen_family": int(len(cb_un)),
            "MAE_unseen_family": float(cb_un.abs_err.mean()) if len(cb_un) else None,
        },
        "morgan_fp_ridge": fp_res,
        "caveats": ["family = single priority SMARTS class (may hide multi-functional structure)",
                    "n=79 LOOCV; external NBS514 73 / COMBAT 8",
                    "fp model alpha chosen over a small grid; show all for transparency"],
    }
    (OUT / "family_analysis.json").write_text(json.dumps(res, indent=2, ensure_ascii=False),
                                              encoding="utf-8")
    exp[["inchikey", "name", "family", "epsilon", "M0_pred", "M1_pred", "M4_pred"]].to_csv(
        OUT / "family_analysis_predictions.csv", index=False)
    print(json.dumps(res, indent=1, ensure_ascii=False)[:5000])


if __name__ == "__main__":
    main()
