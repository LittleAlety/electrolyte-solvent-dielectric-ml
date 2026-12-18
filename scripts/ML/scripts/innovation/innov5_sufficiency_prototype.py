#!/usr/bin/env python
"""INNOVATION-5 prototype: uncertainty quantification and risk-coverage across
physical information levels on the expanded n=79 neutral dielectric set, plus a
domain-shift test on the 73-molecule NBS514 compilation-disjoint benchmark.

Information levels (available on n=79):
  L0  structure descriptors + T -> eps (M0, ridge LOOCV)
  L1  structure + DFT dipole + gap -> eps (M1, ridge LOOCV)
  L2  predicted log g_eff -> Kirkwood-Frohlich inversion (M4, needs rho, n_D)  [conditional]
  L2b physics g=1 (M2, needs rho, n_D)                                       [conditional]
  L3  explicit MD/association: not available for these molecules (NOT_TESTED)

Uncertainty proxies:
  * conformal residual quantile (90%, from LOOCV residuals)
  * bootstrap spread of the ridge model (B=100 resamples per held-out molecule)
  * applicability-domain (AD) distance: mean standardised distance to k=5 nearest
    training molecules
  * model disagreement across L0/L1/L2 predictions

External domain-shift test:
  * M0 fitted on n=79, applied to the 73 NBS514 molecules
  * the LOOCV conformal 90% half-width from n=79 is applied to the 73 -> coverage
  * AD-distance gating: keep molecules with AD distance <= the 95th percentile of
    the n=79 LOO AD distances; report MAE / coverage / rejected fraction

Outputs: outputs/innovation/innov5/innov5_sufficiency_prototype.json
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

OUT = ROOT / "outputs/innovation/innov5"
TR = ROOT / "outputs/innovation/innov2/innov2_expanded_g_eff.csv"
DIE = ROOT / "data/dielectric_v04.csv"
DFT = ROOT / "outputs/b100/dft_descriptors_b100.csv"
BM = ROOT / "outputs/innovation/innov1/nbs514_independent_benchmark_v1.csv"
SEED = 20261216


def struct_desc(smiles):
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


def standardize(Xtr, Xte):
    mu = Xtr.mean(0); sd = Xtr.std(0); sd[sd == 0] = 1.0
    return (Xtr - mu) / sd, (Xte - mu) / sd


def fit_ridge(X, y, alpha=1.0):
    mu = X.mean(0); sd = X.std(0); sd[sd == 0] = 1.0
    Z = (X - mu) / sd
    A = np.hstack([np.ones((len(Z), 1)), Z])
    reg = np.eye(A.shape[1]) * alpha; reg[0, 0] = 0.0
    w = np.linalg.solve(A.T @ A + reg, A.T @ y)
    return mu, sd, w


def apply_ridge(mu, sd, w, X):
    Z = (X - mu) / sd
    A = np.hstack([np.ones((len(Z), 1)), Z])
    return A @ w


def loocv_with_unc(X0, X1, y, rho, mw, T, einf, muD, alpha=1.0, B=100, seed=SEED):
    """LOOCV predictions and bootstrap std for M0, M1, M4 (and M2)."""
    n = len(y)
    preds = {k: np.zeros(n) for k in ("M0", "M1", "M4", "M2")}
    stds = {k: np.zeros(n) for k in ("M0", "M1", "M4")}
    rng = np.random.default_rng(seed)
    for i in range(n):
        tr = np.ones(n, bool); tr[i] = False
        X0t, X0i = X0[tr], X0[i:i + 1]
        X1t, X1i = X1[tr], X1[i:i + 1]
        # point predictions
        for name, Xt, Xi in (("M0", X0t, X0i), ("M1", X1t, X1i)):
            m0, s0, w = fit_ridge(Xt, y[tr], alpha)
            preds[name][i] = float(apply_ridge(m0, s0, w, Xi)[0])
        m0, s0, w = fit_ridge(X1t, np.log(np.maximum(g[tr], 1e-9)), alpha)
        plog = float(np.clip(apply_ridge(m0, s0, w, X1i)[0],
                             np.log(np.maximum(g[tr], 1e-9)).min(),
                             np.log(np.maximum(g[tr], 1e-9)).max()))
        preds["M4"][i] = epsilon_from_g(math.exp(plog), muD[i], rho[i], mw[i] / 1000.0, T[i], einf[i])
        preds["M2"][i] = epsilon_from_g(1.0, muD[i], rho[i], mw[i] / 1000.0, T[i], einf[i])
        # bootstrap spreads
        bs = {k: [] for k in ("M0", "M1", "M4")}
        idx_tr = np.where(tr)[0]
        for _ in range(B):
            j = rng.choice(len(idx_tr), size=len(idx_tr), replace=True)
            m0, s0, w = fit_ridge(X0t[j], y[tr][j], alpha)
            bs["M0"].append(float(apply_ridge(m0, s0, w, X0i)[0]))
            m1, s1, w1 = fit_ridge(X1t[j], y[tr][j], alpha)
            bs["M1"].append(float(apply_ridge(m1, s1, w1, X1i)[0]))
            m2, s2, w2 = fit_ridge(X1t[j], np.log(np.maximum(g[tr][j], 1e-9)), alpha)
            pl2 = float(np.clip(apply_ridge(m2, s2, w2, X1i)[0],
                                np.log(np.maximum(g[tr][j], 1e-9)).min(),
                                np.log(np.maximum(g[tr][j], 1e-9)).max()))
            bs["M4"].append(epsilon_from_g(math.exp(pl2), muD[i], rho[i], mw[i] / 1000.0, T[i], einf[i]))
        for k in bs:
            stds[k][i] = float(np.std(bs[k]))
    return preds, stds


def knn_dist(Xtr, Xte, k=5):
    """Mean standardised Euclidean distance to k nearest training points."""
    mu = Xtr.mean(0); sd = Xtr.std(0); sd[sd == 0] = 1.0
    Ztr = (Xtr - mu) / sd; Zte = (Xte - mu) / sd
    d = np.sqrt(((Zte[:, None, :] - Ztr[None, :, :]) ** 2).sum(2))
    d.sort(axis=1)
    return d[:, :k].mean(axis=1)


def conformal_q(absres, level=0.9):
    return float(np.quantile(absres, level))


def risk_coverage(unc, abs_err, fracs):
    order = np.argsort(unc)
    n = len(unc)
    rows = []
    for f in fracs:
        m = max(1, int(round(f * n)))
        idx = order[:m]
        rows.append({"frac_retained": f, "n": int(m),
                     "MAE_retained": float(np.mean(abs_err[idx]))})
    return rows


def spearman(a, b):
    ra = pd.Series(a).rank().to_numpy(); rb = pd.Series(b).rank().to_numpy()
    return float(np.corrcoef(ra, rb)[0, 1])


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    exp = pd.read_csv(TR)
    die = pd.read_csv(DIE).drop_duplicates("inchikey").set_index("inchikey")
    dft = pd.read_csv(DFT).drop_duplicates("inchikey").set_index("inchikey")
    exp["smiles"] = exp.inchikey.map(die.smiles)
    exp["gap"] = exp.inchikey.map(dft.dft_homo_lumo_gap_ev)
    exp = exp.dropna(subset=["smiles", "gap"]).reset_index(drop=True)
    n = len(exp)

    global g
    g = exp.g_eff.to_numpy(float)
    Xs = struct_desc(exp.smiles.tolist())
    T = exp.T_K.to_numpy(float)
    muD = exp.mu_D_dft.to_numpy(float)
    rho = exp.density_kg_m3.to_numpy(float)
    mw = exp.mw_g_mol.to_numpy(float)
    einf = exp.eps_inf.to_numpy(float)
    y = exp.epsilon.to_numpy(float)
    X0 = np.hstack([Xs, T[:, None]])
    X1 = np.hstack([Xs, T[:, None], muD[:, None], exp.gap.to_numpy(float)[:, None]])

    preds, stds = loocv_with_unc(X0, X1, y, rho, mw, T, einf, muD)
    # AD distances (LOO): distance to 5 nearest training molecules
    ad = np.zeros(n)
    for i in range(n):
        tr = np.ones(n, bool); tr[i] = False
        ad[i] = float(knn_dist(X0[tr], X0[i:i + 1])[0])

    res = {"schema": "innov5.sufficiency_prototype/v1", "n": n, "levels": {}}
    for name in ("M0", "M1", "M4", "M2"):
        e = preds[name] - y
        abs_e = np.abs(e)
        q90 = conformal_q(abs_e, 0.9)
        cover = float(np.mean(abs_e <= q90))
        d = {"MAE": float(abs_e.mean()), "RMSE": float(np.sqrt((e ** 2).mean())),
             "bias": float(e.mean()), "conformal_q90_halfwidth": q90,
             "in_sample_LOOCV_coverage": cover,
             "spearman_abs_err_vs_AD_dist": spearman(ad, abs_e)}
        if name in stds:
            d["spearman_abs_err_vs_bootstrap_std"] = spearman(stds[name], abs_e)
            d["risk_coverage_bootstrap_std"] = risk_coverage(stds[name], abs_e,
                                                             [1.0, 0.8, 0.6, 0.4, 0.2])
            d["risk_coverage_AD_dist"] = risk_coverage(ad, abs_e, [1.0, 0.8, 0.6, 0.4, 0.2])
        # model disagreement: std over the other model predictions
        others = [preds[k] for k in ("M0", "M1", "M4") if k != name]
        d["spearman_abs_err_vs_disagreement"] = spearman(np.std(others, axis=0), abs_e)
        res["levels"][name] = d

    # ---------- external domain shift: M0 trained on n=79 -> 73 NBS514 ----------
    bm = pd.read_csv(BM)
    Xb = struct_desc(bm.smiles.tolist())
    X0b = np.hstack([Xb, bm.T_K.to_numpy(float)[:, None]])
    mu, sd, w = fit_ridge(X0, y)
    pred_b = apply_ridge(mu, sd, w, X0b)
    yb = bm.dielectric.to_numpy(float)
    e_b = pred_b - yb
    abs_e_b = np.abs(e_b)
    q90_m0 = conformal_q(np.abs(preds["M0"] - y), 0.9)
    ad_b = knn_dist(X0, X0b)
    thr = float(np.quantile(ad, 0.95))
    keep = ad_b <= thr
    ext = {
        "source": "NBS514 compilation-disjoint 73 molecules; M0 trained on n=79",
        "n": int(len(bm)), "MAE": float(abs_e_b.mean()),
        "RMSE": float(np.sqrt((e_b ** 2).mean())), "bias": float(e_b.mean()),
        "conformal_q90_from_train_LOOCV": q90_m0,
        "external_coverage_at_that_halfwidth": float(np.mean(abs_e_b <= q90_m0)),
        "AD_threshold_95pct_train": thr,
        "n_kept_by_AD": int(keep.sum()), "n_rejected_by_AD": int((~keep).sum()),
        "MAE_kept": float(abs_e_b[keep].mean()) if keep.any() else None,
        "MAE_rejected": float(abs_e_b[~keep].mean()) if (~keep).any() else None,
        "coverage_kept": float(np.mean(abs_e_b[keep] <= q90_m0)) if keep.any() else None,
        "spearman_abs_err_vs_AD_dist_external": spearman(ad_b, abs_e_b),
        "risk_coverage_AD_external": risk_coverage(ad_b, abs_e_b, [1.0, 0.8, 0.6, 0.4, 0.2]),
    }
    res["external_nbs514_M0_domain_shift"] = ext
    res["notes"] = [
        "n=79 LOOCV: conformal q90 computed on the same LOOCV residuals -> in-sample coverage is ~90% by construction (not an independent coverage test)",
        "the 73-molecule NBS514 external set is an independent-molecule but not primary-source-independent test",
        "L3 (explicit MD/association) NOT TESTED for these molecules; no MD data matched to n=79",
        "physical level comparison is confounded: L2 models use measured rho and n_D (conditional scenario), L0/L1 do not",
    ]
    (OUT / "innov5_sufficiency_prototype.json").write_text(
        json.dumps(res, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(res, indent=1, ensure_ascii=False)[:5000])


if __name__ == "__main__":
    main()
