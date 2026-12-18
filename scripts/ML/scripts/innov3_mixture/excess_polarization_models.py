#!/usr/bin/env python
"""INNOVATION-3 prototype: symmetry- and endpoint-consistent excess-polarization
models for binary solvent mixtures, evaluated leave-one-binary-system-out.

Physical frame
--------------
For a binary mixture we define a polarization coordinate P(eps):
  * Clausius-Mossotti  P = (eps-1)/(eps+2)      (dimensionless; per unit volume)
  * logarithmic        P = ln(eps)              (Lichtenecker frame)

The ideal (volume-additive) reference is P_ref = phi*P1 + (1-phi)*P2 with phi the
ideal volume fraction from pure molar volumes at the same temperature.  This is the
existing Lichtenecker (log frame) / Clausius-Mossotti (CM frame) baseline.

The excess model adds a symmetric composition-dependent term
    P(x) = P_ref(x) + x*(1-x) * theta(z)
where z uses only chemistry/pure-component information (H-bond class, pure epsilon
contrast), so endpoints x=0,1 are exact and A<->B swap symmetry holds (x(1-x) is
symmetric; phi swaps; contrast is symmetric).  theta(z) = w0 + w1*z1 + ... is
fitted by least squares in P-space with EQUAL WEIGHT PER BINARY SYSTEM (so a
system with 105 composition points does not dominate).

Checks
------
* LOBO: leave one binary pair (system) out.
* LODO: leave one source DOI out.
* LOMO: leave one molecule out (drops every pair containing it).
* External: frozen DOI 10.1021/acs.jced.8b00755 (NOT in the 36-pair development set).

Outputs (outputs/innov3_mixture/):
  innov3_lobo_predictions.csv
  innov3_results.json
  innov3_summary.md
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
MAIN = ROOT / "outputs/b750_completion/mixtures/mixture_cm_corrected.csv"
INDEP = ROOT / "outputs/b752_mixture/independent_mixture_points.csv"
OUT = ROOT / "outputs/innov3_mixture"

BASELINES = ["epsilon_linear", "epsilon_lichtenecker", "epsilon_cm_corrected"]


def cm_f(e):
    return (e - 1.0) / (e + 2.0)


def cm_inv(p):
    return (1.0 + 2.0 * p) / (1.0 - p)


def log_f(e):
    return np.log(e)


def log_inv(p):
    return np.exp(p)


COORDS = {
    "cm": (cm_f, cm_inv, lambda e: (e - 1.0) / (e + 2.0), lambda p: (1.0 + 2.0 * p) / (1.0 - p)),
    "log": (np.log, np.exp, np.log, np.exp),
}


def build_features(df):
    """Symmetric chemistry-only features for excess term theta(z)."""
    e1 = df["epsilon_1_pure"].to_numpy(float)
    e2 = df["epsilon_2_pure"].to_numpy(float)
    x = df["x1"].to_numpy(float)
    h = (df["association_class"].astype(str) == "PROTIC_PRESENT").to_numpy(float)
    c = np.abs(np.log(e1 / e2))
    c2 = np.abs(e1 - e2)
    df["h"] = h
    df["contrast_log"] = c
    df["contrast_abs"] = c2
    return {
        "x": x,
        "h": h,
        "contrast_log": c,
        "contrast_abs": c2,
    }


def ref_prediction(df, coord):
    f, inv, _, _ = COORDS[coord]
    e1 = df["epsilon_1_pure"].to_numpy(float)
    e2 = df["epsilon_2_pure"].to_numpy(float)
    phi = df["phi1"].to_numpy(float)
    g = phi * f(e1) + (1.0 - phi) * f(e2)
    # clamp to physical domain before inversion (should not trigger for real data)
    if coord == "cm":
        g = np.clip(g, 1e-6, 0.995)
        eps = inv(g)
    else:
        eps = inv(g)
    return eps, g


def fit_theta(df, coord, features):
    """Fit theta = W @ design in P-space, equal weight per binary pair."""
    f, _, _, _ = COORDS[coord]
    e1 = df["epsilon_1_pure"].to_numpy(float)
    e2 = df["epsilon_2_pure"].to_numpy(float)
    phi = df["phi1"].to_numpy(float)
    x = df["x1"].to_numpy(float)
    emeas = df["epsilon_meas"].to_numpy(float)
    g_meas = f(emeas)
    g_ref = phi * f(e1) + (1.0 - phi) * f(e2)

    pairs = list(zip(df["ik1"].astype(str), df["ik2"].astype(str)))
    pair_ids = pd.Series(pairs).astype(str)
    counts = pair_ids.value_counts()
    w = x * (1.0 - x)
    sw = 1.0 / pair_ids.map(counts).to_numpy(float)  # equal system weight
    y = g_meas - g_ref
    cols = [x * (1.0 - x)]
    for nm in features:
        cols.append(x * (1.0 - x) * df[nm].to_numpy(float))
    X = np.column_stack(cols)
    Xw = X * np.sqrt(sw)[:, None]
    yw = y * np.sqrt(sw)
    coef, *_ = np.linalg.lstsq(Xw, yw, rcond=None)
    return coef


def predict(df, coord, coef, features):
    f, inv, _, _ = COORDS[coord]
    e1 = df["epsilon_1_pure"].to_numpy(float)
    e2 = df["epsilon_2_pure"].to_numpy(float)
    phi = df["phi1"].to_numpy(float)
    x = df["x1"].to_numpy(float)
    g_ref = phi * f(e1) + (1.0 - phi) * f(e2)
    cols = [x * (1.0 - x)]
    for nm in features:
        cols.append(x * (1.0 - x) * df[nm].to_numpy(float))
    X = np.column_stack(cols)
    g = g_ref + X @ coef
    invalid = 0
    if coord == "cm":
        bad = (g <= 0) | (g >= 0.999)
        invalid = int(bad.sum())
        g = np.clip(g, 1e-9, 0.999)
    else:
        bad = g > 20
        invalid = int(bad.sum())
        g = np.clip(g, -5, 20)
    eps = inv(g)
    return eps, invalid


def evaluate(df, pred, label, group_cols):
    """Write per-point predictions and return aggregate metrics."""
    out = df[["doi", "T_K", "ik1", "ik2", "x1", "phi1", "epsilon_meas"]].copy()
    out["pair"] = out["ik1"].astype(str) + "|" + out["ik2"].astype(str)
    out["pred"] = pred
    out["abs_err"] = np.abs(pred - df["epsilon_meas"].to_numpy(float))
    pair_mae = out.groupby("pair")["abs_err"].mean()
    return out, pair_mae, label


def bootstrap_delta(pair_mae_model: pd.Series, pair_mae_base: pd.Series, n=4000, seed=20261216):
    d = (pair_mae_model - pair_mae_base).dropna().to_numpy(float)
    rng = np.random.default_rng(seed)
    draws = rng.choice(d, size=(n, len(d)), replace=True).mean(axis=1)
    return {
        "mean_delta": float(d.mean()),
        "ci95": [float(np.quantile(draws, 0.025)), float(np.quantile(draws, 0.975))],
        "n_pairs": int(len(d)),
        "n_improved": int((d < 0).sum()),
    }


def run_protocol(df, protocol, features, coord):
    """Leakage-free protocol evaluation.  Returns dict: name -> predictions & coefficients."""
    key = ["ik1", "ik2"]
    if protocol == "lobo":
        groups = [v.index.to_numpy() for _, v in df.groupby(key)]
        group_names = [f"{a}|{b}" for (a, b), _ in df.groupby(key)]
    elif protocol == "lodo":
        groups = [v.index.to_numpy() for _, v in df.groupby("doi")]
        group_names = [str(k) for k, _ in df.groupby("doi")]
    elif protocol == "lomo":
        # drop all pairs containing a molecule
        mol_groups = {}
        for mol in pd.unique(pd.concat([df["ik1"], df["ik2"]])):
            idx = df.index[(df["ik1"] == mol) | (df["ik2"] == mol)].to_numpy()
            mol_groups[mol] = idx
        groups = list(mol_groups.values())
        group_names = list(mol_groups.keys())
    else:
        raise ValueError(protocol)

    pred = np.full(len(df), np.nan)
    coefs = []
    for idx in groups:
        mask = np.ones(len(df), dtype=bool)
        mask[idx] = False
        train = df.iloc[mask]
        test = df.iloc[idx]
        if len(train) == 0:
            continue
        coef = fit_theta(train, coord, features)
        p, _ = predict(test, coord, coef, features)
        pred[idx] = p
        coefs.append(coef.tolist())
    assert np.isfinite(pred).all(), protocol
    return pred, coefs


def summarize(df, pred, label):
    e = df["epsilon_meas"].to_numpy(float)
    err = pred - e
    out = {
        "label": label,
        "point_MAE": float(np.abs(err).mean()),
        "point_RMSE": float(np.sqrt((err ** 2).mean())),
        "point_bias": float(err.mean()),
    }
    tmp = df[["ik1", "ik2"]].copy()
    tmp["abs_err"] = np.abs(err)
    pair_mae = tmp.groupby(["ik1", "ik2"])["abs_err"].mean()
    out["system_MAE"] = float(pair_mae.mean())
    out["system_MAE_median"] = float(pair_mae.median())
    out["n_pairs"] = int(len(pair_mae))
    return out, pair_mae


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--external", action="store_true", help="run frozen external test")
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)

    df = pd.read_csv(MAIN)
    df = df.reset_index(drop=True)
    feats = build_features(df)

    # sanity: check that our reference reproduces the stored baselines
    cm_pred, _ = ref_prediction(df, "cm")
    log_pred, _ = ref_prediction(df, "log")
    assert np.allclose(cm_pred, df["epsilon_cm_corrected"].to_numpy(float), atol=2e-3), \
        np.abs(cm_pred - df["epsilon_cm_corrected"].to_numpy(float)).max()
    assert np.allclose(log_pred, df["epsilon_lichtenecker"].to_numpy(float), atol=2e-3), \
        np.abs(log_pred - df["epsilon_lichtenecker"].to_numpy(float)).max()

    # feature sets
    feature_sets = {
        "const": [],
        "protic": ["h"],
        "contrast": ["contrast_log"],
        "protic+contrast": ["h", "contrast_log"],
    }
    results = {"data": {"n_points": int(len(df)), "n_pairs": int(df.groupby(["ik1", "ik2"]).ngroups),
                        "n_doi": int(df["doi"].nunique())},
               "sanity_reference_matches_stored_baseline": True}

    for protocol in ["lobo", "lodo", "lomo"]:
        res = {}
        for coord in ["cm", "log"]:
            for fname, featset in feature_sets.items():
                pred, coefs = run_protocol(df, protocol, featset, coord)
                s, pair_mae = summarize(df, pred, f"{coord}:{fname}")
                s["coefs"] = coefs
                res[f"{coord}:{fname}"] = (s, pair_mae)
                if protocol == "lobo":
                    pass
        # baselines
        for b in BASELINES:
            s, pair_mae = summarize(df, df[b].to_numpy(float), b)
            res[b] = (s, pair_mae)
        results[protocol] = {
            "models": {k: v[0] for k, v in res.items()},
            "best_baseline": min(BASELINES, key=lambda b: res[b][0]["system_MAE"]),
        }
        best_base = results[protocol]["best_baseline"]
        # improvement vs best baseline per system
        for k, (s, pair_mae) in res.items():
            if k in BASELINES:
                continue
            s["delta_vs_best_baseline"] = bootstrap_delta(pair_mae, res[best_base][1])
        # store LOBO predictions for the best model
        if protocol == "lobo":
            # choose best model by system_MAE after fitting (for reporting); but the
            # pre-registered primary is log:protic+contrast.
            best_key = "log:protic+contrast"
            pred, _ = run_protocol(df, protocol, feature_sets["protic+contrast"], "log")
            outp = df[["doi", "T_K", "ik1", "ik2", "x1", "phi1", "epsilon_meas"]].copy()
            outp["pred_log_protic_contrast"] = pred
            for b in BASELINES:
                outp[b] = df[b].to_numpy(float)
            outp.to_csv(OUT / "innov3_lobo_predictions.csv", index=False)

    # rank models by LOBO system_MAE
    lobo = results["lobo"]["models"]
    ranking = sorted([(k, v["system_MAE"]) for k, v in lobo.items() if k not in BASELINES],
                     key=lambda t: t[1])
    results["lobo_model_ranking"] = ranking

    # ---------------- frozen external test ----------------
    if args.external:
        ext = pd.read_csv(INDEP)
        ext = ext.reset_index(drop=True)
        ext["association_class"] = ext.get("association_class", "PROTIC_PRESENT")
        # the independent extract does not carry pure-component epsilon columns;
        # recover them from the x=1 / x=0 endpoints of the SAME pair (known pure data)
        e1s, e2s = [], []
        for (a, b), g in ext.groupby(["ik1", "ik2"], sort=False):
            p1 = g.loc[g["x1"] >= 1 - 1e-9, "epsilon_meas"]
            p2 = g.loc[g["x1"] <= 1e-9, "epsilon_meas"]
            v1 = float(p1.iloc[0]) if len(p1) else np.nan
            v2 = float(p2.iloc[0]) if len(p2) else np.nan
            h1 = g.loc[g["x1"] >= 1 - 1e-9, "epsilon_1_pure"] if "epsilon_1_pure" in g else None
            _ = h1
            e1s.append(pd.Series([v1] * len(g), index=g.index))
            e2s.append(pd.Series([v2] * len(g), index=g.index))
        ext["epsilon_1_pure"] = pd.concat(e1s).sort_index().to_numpy(float)
        ext["epsilon_2_pure"] = pd.concat(e2s).sort_index().to_numpy(float)
        # independent file has columns: doi,T_K,ik1,ik2,x1,phi1,epsilon_meas,...
        ext_feats = build_features(ext)
        ext_res = {}
        for b in ["epsilon_linear", "epsilon_lichtenecker", "epsilon_cm_corrected"]:
            s, _ = summarize(ext, ext[b].to_numpy(float), b)
            ext_res[b] = s
        for coord in ["cm", "log"]:
            for fname, featset in feature_sets.items():
                coef = fit_theta(df, coord, featset)   # fit on ALL development systems
                p, invalid = predict(ext, coord, coef, featset)
                s, _ = summarize(ext, p, f"{coord}:{fname}")
                s["coef_on_dev"] = coef.tolist()
                s["invalid_predictions"] = invalid
                ext_res[f"{coord}:{fname}"] = s
        best_base = min(["epsilon_linear", "epsilon_lichtenecker", "epsilon_cm_corrected"],
                        key=lambda b: ext_res[b]["system_MAE"])
        for k, s in ext_res.items():
            if k in ("epsilon_linear", "epsilon_lichtenecker", "epsilon_cm_corrected"):
                continue
            if k in ext_res:
                s["rel_MAE_vs_best_baseline"] = float(
                    (s["point_MAE"] - ext_res[best_base]["point_MAE"]) / ext_res[best_base]["point_MAE"])
        results["external_frozen"] = {
            "dataset": str(INDEP.relative_to(ROOT)),
            "n_points": int(len(ext)),
            "n_pairs": int(ext.groupby(["ik1", "ik2"]).ngroups),
            "n_doi": int(ext["doi"].nunique()),
            "models": ext_res,
            "best_baseline": best_base,
        }

    (OUT / "innov3_results.json").write_text(
        json.dumps(results, indent=2, ensure_ascii=False), encoding="utf-8")
    print("wrote", OUT / "innov3_results.json")
    print("LOBO ranking (top6):", ranking[:6])
    for b in BASELINES:
        print(b, lobo[b]["system_MAE"], "point", lobo[b]["point_MAE"])


if __name__ == "__main__":
    main()
