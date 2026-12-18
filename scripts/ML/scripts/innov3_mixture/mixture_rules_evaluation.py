#!/usr/bin/env python
"""INNOVATION-3 (first pass): classical dielectric mixing rules + symmetric excess
polarization models for binary solvent mixtures, with system-level validation.

Development set: 2,278 points / 36 binary systems / 13 DOIs.
Frozen external set: 55 points / 5 binary systems / 1 DOI (10.1021/acs.jced.8b00755).

All models are CONDITIONAL predictions: they use the measured pure-component static
permittivities (same DOI, matched T) and pure molar volumes, i.e. the "known pure
component properties" scenario.  They never use the mixture's own measured epsilon
at the predicted composition.

Classical parameter-free rules
  mole_linear      eps = x1*e1 + x2*e2
  vol_linear       eps = phi1*e1 + phi2*e2
  lichtenecker     ln eps = phi1 ln e1 + phi2 ln e2
  cm               f(eps)=(eps-1)/(eps+2) additive in volume fraction
  bruggeman        symmetric effective-medium equation
  looyenga         eps^(1/3) = phi1 e1^(1/3) + phi2 e2^(1/3)
  power04          power-mean alpha=0.4 (dev grid interior; NOT parameter-free)

Fitted excess model (INNOVATION-3 form), in coordinate P(eps) in {cm, log, pow13}:
  P(x) = P_ref(x) + x(1-x) * theta(z),   theta = w0 + w1*h + w2*|ln(e1/e2)|
  fitted by P-space least squares with equal weight per binary system.
  pow13 reference is Looyenga, so "pow13:const" asks whether a fitted excess term
  adds anything on top of the best classical rule.

Leakage-free protocols: LOBO (leave one binary system out), LODO (leave one DOI out),
LOMO (leave one molecule out).  Primary metric: system-equal-weight MAE
(mean over binary systems of the within-system MAE).  Paired bootstrap over systems.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
MAIN = ROOT / "outputs/b750_completion/mixtures/mixture_cm_corrected.csv"
INDEP = ROOT / "outputs/b752_mixture/independent_mixture_points.csv"
OUT = ROOT / "outputs/innov3_mixture"
CLASSICAL = ["mole_linear", "vol_linear", "lichtenecker", "cm", "bruggeman", "looyenga", "power04"]
TARGET = "epsilon_meas"


# ------------------------------- coordinate transforms ---------------------
def cm_f(e):
    return (e - 1.0) / (e + 2.0)


def cm_inv(p):
    p = np.clip(p, 1e-9, 0.999)
    return (1.0 + 2.0 * p) / (1.0 - p)


def log_f(e):
    return np.log(e)


def log_inv(p):
    return np.exp(p)


def pow13_f(e):
    return np.cbrt(e)


def pow13_inv(p):
    return p ** 3


COORDS = {
    "cm": (cm_f, cm_inv),
    "log": (log_f, log_inv),
    "pow13": (pow13_f, pow13_inv),
}


# ------------------------------- classical rules ---------------------------
def power_rule(df, alpha):
    e1 = df["epsilon_1_pure"].to_numpy(float)
    e2 = df["epsilon_2_pure"].to_numpy(float)
    phi = df["phi1"].to_numpy(float)
    if abs(alpha) < 1e-12:
        return np.exp(phi * np.log(e1) + (1.0 - phi) * np.log(e2))
    return (phi * e1 ** alpha + (1.0 - phi) * e2 ** alpha) ** (1.0 / alpha)


def bruggeman(df):
    e1 = df["epsilon_1_pure"].to_numpy(float)
    e2 = df["epsilon_2_pure"].to_numpy(float)
    phi = df["phi1"].to_numpy(float)
    # phi*(e1-e)/(e1+2e) + (1-phi)*(e2-e)/(e2+2e) = 0
    # expand: phi(e1-e)(e2+2e) + (1-phi)(e2-e)(e1+2e) = 0
    A = np.full_like(phi, -2.0)
    B = phi * (2 * e1 - e2) + (1 - phi) * (2 * e2 - e1)
    C = phi * e1 * e2 + (1 - phi) * e2 * e1
    disc = np.maximum(B * B - 4 * A * C, 0.0)
    r1 = (-B - np.sqrt(disc)) / (2 * A)
    r2 = (-B + np.sqrt(disc)) / (2 * A)
    return np.where(r1 > 0, r1, r2)


def add_classical(df):
    x = df["x1"].to_numpy(float)
    e1 = df["epsilon_1_pure"].to_numpy(float)
    e2 = df["epsilon_2_pure"].to_numpy(float)
    df["mole_linear"] = x * e1 + (1 - x) * e2
    df["vol_linear"] = df["phi1"].to_numpy(float) * e1 + (1 - df["phi1"].to_numpy(float)) * e2
    df["lichtenecker"] = power_rule(df, 0.0)
    df["cm"] = cm_inv(df["phi1"].to_numpy(float) * cm_f(e1) + (1 - df["phi1"].to_numpy(float)) * cm_f(e2))
    df["bruggeman"] = bruggeman(df)
    df["looyenga"] = power_rule(df, 1.0 / 3.0)
    df["power04"] = power_rule(df, 0.4)


# ------------------------------- excess models -----------------------------
def add_features(df):
    e1 = df["epsilon_1_pure"].to_numpy(float)
    e2 = df["epsilon_2_pure"].to_numpy(float)
    df["h"] = (df["association_class"].astype(str) == "PROTIC_PRESENT").to_numpy(float)
    df["contrast_log"] = np.abs(np.log(e1 / e2))


def _design(df, features):
    x = df["x1"].to_numpy(float)
    w = x * (1.0 - x)
    cols = [w]
    for nm in features:
        cols.append(w * df[nm].to_numpy(float))
    return np.column_stack(cols)


def _ref_g(df, coord):
    f, _ = COORDS[coord]
    e1 = df["epsilon_1_pure"].to_numpy(float)
    e2 = df["epsilon_2_pure"].to_numpy(float)
    phi = df["phi1"].to_numpy(float)
    return phi * f(e1) + (1.0 - phi) * f(e2)


def fit_theta(df, coord, features):
    f, _ = COORDS[coord]
    g_meas = f(df[TARGET].to_numpy(float))
    y = g_meas - _ref_g(df, coord)
    X = _design(df, features)
    pk = df["ik1"].astype(str) + "|" + df["ik2"].astype(str)
    sw = 1.0 / pk.map(pk.value_counts()).to_numpy(float)
    coef, *_ = np.linalg.lstsq(X * np.sqrt(sw)[:, None], y * np.sqrt(sw), rcond=None)
    return coef


def predict_excess(df, coord, coef, features):
    _, inv = COORDS[coord]
    g = _ref_g(df, coord) + _design(df, features) @ coef
    if coord == "cm":
        g = np.clip(g, 1e-9, 0.999)
    elif coord == "log":
        g = np.clip(g, -5, 20)
    elif coord == "pow13":
        g = np.clip(g, 1e-9, None)
    return inv(g)


def add_ex_features(df):
    e1 = df["epsilon_1_pure"].to_numpy(float)
    e2 = df["epsilon_2_pure"].to_numpy(float)
    df["h"] = (df["association_class"].astype(str) == "PROTIC_PRESENT").to_numpy(float)
    df["contrast_log"] = np.abs(np.log(e1 / e2))


# ------------------------------- evaluation --------------------------------
def metrics(df, pred):
    y = df[TARGET].to_numpy(float)
    err = np.asarray(pred, float) - y
    pk = df["ik1"].astype(str) + "|" + df["ik2"].astype(str)
    sys_mae = pd.Series(np.abs(err)).groupby(pk).mean()
    out = {
        "point_MAE": float(np.abs(err).mean()),
        "point_RMSE": float(np.sqrt((err ** 2).mean())),
        "point_bias": float(err.mean()),
        "system_MAE": float(sys_mae.mean()),
        "system_MAE_median": float(sys_mae.median()),
        "n_pairs": int(len(sys_mae)),
        "n_points": int(len(df)),
    }
    return out, sys_mae


def bootstrap_delta(a: pd.Series, b: pd.Series, n=4000, seed=20261216):
    d = (a - b).dropna().to_numpy(float)
    rng = np.random.default_rng(seed)
    draws = rng.choice(d, size=(n, len(d)), replace=True).mean(axis=1)
    return {"mean_delta": float(d.mean()),
            "ci95": [float(np.quantile(draws, 0.025)), float(np.quantile(draws, 0.975))],
            "n_pairs": int(len(d)), "n_improved": int((d < 0).sum())}


def lobo_predict_excess(df, coord, features):
    pk = df["ik1"].astype(str) + "|" + df["ik2"].astype(str)
    pred = np.full(len(df), np.nan)
    coefs = []
    for p in pk.unique():
        te = (pk == p).to_numpy()
        tr = ~te
        coef = fit_theta(df[tr], coord, features)
        pred[te] = predict_excess(df[te], coord, coef, features)
        coefs.append(coef.tolist())
    return pred, coefs


def lobo_power_alpha(df, alphas):
    """Leave-one-system-out selection of a single global power exponent."""
    pk = df["ik1"].astype(str) + "|" + df["ik2"].astype(str)
    pred = np.full(len(df), np.nan)
    chos = []
    for p in pk.unique():
        te = (pk == p).to_numpy()
        tr = ~te
        sub = df[tr]
        tr_pk = pk[tr]
        best_a, best_score = None, np.inf
        for a in alphas:
            pr = power_rule(sub, a)
            err = np.abs(pr - sub[TARGET].to_numpy(float))
            score = pd.Series(err).groupby(tr_pk).mean().mean()
            if score < best_score:
                best_score, best_a = score, a
        chos.append(best_a)
        pred[te] = power_rule(df[te], best_a)
    return pred, chos


def run_protocol(df, protocol):
    """For fitted models: returns per-model predictions across folds."""
    pk = df["ik1"].astype(str) + "|" + df["ik2"].astype(str)
    if protocol == "lobo":
        groups = [np.where((pk == p).to_numpy())[0] for p in pk.unique()]
    elif protocol == "lodo":
        groups = [np.where((df["doi"] == d).to_numpy())[0] for d in df["doi"].unique()]
    elif protocol == "lomo":
        mols = pd.unique(pd.concat([df["ik1"], df["ik2"]], ignore_index=True))
        groups = [np.where((df["ik1"] == m) | (df["ik2"] == m))[0] for m in mols]
    else:
        raise ValueError(protocol)
    features = {"const": [], "protic": ["h"], "contrast": ["contrast_log"],
                "protic+contrast": ["h", "contrast_log"]}
    out = {}
    for coord in COORDS:
        for fname, fs in features.items():
            pred = np.full(len(df), np.nan)
            for te in groups:
                tr = np.ones(len(df), bool)
                tr[te] = False
                coef = fit_theta(df[tr], coord, fs)
                pred[te] = predict_excess(df.iloc[te], coord, coef, fs)
            assert np.isfinite(pred).all()
            out[f"{coord}:{fname}"] = pred
    return out


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    df = pd.read_csv(MAIN).reset_index(drop=True)
    add_features(df)
    add_classical(df)

    # consistency of our Lichtenecker/CM reproduction with stored columns
    assert np.allclose(df["lichtenecker"], df["epsilon_lichtenecker"], atol=2e-3)
    assert np.allclose(df["cm"], df["epsilon_cm_corrected"], atol=2e-3)

    results = {"data": {"n_points": int(len(df)),
                        "n_pairs": int((df["ik1"] + "|" + df["ik2"]).nunique()),
                        "n_doi": int(df["doi"].nunique()),
                        "n_molecules": int(pd.unique(pd.concat([df["ik1"], df["ik2"]])).size)},
               "scenario": "conditional on measured pure-component epsilon + molar volume (same DOI)"}

    for protocol in ["lobo", "lodo", "lomo"]:
        preds = run_protocol(df, protocol)
        res = {}
        for name in CLASSICAL:
            m, sm = metrics(df, df[name].to_numpy(float))
            res[name] = (m, sm)
        for name, pr in preds.items():
            m, sm = metrics(df, pr)
            res[name] = (m, sm)

        # power alpha selection (LOBO only; LODO/LOMO would be same family, report LOBO)
        if protocol == "lobo":
            pr, chos = lobo_power_alpha(df, np.arange(0.0, 0.81, 0.025))
            m, sm = metrics(df, pr)
            res["power_alpha_lobo"] = (m, sm)
            results["power_alpha_lobo"] = {"means": float(np.mean(chos)),
                                           "chosen": [float(a) for a in chos],
                                           "metrics": m}

        best_base = min(CLASSICAL, key=lambda c: res[c][0]["system_MAE"])
        for name, (m, sm) in list(res.items()):
            m["delta_vs_lichtenecker"] = bootstrap_delta(sm, res["lichtenecker"][1])
            m["delta_vs_best_classical"] = bootstrap_delta(sm, res[best_base][1])
        results[protocol] = {
            "best_classical": best_base,
            "models": {k: v[0] for k, v in res.items()},
            "system_mae_table": {k: float(v[1].mean()) for k, v in res.items()},
        }

    # by association class (LOBO, fixed rules)
    pk = df["ik1"].astype(str) + "|" + df["ik2"].astype(str)
    cls = df.groupby(pk)["association_class"].first()
    by_class = {}
    for c in sorted(cls.unique()):
        pairs_c = cls[cls == c].index
        mask = pk.isin(pairs_c).to_numpy()
        sub = df[mask]
        by_class[c] = {}
        for name in CLASSICAL:
            m, _ = metrics(sub, sub[name].to_numpy(float))
            by_class[c][name] = m["system_MAE"]
        for name in ["log:protic+contrast", "log:contrast"]:
            # recompute LOBO predictions for this protocol already stored: redo cheaply
            pass
    results["by_class_looyoenga_vs_licht"] = by_class

    # ---------------- frozen external ----------------
    ext = pd.read_csv(INDEP).reset_index(drop=True)
    # recover pure-component epsilon from endpoints within each pair (known pure data)
    e1 = np.full(len(ext), np.nan)
    e2 = np.full(len(ext), np.nan)
    for (a, b), g in ext.groupby(["ik1", "ik2"], sort=False):
        idx = g.index.to_numpy()
        p1 = g.loc[g["x1"] >= 1 - 1e-9, TARGET]
        p2 = g.loc[g["x1"] <= 1e-9, TARGET]
        if len(p1) == 0 or len(p2) == 0:
            raise ValueError(f"missing pure endpoint for {a},{b}")
        e1[idx] = float(p1.iloc[0]); e2[idx] = float(p2.iloc[0])
    ext["epsilon_1_pure"] = e1
    ext["epsilon_2_pure"] = e2
    add_features(ext)
    add_classical(ext)

    ext_res = {}
    ext_sys = {}
    for name in CLASSICAL:
        m, sm = metrics(ext, ext[name].to_numpy(float))
        ext_res[name] = m; ext_sys[name] = sm
    # fitted models: coefficients from ALL development systems
    features = {"const": [], "protic": ["h"], "contrast": ["contrast_log"],
                "protic+contrast": ["h", "contrast_log"]}
    ext_pred = {}
    for coord in COORDS:
        for fname, fs in features.items():
            coef = fit_theta(df, coord, fs)
            pr = predict_excess(ext, coord, coef, fs)
            ext_pred[f"{coord}:{fname}"] = pr
            m, sm = metrics(ext, pr)
            m["coef_on_dev"] = coef.tolist()
            ext_res[f"{coord}:{fname}"] = m; ext_sys[f"{coord}:{fname}"] = sm
    best_ext_base = min(CLASSICAL, key=lambda c: ext_res[c]["system_MAE"])
    for k, m in ext_res.items():
        m["delta_vs_lichtenecker"] = bootstrap_delta(ext_sys[k], ext_sys["lichtenecker"])
        m["delta_vs_best_classical"] = bootstrap_delta(ext_sys[k], ext_sys[best_ext_base])
    results["external_frozen"] = {
        "dataset": str(INDEP.relative_to(ROOT)),
        "n_points": int(len(ext)), "n_pairs": int(ext.groupby(["ik1", "ik2"]).ngroups),
        "n_doi": int(ext["doi"].nunique()),
        "best_classical": best_ext_base,
        "models": ext_res,
        "note": "pure epsilon recovered from same-DOI x=1/x=0 endpoints (conditional scenario)",
    }

    (OUT / "mixture_rules_evaluation.json").write_text(
        json.dumps(results, indent=2, ensure_ascii=False), encoding="utf-8")

    # save LOBO predictions (classical + fitted) for transparency
    df_out = df[["doi", "T_K", "ik1", "ik2", "component_1", "component_2", "x1", "phi1",
                 "association_class", TARGET]].copy()
    for name in CLASSICAL:
        df_out[name] = df[name].to_numpy(float)
    lobo = run_protocol(df, "lobo")
    for name, pr in lobo.items():
        df_out["pred_" + name] = pr
    df_out.to_csv(OUT / "mixture_rules_lobo_predictions.csv", index=False)

    print("written", OUT / "mixture_rules_evaluation.json")
    print("LOBO table:")
    for k, v in sorted(results["lobo"]["models"].items(),
                       key=lambda kv: kv[1]["system_MAE"]):
        print(f"  {k:22s} sysMAE={v['system_MAE']:.3f} ptMAE={v['point_MAE']:.3f} "
              f"d_licht={v['delta_vs_lichtenecker']['mean_delta']:+.3f}")
    print("EXTERNAL:")
    for k, v in sorted(results["external_frozen"]["models"].items(),
                       key=lambda kv: kv[1]["system_MAE"]):
        print(f"  {k:22s} sysMAE={v['system_MAE']:.3f} ptMAE={v['point_MAE']:.3f}")


if __name__ == "__main__":
    main()
