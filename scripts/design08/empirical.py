#!/usr/bin/env python
"""DESIGN-08 WP25-28: H801 conditional error-bound calibration vs global bound on D06/D07 inverse tasks."""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.linear_model import Ridge
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "outputs/design08"; MET = OUT / "metrics"; PRED = OUT / "predictions"; MET.mkdir(parents=True, exist_ok=True); PRED.mkdir(parents=True, exist_ok=True)
EPS0 = 0.01          # frozen additive floor in log(error+EPS0)
SCALE_FLOOR = 0.05   # frozen positive scale floor (epsilon units)
ALPHA = 10.0
SEED = 20261218
FEATURES = ["log_contrast", "log_volume_ratio", "T_K", "frac", "midpoint_resid", "grid_size", "cal_x"]


def cp_upper(failures, n, conf=0.95):
    if n <= 0:
        return 1.0
    if failures <= 0:
        return float(1.0 - (1.0 - conf) ** (1.0 / n))
    # conservative Clopper-Pearson one-sided upper (beta quantile)
    from scipy.stats import beta
    return float(beta.ppf(conf, failures + 1, n - failures)) if failures < n else 1.0


def build_tasks():
    inv = pd.read_csv(ROOT / "outputs/design06/design/inverse_grid_replay.csv.gz")
    inv = inv[(inv.model == "M09") & (inv.budget == 1) & (inv.tol == 1.0)].copy()
    curves = pd.read_csv(ROOT / "outputs/design06/data/curves.csv")
    df = inv.merge(curves[["curve_id", "eps_a", "eps_b", "V_a", "V_b", "family_str", "stratum"]], on="curve_id", how="left", suffixes=("", "_c"))
    # target error at recommended x* = |eps_meas(x*) - target|; target reconstructed from endpoints and frac
    df["target"] = df["eps_b"] + df["frac"] * (df["eps_a"] - df["eps_b"])
    df["target_error"] = (df["true_eps"] - df["target"]).abs()
    for _c in ["cal_x", "cal_eps", "true_eps", "pred_eps", "target", "eps_a", "eps_b", "V_a", "V_b", "frac", "T"]:
        df[_c] = pd.to_numeric(df[_c], errors="coerce")
    # measured midpoint residual (b=1 calibration point): |cal_eps - F0(cal_x)|
    import sys
    sys.path.insert(0, str(ROOT / "scripts/design08")); import bounds as B
    df["F0_cal"] = B.F0(df["cal_x"].to_numpy(float), df["eps_a"].to_numpy(float), df["eps_b"].to_numpy(float), df["V_a"].to_numpy(float), df["V_b"].to_numpy(float))
    df["midpoint_resid"] = (df["cal_eps"] - df["F0_cal"]).abs()
    df["log_contrast"] = np.log(df["eps_a"] / df["eps_b"])
    df["log_volume_ratio"] = np.log(df["V_a"] / df["V_b"])
    df["T_K"] = df["T"]
    df["component"] = df["component"].astype(str)
    df["task_id"] = df["curve_id"] + "|" + df["frac"].astype(str)
    return df


def quantile_index(K, q=0.9):
    """finite-sample upper order statistic m=ceil((K+1)q). Returns -1 (infinite) if m>K."""
    if K <= 0:
        return -1
    m = int(math.ceil((K + 1) * q))
    return m - 1 if m <= K else -1


def fit_scale(train, feats):
    X = train[feats].apply(pd.to_numeric, errors="coerce")
    med = X.median().fillna(0.0); X = X.fillna(med).to_numpy(float)
    y = np.log(train["target_error"].to_numpy(float) + EPS0)
    mdl = make_pipeline(StandardScaler(), Ridge(alpha=ALPHA)).fit(X, y)
    return {"model": mdl, "med": med, "feats": feats}


def predict_scale(model, frame):
    X = frame[model["feats"]].apply(pd.to_numeric, errors="coerce").fillna(model["med"]).to_numpy(float)
    return np.maximum(np.exp(model["model"].predict(X)), SCALE_FLOOR)


def main():
    df = build_tasks()
    rows = []
    for k in sorted(df["fold"].unique()):
        test = df[df.fold == k].copy()
        train = df[df.fold != k].copy()
        # inner fit/calibration split by component within outer training
        comps = sorted(train["component"].unique())
        from sklearn.model_selection import GroupKFold
        inner_folds = np.zeros(len(train), dtype=int)
        for j, (_, te) in enumerate(GroupKFold(n_splits=min(3, max(2, len(comps)))).split(train, groups=train["component"])):
            inner_folds[te] = j
        train["_inner"] = inner_folds
        std_cluster = []; raw_cluster = []
        for j in sorted(train["_inner"].unique()):
            fit = train[train._inner != j]; cal = train[train._inner == j]
            if len(fit) < 10 or len(cal) == 0:
                continue
            mdl = fit_scale(fit, FEATURES)
            scale = predict_scale(mdl, cal)
            std = cal["target_error"].to_numpy(float) / scale
            tmp = pd.DataFrame({"component": cal["component"].to_numpy(), "std": std, "raw": cal["target_error"].to_numpy(float)})
            g = tmp.groupby("component").agg(std_max=("std", "max"), raw_max=("raw", "max")).reset_index()
            std_cluster.extend(g.std_max.tolist()); raw_cluster.extend(g.raw_max.tolist())
        K = len(std_cluster)
        idx = quantile_index(K, 0.9)
        q_std = float(sorted(std_cluster)[idx]) if idx >= 0 and K else np.inf
        idxg = quantile_index(len(raw_cluster), 0.9)
        q_global = float(sorted(raw_cluster)[idxg]) if idxg >= 0 and len(raw_cluster) else np.inf
        final = fit_scale(train, FEATURES)
        scale_test = predict_scale(final, test)
        test = test.copy()
        test["scale"] = scale_test
        test["q90_std"] = q_std
        test["q90_global"] = q_global
        test["scale_floor"] = SCALE_FLOOR
        test["bound_B09"] = scale_test * q_std
        test["bound_global"] = q_global
        test["test_fold"] = k
        test["K_calibration_clusters"] = K
        test["calibration_idx"] = idx
        rows.append(test)
    res = pd.concat(rows, ignore_index=True)
    # tolerances
    for tau, label in [(1.0, "primary_tol1"), (0.5, "secondary_tol05")]:
        res[f"release_B09_{label}"] = res["bound_B09"] <= tau
        res[f"release_global_{label}"] = res["bound_global"] <= tau
        res[f"correct_B09_{label}"] = res[f"release_B09_{label}"] & (res["target_error"] <= tau)
        res[f"correct_global_{label}"] = res[f"release_global_{label}"] & (res["target_error"] <= tau)
        res[f"failure_B09_{label}"] = res[f"release_B09_{label}"] & (res["target_error"] > tau)
        res[f"failure_global_{label}"] = res[f"release_global_{label}"] & (res["target_error"] > tau)
    res.to_csv(PRED / "H801_predictions.csv", index=False)
    out = {"schema": "design08.H801/v1", "n_tasks": int(len(res)), "n_curves": int(res.curve_id.nunique()),
           "n_components": int(res.component.nunique()), "folds": sorted(res.fold.unique().tolist()),
           "features": FEATURES, "eps0": EPS0, "scale_floor": SCALE_FLOOR, "quantile": 0.9, "alpha": ALPHA,
           "calibration": "inner component-grouped 3-fold within each outer training fold; fine-sample q90 = order statistic ceil((K+1)*0.9); m>K -> infinite/abstain; baseline uses raw cluster maxima with same aggregation",
           "arms": {}}
    rng = np.random.default_rng(SEED)
    for tau, label in [(1.0, "primary_tol1"), (0.5, "secondary_tol05")]:
        y = res["target_error"].to_numpy(float)
        comp = res["component"].to_numpy()
        uniq, codes = np.unique(comp, return_inverse=True); G = len(uniq)
        def boot_metric(maskA, maskB=None):
            if maskB is None:
                d = maskA.astype(float)
            else:
                d = maskA.astype(float) - maskB.astype(float)
            gsum = np.bincount(codes, weights=d, minlength=G); gn = np.bincount(codes, minlength=G).astype(float)
            idx = rng.integers(0, G, size=(10000, G)); nn = gn[idx].sum(axis=1)
            vals = gsum[idx].sum(axis=1) / nn
            return {"point": float(d.mean()), "ci95": [float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5))], "n_clusters": G,
                    "effective_clusters": float((gn.sum() ** 2) / np.sum(gn ** 2)), "delete_one_min": float(min(np.delete(gsum, i).sum() / np.delete(gn, i).sum() for i in range(G))) if G > 1 else np.nan,
                    "delete_one_max": float(max(np.delete(gsum, i).sum() / np.delete(gn, i).sum() for i in range(G))) if G > 1 else np.nan}
        diff = boot_metric(res[f"correct_B09_{label}"].to_numpy(), res[f"correct_global_{label}"].to_numpy())
        accB = boot_metric(res[f"release_B09_{label}"].to_numpy())
        accG = boot_metric(res[f"release_global_{label}"].to_numpy())
        nrelB = int(res[f"release_B09_{label}"].sum()); failB = int(res[f"failure_B09_{label}"].sum())
        nrelG = int(res[f"release_global_{label}"].sum()); failG = int(res[f"failure_global_{label}"].sum())
        out["arms"][label] = {"correct_release_B09": float(res[f"correct_B09_{label}"].mean()), "correct_release_global": float(res[f"correct_global_{label}"].mean()),
                              "correct_release_diff_B09_minus_global": diff,
                              "acceptance_B09": accB, "acceptance_global": accG,
                              "released_failure_B09": {"n_released": nrelB, "n_failure": failB, "rate": float(failB / nrelB) if nrelB else None,
                                                       "one_sided_95_upper_task_CP": cp_upper(failB, nrelB) if nrelB else None,
                                                       "note": "zero failures use Clopper-Pearson task-level upper; no all-zero bootstrap zero-risk claim; cluster exchangeability not trusted -> descriptive"},
                              "released_failure_global": {"n_released": nrelG, "n_failure": failG, "rate": float(failG / nrelG) if nrelG else None,
                                                          "one_sided_95_upper_task_CP": cp_upper(failG, nrelG) if nrelG else None},
                              "H801_primary_met": bool(diff["point"] >= 0.03 and diff["ci95"][0] > 0 and accB["point"] >= 0.5 and (cp_upper(failB, nrelB) if nrelB else 1.0) <= 0.10),
                              "note": "primary metric: correct release proportion among all pre-specified tasks; abstention counts zero; reliable claim requires acceptance>=0.50 and released failure one-sided 95% upper<=0.10"}
    # family / stratum breakdown (H805 descriptive)
    fam_rows = []
    for fam, g in res.groupby("family_str"):
        if len(g) < 10:
            continue
        fam_rows.append({"family": fam, "n": len(g), "correct_release_B09": float(g["correct_B09_primary_tol1"].mean()),
                         "correct_release_global": float(g["correct_global_primary_tol1"].mean()),
                         "failure_B09": float(g["failure_B09_primary_tol1"].sum() / max(g["release_B09_primary_tol1"].sum(), 1)) if g["release_B09_primary_tol1"].any() else None})
    pd.DataFrame(fam_rows).to_csv(MET / "H801_family_transfer.csv", index=False)
    out["family_transfer"] = fam_rows
    # H802 descriptive: variation of task boundaries (B09 vs global bounds); H804/H805 statuses
    out["secondary"] = {"H802_boundary_variation": {"B09_bound_q10_q50_q90": [float(x) for x in res["bound_B09"].quantile([0.1, 0.5, 0.9]).tolist()],
                                                    "global_bound_q90_primary": float(res["q90_global"].iloc[0]), "note": "task boundary differs descriptively; no independent test"},
                        "H803_acquisition": {"status": "NOT_TESTED_FOR_EXPENSIVE_EXPERIMENT", "note": "acquisition math demo in acquisition/; no new wet-lab"},
                        "H804_micro_increment": {"status": "NOT_TESTED_NO_V1_1_INCREMENT", "note": "A v1.1 increment absent; 1.1 CR-H1 NOT_ESTIMABLE; historical A v1.0 core transfer in cross_repo_v1 metrics"},
                        "H805_cross_family": {"status": "DESCRIPTIVE_ONLY", "families": fam_rows}}
    (MET / "H801_results.json").write_text(json.dumps(out, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps({"n": len(res), **{k: {"diff": v["correct_release_diff_B09_minus_global"], "accB": v["acceptance_B09"]["point"], "failB_upper": v["released_failure_B09"]["one_sided_95_upper_task_CP"], "H801": v["H801_primary_met"]} for k, v in out["arms"].items()}}, indent=2))


if __name__ == "__main__":
    main()
