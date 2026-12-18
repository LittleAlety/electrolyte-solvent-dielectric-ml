#!/usr/bin/env python
"""DESIGN-03 statistics: DOI-cluster bootstrap CIs for the key design metrics.

This is an EXPLORATORY uncertainty summary (no family-wise error control).  It
quantifies sampling uncertainty of headline numbers reported in DESIGN-03B/C/D/G
by resampling DOI clusters (the most conservative grouping; tasks within one DOI
share endpoints and are not independent).

Outputs (outputs/design03/):
  bootstrap_summary.csv
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata
from sklearn.metrics import roc_auc_score

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OUT = ROOT / "outputs/design03"
SEED = 20261217
N_BOOT = 2000


def auc_fail(sub, score_col, fail_col="fail"):
    y = sub[fail_col].to_numpy(bool)
    s = sub[score_col].to_numpy(float)
    ok = np.isfinite(s)
    y, s = y[ok], s[ok]
    if y.sum() == 0 or y.sum() == len(y):
        return np.nan
    return float(roc_auc_score(y, s))


def cluster_boot(df, cluster_col, metric, n_boot=N_BOOT, seed=SEED):
    clusters = df[cluster_col].unique()
    rng = np.random.default_rng(seed)
    idx_by = {c: np.where(df[cluster_col].to_numpy() == c)[0] for c in clusters}
    est = metric(df)
    draws = []
    for _ in range(n_boot):
        pick = rng.integers(0, len(clusters), len(clusters))
        idx = np.concatenate([idx_by[clusters[i]] for i in pick])
        draws.append(metric(df.iloc[idx]))
    draws = np.array(draws, float)
    draws = draws[np.isfinite(draws)]
    lo, hi = np.quantile(draws, [0.025, 0.975]) if len(draws) else (np.nan, np.nan)
    return est, float(lo), float(hi), int(len(clusters)), int(len(df))


def add(rows, name, df, cluster_col, metric, n_boot=N_BOOT, note=""):
    est, lo, hi, ncl, nobs = cluster_boot(df, cluster_col, metric, n_boot)
    rows.append({"metric": name, "n_obs": nobs, "n_clusters": ncl,
                 "estimate": float(est), "ci_low": lo, "ci_high": hi,
                 "n_boot": n_boot, "seed": SEED, "note": note})


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    rows = []

    # ---------- 03B error matrix: independent Gaussian vs real residuals ----------
    em = pd.read_csv(OUT / "error_propagation_matrix.csv")
    em["doi"] = em["task_id"].str.split("|").str[0]
    em["hit"] = em["hit_rate"].astype(float)
    for rule in ("lichtenecker", "looyenga"):
        for other in ("craft_residual", "m0_residual", "pos_corr"):
            sub = em[(em.rule == rule) & (em.error_model.isin(["independent_gaussian", other]))]
            piv = sub.pivot_table(index=["task_id", "doi"], columns="error_model",
                                  values="hit", aggfunc="mean").reset_index()
            piv = piv.dropna(subset=["independent_gaussian", other])
            add(rows, f"error_matrix|{rule}|independent_gaussian_minus_{other}",
                piv, "doi", lambda d, o=other: float(d["independent_gaussian"].mean() - d[o].mean()),
                note="DOI-cluster bootstrap of mean task-level hit-rate difference")

    # ---------- 03C designability AUC ----------
    ds = pd.read_csv(OUT / "designability_scores.csv")
    ds["zF"] = (ds.F_x - ds.F_x.mean()) / ds.F_x.std()

    def zc(df, c):
        s = pd.to_numeric(df[c], errors="coerce")
        return (s - s.mean()) / (s.std() + 1e-12)

    # reproduce the DESIGN-03C risk_score and ablation scores
    ds["score_risk"] = (zc(ds, "F_x") * -1 + zc(ds, "model_spread") + zc(ds, "rule_spread_x")
                        + zc(ds, "contrast_rel")) / 4.0
    cols_all = ["F_x", "model_spread", "rule_spread_x", "contrast_rel",
                "craft_endpoint_err", "m0_endpoint_err", "max_tanimoto_train"]
    ds["score_all"] = pd.concat([zc(ds, c) for c in cols_all], axis=1).sum(axis=1)
    add(rows, "designability|risk_score_auc", ds, "doi",
        lambda d: auc_fail(d, "score_risk"),
        note="AUC of the DESIGN-03C composite risk_score (uses -z(F_x)) vs failure")
    add(rows, "designability|sensitivity_Fx_auc", ds, "doi",
        lambda d: auc_fail(d, "zF"), note="AUC of +z(|F_x|) vs failure (positive = high |F_x| fails)")
    add(rows, "designability|all_features_auc", ds, "doi",
        lambda d: auc_fail(d, "score_all"), note="AUC of all design-time z-scores vs failure")
    pro = ds[ds.stratum == "protic"]
    add(rows, "designability|protic_sensitivity_Fx_auc", pro, "doi",
        lambda d: auc_fail(d, "zF"), note="protic only; +z(|F_x|)")

    # ---------- 03D acquisition strategy differences ----------
    acq = pd.read_csv(OUT / "acquisition_strategy_benchmark.csv")
    acq["doi"] = acq["task_id"].str.split("|").str[0]
    acq["hit"] = acq["hit"].astype(float)
    # average random-policy seeds per task so that each task appears once per policy
    acq["policy_grp"] = np.where(acq["policy"].str.startswith("P4_random"), "P4_random", acq["policy"])
    acq_task = acq.groupby(["budget", "policy_grp", "task_id", "doi"], as_index=False)["hit"].mean()
    acq_task = acq_task.rename(columns={"policy_grp": "policy"})
    for budget in (1, 3):
        b = acq_task[acq_task.budget == budget]
        for p_other in ("P5_target", "P4_random"):
            a = b[b.policy == "P1_equal"][["task_id", "doi", "hit"]].rename(columns={"hit": "a"})
            c = b[b.policy == p_other][["task_id", "hit"]].rename(columns={"hit": "b"})
            m = a.merge(c, on="task_id", how="inner")
            add(rows, f"acquisition|budget{budget}|P1_equal_minus_{p_other}_hit", m, "doi",
                lambda d: float(d.a.mean() - d.b.mean()),
                note="paired on common tasks; DOI-cluster bootstrap")

    # ---------- 03G blind validation ----------
    bl = pd.read_csv(OUT / "blind_validation_results.csv")
    bl["doi"] = bl["task_id"].str.split("|").str[0]
    b0 = bl[bl.budget == 0].set_index("task_id")
    b1 = bl[bl.budget == 1].set_index("task_id")
    common = b0.index.intersection(b1.index)
    pair = pd.DataFrame({"task_id": common,
                         "doi": b0.loc[common, "doi"].to_numpy(),
                         "hit0": b0.loc[common, "hit"].astype(float).to_numpy(),
                         "hit1": b1.loc[common, "hit"].astype(float).to_numpy(),
                         "cov0": b0.loc[common, "in_interval"].astype(float).to_numpy(),
                         "cov1": b1.loc[common, "in_interval"].astype(float).to_numpy()})
    add(rows, "blind|budget1_minus_budget0_hit", pair, "doi",
        lambda d: float(d.hit1.mean() - d.hit0.mean()),
        note="paired on 189 tasks; DOI-cluster bootstrap")
    add(rows, "blind|budget1_minus_budget0_interval_coverage", pair, "doi",
        lambda d: float(d.cov1.mean() - d.cov0.mean()),
        note="paired on 189 tasks; interval coverage is far below nominal")

    out = pd.DataFrame(rows)
    out.to_csv(OUT / "bootstrap_summary.csv", index=False)
    print(out.to_string(index=False))


if __name__ == "__main__":
    main()
