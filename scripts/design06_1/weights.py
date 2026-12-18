#!/usr/bin/env python
"""DESIGN-06.1 independent hierarchical-weight audit implementations.

Primary formula (task-level valid point i in DOI d, pair p, curve c):
    w_i = 1 / [D * P(d) * C(d,p) * n(d,p,c)]
D = number of distinct DOIs in the evaluated sample, P(d) = number of distinct
unordered pairs in DOI d, C(d,p) = number of curves in (d,p), n = number of valid
tasks in curve c.
Old DESIGN-06 task_weights is reproduced separately (buggy curve-count factors + T).
"""
from __future__ import annotations

import numpy as np
import pandas as pd


def weights_correct(df):
    """Explicit nested-groupby weight computation; returns Series aligned to df.index."""
    d = df.copy()
    d["_w_doi"] = d.groupby("doi").doi.transform(lambda s: s.nunique()) if False else np.nan
    D = d.doi.nunique()
    P = d.groupby(["doi", "pair"]).doi.transform("size") if False else None
    # explicit mapping avoids join-key floats and hidden duplicate expansion
    pairs_per_doi = d[["doi", "pair"]].drop_duplicates().groupby("doi").size().to_dict()
    curves_per_pair = d[["doi", "pair", "curve_id"]].drop_duplicates().groupby(["doi", "pair"]).size().to_dict()
    tasks_per_curve = d.groupby("curve_id").size().to_dict()
    P_d = d.doi.map(pairs_per_doi).to_numpy(float)
    C_dp = [curves_per_pair[(x, y)] for x, y in zip(d.doi, d["pair"])]
    n_c = d.curve_id.map(tasks_per_curve).to_numpy(float)
    w = 1.0 / (float(D) * P_d * np.asarray(C_dp, float) * n_c)
    return pd.Series(w, index=df.index, name="w_correct")


def weights_nested_groupby(df):
    """Independent implementation using groupby transforms / nested columns."""
    d = df.copy()
    d["_pair_key"] = d["doi"].astype(str) + "\x1f" + d["pair"].astype(str)
    D = float(d["doi"].nunique())
    P = d.groupby("doi")["_pair_key"].transform("nunique").to_numpy(float)
    C = d.groupby("_pair_key")["curve_id"].transform("nunique").to_numpy(float)
    n = d.groupby("curve_id")["curve_id"].transform("size").to_numpy(float)
    return pd.Series(1.0 / (D * P * C * n), index=df.index, name="w_nested")


def weights_temperature_sensitivity(df):
    """Sensitivity: DOI -> pair -> temperature -> curve -> point (equal T groups)."""
    d = df.copy()
    D = float(d["doi"].nunique())
    pairs_per_doi = d[["doi", "pair"]].drop_duplicates().groupby("doi").size().to_dict()
    T_per_pair = d[["doi", "pair", "T"]].drop_duplicates().groupby(["doi", "pair"]).size().to_dict()
    curves_per_pairT = d[["doi", "pair", "T", "curve_id"]].drop_duplicates().groupby(["doi", "pair", "T"]).size().to_dict()
    tasks_per_curve = d.groupby("curve_id").size().to_dict()
    P_d = d.doi.map(pairs_per_doi).to_numpy(float)
    Tp = np.array([T_per_pair[(a, b)] for a, b in zip(d.doi, d["pair"])], float)
    C = np.array([curves_per_pairT[(a, b, t)] for a, b, t in zip(d.doi, d["pair"], d["T"])], float)
    n = d.curve_id.map(tasks_per_curve).to_numpy(float)
    return pd.Series(1.0 / (D * P_d * Tp * C * n), index=df.index, name="w_temp_sensitivity")


def weights_old_d06(df):
    """Exact reproduction of DESIGN-06 metrics.task_weights bug.

    Old code: n_doi = unique curve_id per DOI; n_pair = unique curve_id per (DOI,pair);
    n_Tpair = unique T per (DOI,pair); n_task_curve = rows per curve.
    w = 1/(n_doi * n_pair * n_Tpair * n_task_curve).
    """
    d = df.copy()
    n_doi = d.groupby("doi").curve_id.transform("nunique").to_numpy(float)
    n_pair = d.groupby(["doi", "pair"]).curve_id.transform("nunique").to_numpy(float)
    n_Tpair = d.groupby(["doi", "pair"])["T"].transform("nunique").to_numpy(float)
    n_task = d.groupby("curve_id").curve_id.transform("size").to_numpy(float)
    return pd.Series(1.0 / (n_doi * n_pair * n_Tpair * n_task), index=df.index, name="w_old")


def weighted_rmse(df, wcol):
    w = df[wcol].to_numpy(float)
    e2 = (df["pred_used"].to_numpy(float) - df["true_eps"].to_numpy(float)) ** 2
    return float(np.sqrt(np.sum(w * e2) / np.sum(w)))


def hierarchical_groupby_rmse(df):
    """Curve mean -> pair mean -> DOI mean (the correct primary hierarchy)."""
    d = df.copy()
    d["err2"] = (d["pred_used"].to_numpy(float) - d["true_eps"].to_numpy(float)) ** 2
    c = d.groupby(["doi", "pair", "curve_id"]).err2.mean()
    p = c.groupby(level=[0, 1]).mean()
    dd = p.groupby(level=0).mean()
    return float(np.sqrt(dd.mean()))


def synthetic_counterexample(seed=7):
    """A03 fixture: DOI A (2 pairs: 1 and 3 curves), DOI B (1 pair: 2 curves); errors 1,2,2,2,3,3.

    Curves have unequal numbers of points. Expected hand MSE = ((1+4)/2 + 9)/2 = 5.75.
    """
    rows = []
    specs = [
        ("DOI_A", "A|B", "T1", 1.0, 4),
        ("DOI_A", "A|C", "T1", 2.0, 2),
        ("DOI_A", "A|C", "T2", 2.0, 3),
        ("DOI_A", "A|C", "T3", 2.0, 5),
        ("DOI_B", "B|D", "T1", 3.0, 2),
        ("DOI_B", "B|D", "T2", 3.0, 4),
    ]
    k = 0
    for doi, pair, T, err, n in specs:
        cid = f"{doi}|{pair}|{T}|c{k}"
        for j in range(n):
            rows.append({"doi": doi, "pair": pair, "T": T, "curve_id": cid,
                         "task_id": f"{cid}|x{j}", "true_eps": 10.0,
                         "pred_used": 10.0 + err, "pred_raw": 10.0 + err,
                         "raw_fail": False})
        k += 1
    d = pd.DataFrame(rows)
    d["w_correct"] = weights_correct(d)
    d["w_nested"] = weights_nested_groupby(d)
    d["w_old"] = weights_old_d06(d)
    return d


if __name__ == "__main__":
    d = synthetic_counterexample()
    print("weights sum", d.w_correct.sum(), d.w_nested.sum(), d.w_old.sum())
    for c in ["w_correct", "w_nested", "w_old"]:
        print(c, "RMSE", weighted_rmse(d, c), "MSE", weighted_rmse(d, c) ** 2)
    print("hand RMSE", np.sqrt(5.75))
