"""Cluster bootstrap utilities for DESIGN-03 statistics (DOI / pair grouped)."""
from __future__ import annotations
import numpy as np
import pandas as pd


def cluster_bootstrap(df, value_col, cluster_col, n_boot=2000, seed=20261217, stat="mean"):
    """Bootstrap the mean of value_col by resampling clusters with replacement."""
    rng = np.random.default_rng(seed)
    clusters = df[cluster_col].unique()
    vals = df.groupby(cluster_col)[value_col].mean().to_dict()
    arr = np.array([vals[c] for c in clusters], float)
    n = len(arr)
    draws = []
    for _ in range(n_boot):
        idx = rng.integers(0, n, n)
        draws.append(arr[idx].mean() if stat == "mean" else np.median(arr[idx]))
    draws = np.array(draws)
    return {"estimate": float(arr.mean()), "ci95": [float(np.quantile(draws, 0.025)),
                                                    float(np.quantile(draws, 0.975))],
            "n_clusters": int(n), "n_obs": int(len(df))}


def cluster_bootstrap_delta(df, a_col, b_col, cluster_col, n_boot=2000, seed=20261217):
    """Bootstrap the difference (a - b) of cluster means."""
    rng = np.random.default_rng(seed)
    g = df.groupby(cluster_col)[[a_col, b_col]].mean()
    d = (g[a_col] - g[b_col]).to_numpy()
    n = len(d)
    draws = np.array([d[rng.integers(0, n, n)].mean() for _ in range(n_boot)])
    return {"delta": float(d.mean()), "ci95": [float(np.quantile(draws, 0.025)),
                                               float(np.quantile(draws, 0.975))],
            "n_clusters": int(n)}
