#!/usr/bin/env python
"""INNOVATION-5: decision-centric ranking-reliability metrics for the external
benchmark v2 (bridge to the ranking-stability framework).

For M0 and CRAFT-epsilon on the same molecules, compute:
  - Kendall tau between modelled ranking and measured ranking,
  - Top-k overlap (k=5,10,20) and selection regret@k,
  - fraction of pairwise inversions.

Output: outputs/innovation/innov5/ranking_reliability_v2.json
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import kendalltau

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
INN1 = ROOT / "outputs/innovation/innov1"
INN2 = ROOT / "outputs/innovation/innov2"
INN5 = ROOT / "outputs/innovation/innov5"


def metrics(pred, truth, ks=(5, 10, 20)):
    pred = np.asarray(pred, float); truth = np.asarray(truth, float)
    n = len(pred)
    tau = float(kendalltau(pred, truth).statistic)
    order_p = np.argsort(-pred); order_t = np.argsort(-truth)
    res = {"n": n, "kendall_tau": tau}
    for k in ks:
        k = min(k, n)
        top_p = set(order_p[:k]); top_t = set(order_t[:k])
        overlap = len(top_p & top_t) / k
        regret = float(truth[list(top_p)].mean() - truth[list(top_t)].mean())
        res[f"top{k}_overlap"] = round(overlap, 3)
        res[f"regret{k}"] = round(regret, 3)
    # pairwise inversion rate (sample up to 5000 pairs)
    rng = np.random.default_rng(0)
    idx = rng.integers(0, n, size=(5000, 2))
    i, j = idx[:, 0], idx[:, 1]
    m = i != j
    i, j = i[m], j[m]
    inv = ((pred[i] - pred[j]) * (truth[i] - truth[j]) < 0).mean()
    res["pairwise_inversion_rate"] = round(float(inv), 3)
    return res


def main():
    b = pd.read_csv(INN1 / "nbs514_open_benchmark_v2.csv")
    m0 = pd.read_csv(INN1 / "m0_on_benchmark_v2_predictions.csv")
    c = json.loads((INN2 / "craft_epsilon_benchmark_v2.json").read_text(encoding="utf-8"))["results"]
    b["craft"] = b.inchikey.map(lambda k: c.get(k, {}).get("epsilon_craft"))
    z = b.merge(m0[["inchikey", "eps_pred_M0"]], on="inchikey", how="left")
    common = z[z.craft.notna() & z.eps_pred_M0.notna()].copy()
    out = {"schema": "innov5.ranking_reliability_v2/v1",
           "note": "decision-centric metrics on benchmark v2; common subset = molecules with "
                   "both M0 and CRAFT. Higher tau/overlap and lower regret/inversion = better "
                   "decision reliability, not accuracy.",
           "common_subset": {"n": int(len(common)),
                             "M0": metrics(common.eps_pred_M0, common.epsilon),
                             "CRAFT": metrics(common.craft, common.epsilon)},
           "all_available": {
               "M0": metrics(z.eps_pred_M0[z.eps_pred_M0.notna()],
                             z.epsilon[z.eps_pred_M0.notna()]),
               "CRAFT": metrics(z.craft[z.craft.notna()], z.epsilon[z.craft.notna()])}}
    (INN5 / "ranking_reliability_v2.json").write_text(json.dumps(out, indent=2, ensure_ascii=False),
                                                      encoding="utf-8")
    print(json.dumps(out, indent=1, ensure_ascii=False))


if __name__ == "__main__":
    main()
