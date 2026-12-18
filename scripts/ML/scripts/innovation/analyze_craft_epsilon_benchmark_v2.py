#!/usr/bin/env python
"""Evaluate CRAFT-epsilon (M3) on the benchmark v2 subset vs our M0 structure model.

Inputs:
  outputs/innovation/innov2/craft_epsilon_benchmark_v2.json   (CRAFT run, heavy<=12)
  outputs/innovation/innov1/nbs514_open_benchmark_v2.csv       (measurements)
  outputs/innovation/innov1/m0_on_benchmark_v2_predictions.csv (M0 predictions)

Output: outputs/innovation/innov2/craft_epsilon_benchmark_v2_eval.json
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
INN2 = ROOT / "outputs/innovation/innov2"
INN1 = ROOT / "outputs/innovation/innov1"


def main():
    craft = json.loads((INN2 / "craft_epsilon_benchmark_v2.json").read_text(encoding="utf-8"))["results"]
    b = pd.read_csv(INN1 / "nbs514_open_benchmark_v2.csv")
    m0 = pd.read_csv(INN1 / "m0_on_benchmark_v2_predictions.csv")
    c = {k: v for k, v in craft.items() if v.get("status") == "OK" and v.get("epsilon_craft") is not None}
    b["epsilon_craft"] = b.inchikey.map(lambda k: c.get(k, {}).get("epsilon_craft"))
    z = b.merge(m0[["inchikey", "eps_pred_M0"]], on="inchikey", how="left")
    z = z[z.epsilon_craft.notna()].copy()
    z["ae_craft"] = np.abs(z.epsilon_craft - z.epsilon)
    z["ae_m0"] = np.abs(z.eps_pred_M0 - z.epsilon)
    zm = z[z.eps_pred_M0.notna()].copy()
    d = (zm.ae_craft - zm.ae_m0)
    rng = np.random.default_rng(20261217)
    bs = rng.choice(d.to_numpy(), size=(4000, len(d)), replace=True).mean(axis=1) if len(d) else np.array([np.nan])
    out = {
        "schema": "innov2.craft_epsilon_benchmark_v2_eval/v1",
        "n_benchmark_v2": int(len(b)),
        "n_craft_ok_matched": int(len(z)),
        "n_m0_compared": int(len(zm)),
        "n_failed": int(sum(1 for v in craft.values() if v.get("status") != "OK")),
        "heavy_max": 12,
        "CRAFT_MAE": float(z.ae_craft.mean()), "CRAFT_RMSE": float(np.sqrt(((z.epsilon_craft - z.epsilon) ** 2).mean())),
        "CRAFT_bias": float((z.epsilon_craft - z.epsilon).mean()),
        "M0_MAE_same_subset": float(zm.ae_m0.mean()),
        "CRAFT_MAE_on_m0_subset": float(zm.ae_craft.mean()),
        "delta_MAE_CRAFT_minus_M0": float(d.mean()),
        "delta_MAE_ci95": [float(np.quantile(bs, 0.025)), float(np.quantile(bs, 0.975))],
        "n_CRAFT_better": int((d < 0).sum()),
        "by_source": {k: {"n": int(len(g)), "CRAFT_MAE": float(g.ae_craft.mean()),
                          "n_m0": int(g.eps_pred_M0.notna().sum()),
                          "M0_MAE": float(g.ae_m0.mean()) if g.eps_pred_M0.notna().any() else None}
                      for k, g in z.groupby("benchmark_source")},
        "worst_craft": z.assign(ae=z.ae_craft).nlargest(10, "ae")[
            ["name", "epsilon", "epsilon_craft", "eps_pred_M0", "ae"]].to_dict(orient="records"),
        "note": "benchmark v2 is compilation-disjoint from CORE and v1 but all are from the same "
                "ThermoML / NBS514 compilation families; not an independent primary-source test. "
                "CRAFT-epsilon predicts at 298.15 K; benchmark T 289-303 K.",
    }
    (INN2 / "craft_epsilon_benchmark_v2_eval.json").write_text(
        json.dumps(out, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps({k: v for k, v in out.items() if k != "worst_craft"}, indent=1, ensure_ascii=False))
    print("worst:", out["worst_craft"][:3])


if __name__ == "__main__":
    main()
