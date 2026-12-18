#!/usr/bin/env python
"""Family breakdown of the CRAFT-epsilon vs M0 external benchmark-v2 errors.

Output: outputs/innovation/innov2/craft_epsilon_benchmark_v2_by_family.json
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
sys.path.insert(0, str(ROOT / "scripts/innovation"))
from family_analysis import family  # noqa: E402


def main():
    b = pd.read_csv(ROOT / "outputs/innovation/innov1/nbs514_open_benchmark_v2.csv")
    c = json.loads((ROOT / "outputs/innovation/innov2/craft_epsilon_benchmark_v2.json")
                   .read_text(encoding="utf-8"))["results"]
    m0 = pd.read_csv(ROOT / "outputs/innovation/innov1/m0_on_benchmark_v2_predictions.csv")
    b["craft"] = b.inchikey.map(lambda k: c.get(k, {}).get("epsilon_craft"))
    b["family"] = [family(s) for s in b.smiles]
    b = b[b.craft.notna()].merge(m0[["inchikey", "eps_pred_M0"]], on="inchikey", how="left")
    b["ae_c"] = (b.craft - b.epsilon).abs()
    b["ae_m"] = (b.eps_pred_M0 - b.epsilon).abs()
    g = b.groupby("family").agg(n=("ae_c", "size"), CRAFT_MAE=("ae_c", "mean"),
                                CRAFT_median=("ae_c", "median"), M0_MAE=("ae_m", "mean"),
                                mean_epsilon=("epsilon", "mean")).round(2).reset_index()
    res = {"schema": "innov2.craft_v2_by_family/v1",
           "families": g.to_dict(orient="records"),
           "note": "family = single priority SMARTS class (family_analysis.py); CRAFT on benchmark v2 "
                   "148 heavy<=12; M0 present on 146; per-family means with small n are noisy"}
    (ROOT / "outputs/innovation/innov2/craft_epsilon_benchmark_v2_by_family.json").write_text(
        json.dumps(res, indent=2, ensure_ascii=False), encoding="utf-8")
    print(g.to_string())


if __name__ == "__main__":
    main()
