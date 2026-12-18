#!/usr/bin/env python
"""PUBLICATION_FIGURES/08_craft_external_v2.png: CRAFT-eps vs M0 on benchmark v2.

Two panels: measured vs predicted for the 146 molecules where both are available
(log-log axes since epsilon spans 1.5-181).
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
FIG = ROOT / "PUBLICATION_FIGURES"


def main():
    b = pd.read_csv(ROOT / "outputs/innovation/innov1/nbs514_open_benchmark_v2.csv")
    m0 = pd.read_csv(ROOT / "outputs/innovation/innov1/m0_on_benchmark_v2_predictions.csv")
    c = json.loads((ROOT / "outputs/innovation/innov2/craft_epsilon_benchmark_v2.json")
                   .read_text(encoding="utf-8"))["results"]
    b["craft"] = b.inchikey.map(lambda k: c.get(k, {}).get("epsilon_craft"))
    z = b.merge(m0[["inchikey", "eps_pred_M0"]], on="inchikey", how="left")
    z = z[z.craft.notna() & z.eps_pred_M0.notna()].copy()
    z["ae_c"] = np.abs(z.craft - z.epsilon)
    z["ae_m"] = np.abs(z.eps_pred_M0 - z.epsilon)
    fig, ax = plt.subplots(1, 2, figsize=(10, 4.2))
    for a, col, lab, mae in [
            (ax[0], "craft", "CRAFT-ε", z.ae_c.mean()),
            (ax[1], "eps_pred_M0", "M0 (ridge on RDKit)", z.ae_m.mean())]:
        a.scatter(z.epsilon, z[col], s=18, alpha=.7, edgecolors="none")
        lim = [1, 200]
        a.plot(lim, lim, "k--", lw=1)
        a.set_xscale("log"); a.set_yscale("log")
        a.set_xlim(lim); a.set_ylim(lim)
        a.set_xlabel("measured ε"); a.set_ylabel("predicted ε")
        a.set_title(f"{lab}  MAE={mae:.2f} (n={len(z)})")
        a.grid(alpha=.3)
    fig.suptitle("Benchmark v2 external set: 146 molecules with both predictions")
    fig.tight_layout()
    out = FIG / "08_craft_external_v2.png"
    fig.savefig(out, dpi=160)
    plt.close(fig)
    print("wrote", out)


if __name__ == "__main__":
    main()
