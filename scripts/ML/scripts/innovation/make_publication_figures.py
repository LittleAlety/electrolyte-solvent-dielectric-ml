#!/usr/bin/env python
"""Generate PUBLICATION_FIGURES/ for the INNOVATION 0-5 first-round results.

Figures:
  01_mixture_rules_lobo.png       system-level MAE of classical mixing rules (dev 36 systems)
  02_g_eff_distribution.png       g_eff distribution by HBD class (n=79)
  03_risk_coverage.png            risk-coverage (bootstrap uncertainty) n=79
  04_nbs514_external_scatter.png  M0 predicted vs measured for 73 NBS514 molecules
  05_je9002515_curve.png          new independent system: measured vs rules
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
FIG.mkdir(exist_ok=True)


def main():
    # 1. mixture rules
    r = json.loads((ROOT / "outputs/innov3_mixture/mixture_rules_evaluation.json").read_text(encoding="utf-8"))
    m = r["lobo"]["models"]
    names = ["power04", "looyenga", "bruggeman", "vol_linear", "lichtenecker", "cm", "mole_linear"]
    labels = ["power 0.4", "Looyenga 1/3", "Bruggeman", "vol linear", "Lichtenecker", "Clausius-Mossotti", "mole linear"]
    vals = [m[n]["system_MAE"] for n in names]
    fig, ax = plt.subplots(figsize=(7, 3.6))
    ax.barh(labels[::-1], vals[::-1], color=["#d62728", "#d62728", "#1f77b4", "#2ca02c", "#1f77b4", "#2ca02c", "#2ca02c"][::-1])
    ax.set_xlabel("system-level MAE (36 binary systems, LOBO)")
    ax.set_title("Classical dielectric mixing rules on 2,278 development points")
    for i, v in enumerate(vals[::-1]):
        ax.text(v + 0.01, i, f"{v:.3f}", va="center", fontsize=8)
    fig.tight_layout(); fig.savefig(FIG / "01_mixture_rules_lobo.png", dpi=160); plt.close(fig)

    # 2. g_eff distribution by HBD
    z = pd.read_csv(ROOT / "outputs/innovation/innov2/innov2_expanded_g_eff.csv")
    fig, ax = plt.subplots(figsize=(5.5, 3.8))
    for lab, sub, color in (("non-protic (HBD=0)", z[z.HBD == 0].g_eff, "#1f77b4"),
                            ("protic (HBD>0)", z[z.HBD > 0].g_eff, "#d62728")):
        ax.hist(np.clip(sub, 0, 25), bins=np.linspace(0, 25, 26), alpha=0.55, label=f"{lab} (n={len(sub)})", color=color)
    ax.set_yscale("log"); ax.set_xlabel("g_eff (Kirkwood-Frohlich, eps_inf=n_D^2)")
    ax.set_ylabel("count"); ax.legend(); ax.set_title("Effective correlation g_eff (n=79)")
    fig.tight_layout(); fig.savefig(FIG / "02_g_eff_distribution.png", dpi=160); plt.close(fig)

    # 3. risk-coverage
    d = json.loads((ROOT / "outputs/innovation/innov5/innov5_sufficiency_prototype.json").read_text(encoding="utf-8"))
    lv = d["levels"]
    fig, ax = plt.subplots(figsize=(5.5, 3.8))
    for k, c in (("M0", "#1f77b4"), ("M1", "#2ca02c"), ("M4", "#d62728")):
        rc = lv[k]["risk_coverage_bootstrap_std"]
        ax.plot([x["frac_retained"] for x in rc], [x["MAE_retained"] for x in rc], marker="o", label=k, color=c)
    ax.set_xlabel("fraction retained (sorted by bootstrap uncertainty)"); ax.set_ylabel("MAE (retained)")
    ax.set_title("Risk-coverage on n=79 (LOOCV)"); ax.legend()
    fig.tight_layout(); fig.savefig(FIG / "03_risk_coverage.png", dpi=160); plt.close(fig)

    # 4. external scatter
    p = pd.read_csv(ROOT / "outputs/innovation/innov1/structure_model_on_nbs514_predictions.csv")
    fig, ax = plt.subplots(figsize=(4.8, 4.4))
    ax.scatter(p.dielectric, p.eps_pred_M0_train79, s=14, alpha=0.7)
    lim = max(p.dielectric.max(), p.eps_pred_M0_train79.max()) * 1.05
    ax.plot([1, lim], [1, lim], "k--", lw=0.8)
    ax.set_xlabel("measured epsilon (NBS Circ. 514, n=73)"); ax.set_ylabel("predicted (M0 trained on n=79)")
    ax.set_title("External test: 73 compilation-disjoint molecules")
    for _, row in p.nlargest(3, "abs_err").iterrows():
        ax.annotate(row.compound_name[:22], (row.dielectric, row.eps_pred_M0_train79), fontsize=6)
    fig.tight_layout(); fig.savefig(FIG / "04_nbs514_external_scatter.png", dpi=160); plt.close(fig)

    # 5. new independent system
    z2 = pd.read_csv(ROOT / "outputs/innovation/innov1/je9002515_new_mixture_eval.csv")
    fig, ax = plt.subplots(figsize=(5.5, 3.8))
    for T, g in z2.groupby("T_K"):
        ax.plot(g.x1, g.epsilon_meas, "o", ms=3, label=f"meas {T:.0f} K")
        ax.plot(g.x1, g.lichtenecker, "-", lw=1)
        ax.plot(g.x1, g.looyenga, "--", lw=1)
    ax.set_xlabel("x1 (N-methylacetamide)"); ax.set_ylabel("epsilon")
    ax.set_title("New independent system je9002515: solid=Lichtenecker, dashed=Looyenga")
    fig.tight_layout(); fig.savefig(FIG / "05_je9002515_curve.png", dpi=160); plt.close(fig)

    print("figures written to", FIG)


if __name__ == "__main__":
    main()
