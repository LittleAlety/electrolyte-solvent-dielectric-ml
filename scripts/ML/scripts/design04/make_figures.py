#!/usr/bin/env python
"""DESIGN-04 figures (deterministic; PNG 200 dpi + SVG)."""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OUT = ROOT / "docs/design04/figures"
OUT.mkdir(parents=True, exist_ok=True)
plt.rcParams.update({"font.size": 10, "axes.grid": True, "grid.alpha": 0.3,
                     "figure.dpi": 110, "savefig.dpi": 200})


def save(fig, name):
    fig.tight_layout()
    fig.savefig(OUT / f"{name}.png", bbox_inches="tight")
    fig.savefig(OUT / f"{name}.svg", bbox_inches="tight")
    plt.close(fig)


def fig1():
    d = pd.read_csv(ROOT / "outputs/design04/error_theory/propagation_validation_summary.csv")
    fig, axes = plt.subplots(1, 2, figsize=(10, 3.8))
    for rule, color in [("looyenga", "#1f77b4"), ("lichtenecker", "#d62728")]:
        r = d[d.rule == rule].sort_values("delta")
        axes[0].plot(r.delta, r.median_ratio_mc_over_first, "o-", color=color, label=f"{rule}: first order")
        axes[0].plot(r.delta, r.median_ratio_mc_over_second, "s--", color=color, alpha=0.6,
                     label=f"{rule}: second order")
        axes[1].plot(r.delta, r.mean_coverage80_first, "o-", color=color, label=f"{rule}: first order")
        axes[1].plot(r.delta, r.mean_coverage80_second, "s--", color=color, alpha=0.6,
                     label=f"{rule}: second order")
    axes[0].axhline(1.0, color="k", lw=0.8)
    axes[0].set_xlabel("endpoint Gaussian $\\delta=\\sigma$")
    axes[0].set_ylabel("median MC / analytic $sd(\\Delta x)$")
    axes[0].set_title("(a) first/second-order variance ratio")
    axes[0].legend(fontsize=7)
    axes[1].axhline(0.8, color="k", lw=0.8, ls=":")
    axes[1].set_xlabel("endpoint Gaussian $\\delta=\\sigma$")
    axes[1].set_ylabel("empirical 80% interval coverage")
    axes[1].set_title("(b) 80% coverage (nominal 0.80)")
    axes[1].legend(fontsize=7)
    save(fig, "fig1_error_propagation_validation")


def fig2():
    d = pd.read_csv(ROOT / "outputs/design04/nonideal/model_benchmark.csv")
    d = d[d.split == "test"]
    models = [f"M{i}" for i in range(9)]
    fig, axes = plt.subplots(1, 3, figsize=(12, 3.8))
    for ax, st in zip(axes, ["overall", "protic", "aprotic"]):
        x = d[d.stratum == st].set_index("model").reindex(models).rmse
        colors = ["#999999"] * 6 + ["#2ca02c", "#ff7f0e", "#1f77b4"]
        ax.bar(models, x.values, color=colors)
        ax.set_title(f"test {st}")
        ax.set_ylabel("RMSE")
        ax.axhline(x.get("M5", np.nan), color="k", ls="--", lw=0.8, label="M5 baseline")
        ax.tick_params(axis="x", rotation=45)
    axes[0].legend(fontsize=7)
    fig.suptitle("Non-ideal dielectric models: independent test RMSE (dev-fitted; M8 uses 1 mixture point)", y=1.02)
    save(fig, "fig2_nonideal_model_rmse")


def fig3():
    pred = pd.read_csv(ROOT / "outputs/design04/risk/risk_primary_predictions.csv")
    ds = pd.read_csv(ROOT / "outputs/design03/designability_scores.csv")
    fig, axes = plt.subplots(1, 2, figsize=(10, 3.8))
    # reliability
    p = pred.pred_hit_prob.to_numpy(); y = pred.hit.to_numpy().astype(float)
    bins = np.linspace(0, 1, 11)
    idx = np.clip(np.digitize(p, bins) - 1, 0, 9)
    pm = [p[idx == b].mean() if (idx == b).any() else np.nan for b in range(10)]
    om = [y[idx == b].mean() if (idx == b).any() else np.nan for b in range(10)]
    nn = [int((idx == b).sum()) for b in range(10)]
    axes[0].plot([0, 1], [0, 1], "k:", lw=0.8)
    axes[0].plot(pm, om, "o-", color="#1f77b4")
    for a, b, n in zip(pm, om, nn):
        if np.isfinite(a):
            axes[0].annotate(str(n), (a, b), fontsize=7, xytext=(3, 3), textcoords="offset points")
    axes[0].set_xlabel("predicted hit probability (dev-trained S7 model)")
    axes[0].set_ylabel("observed hit rate")
    axes[0].set_title("(a) reliability on independent test (labels=bin n)")
    # risk-coverage: keep safest (lowest fail risk) first
    def rc(risk, hit):
        order = np.argsort(risk)
        cov = np.linspace(0.1, 1.0, 19)
        return [hit[order][:max(1, int(round(c * len(hit))))].mean() for c in cov], cov
    h7, cov = rc(pred.pred_fail_prob.to_numpy(), pred.hit.to_numpy().astype(float))
    def z(s):
        s = pd.to_numeric(s, errors="coerce")
        return (s - s.mean()) / (s.std() + 1e-12)
    d3_risk = (z(-ds.F_x) + z(ds.model_spread) + z(ds.rule_spread_x) + z(ds.contrast_rel)) / 4
    h3, _ = rc(d3_risk.to_numpy(), ds.hit.astype(float).to_numpy())
    axes[1].plot(cov, h7, "o-", label="DESIGN-04 S7 design-time risk")
    axes[1].plot(cov, h3, "s--", label="DESIGN-03 composite risk")
    axes[1].axhline(0.90, color="r", ls=":", lw=0.8, label="D3-G3 threshold 0.90")
    axes[1].axvline(0.5, color="k", ls=":", lw=0.8)
    axes[1].set_xlabel("coverage (fraction of tasks kept)")
    axes[1].set_ylabel("hit rate among kept")
    axes[1].set_title("(b) risk-coverage")
    axes[1].legend(fontsize=7)
    save(fig, "fig3_risk_calibration_coverage")


def fig4():
    s = pd.read_csv(ROOT / "outputs/design04/multiproperty/joint_design_summary.csv")
    m = pd.read_csv(ROOT / "outputs/design04/viscosity/matched_systems.csv")
    ts = m[m.record_type == "tier_summary"]
    fig, axes = plt.subplots(1, 2, figsize=(10, 3.8))
    groups = ["ALL", "aprotic", "protic"]
    sub = s[s.group.isin(groups)].set_index("group").reindex(groups)
    x = np.arange(len(groups)); w = 0.38
    axes[0].bar(x - w / 2, sub.hit_both.fillna(0).values, w, label="hit_both")
    axes[0].bar(x + w / 2, sub.unreachable_frac.fillna(0).values, w, label="unreachable/not feasible")
    axes[0].set_xticks(x); axes[0].set_xticklabels(groups)
    axes[0].set_ylim(0, 1.05); axes[0].set_ylabel("fraction")
    axes[0].set_title("(a) joint design evaluation on Tier A/B matched systems")
    axes[0].legend(fontsize=7)
    tr = ts[ts.tier.isin(["A", "B", "C", "D"])]
    axes[1].bar(tr.tier.values, tr.n_systems.values, color="#1f77b4")
    for i, (_, r) in enumerate(tr.iterrows()):
        axes[1].text(i, r.n_systems + 0.5, f"{int(r.n_systems)} sys\n{int(r.n_points)} pts",
                     ha="center", fontsize=7)
    axes[1].set_ylim(0, max(tr.n_systems.values) * 1.35)
    axes[1].set_ylabel("number of (DOI,pair,T) systems")
    axes[1].set_title("(b) viscosity matched-data quality tiers")
    save(fig, "fig4_multiproperty_and_data_tiers")


def fig5():
    ps = pd.read_csv(ROOT / "outputs/design04/acquisition/policy_summary.csv")
    cc = pd.read_csv(ROOT / "outputs/design04/acquisition/conformal_coverage.csv")
    fig, axes = plt.subplots(1, 2, figsize=(10, 3.8))
    pols = ["P1_fixed_equal", "P5_target", "P6_dopt", "P7_info_gain", "P10_expected_hit"]
    for pol in pols:
        d = ps[(ps.policy == pol) & (ps.stratum == "ALL")].sort_values("budget")
        if len(d):
            axes[0].plot(d.budget, d.hit_rate, "o-", label=pol)
    axes[0].set_xlabel("measurement budget"); axes[0].set_ylabel("hit rate (ALL tasks)")
    axes[0].set_title("(a) acquisition policies (P1 fixed grid is the baseline)")
    axes[0].legend(fontsize=7)
    d = cc[(cc.target == "recommended_x") & (cc.method == "global_split") & (cc.stratum == "ALL")]
    for nom, col in [(0.8, "#1f77b4"), (0.9, "#d62728"), (0.95, "#2ca02c")]:
        r = d[np.isclose(d.nominal, nom)].sort_values("budget")
        if len(r):
            axes[1].plot(r.budget, r.empirical_coverage, "o-", color=col, label=f"nominal {nom}")
    axes[1].axhline(0.8, color="#1f77b4", ls=":", lw=0.7)
    axes[1].axhline(0.9, color="#d62728", ls=":", lw=0.7)
    axes[1].set_xlabel("measurement budget"); axes[1].set_ylabel("empirical coverage (recommended x)")
    axes[1].set_title("(b) split conformal coverage (dev-calibrated, independent test)")
    axes[1].legend(fontsize=7)
    save(fig, "fig5_acquisition_and_conformal")


if __name__ == "__main__":
    fig1(); fig2(); fig3(); fig4(); fig5()
    print("figures written to", OUT)
