#!/usr/bin/env python
"""DESIGN-03A: reproduction audit for DESIGN-02 key numbers + multi-seed + cluster bootstrap.

Outputs (outputs/design03/):
  design02_reproduction.csv     (input data hashes)
  multiseed_reproduction.csv    (multi-seed reproduction of 02A headline hit rate)
  task_dependency_audit.csv     (task construction / dedupe / counts)
  candidate_count_audit.csv     (90 candidates: 13 systems x targets)
  endpoint_error_definition.md  (delta = sigma, MAE = 0.798 sigma)
  endpoint_error_definition.csv
"""

from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.interpolate import PchipInterpolator

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OUT = ROOT / "outputs/design03"
IN01 = ROOT / "outputs/design01"
IN02 = ROOT / "outputs/design02"
sys.path.insert(0, str(ROOT / "scripts/design01"))
from mix_utils import rules  # noqa: E402


def sha16(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()[:16]


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    rows = []

    # --- task dependency audit ---
    t = pd.read_csv(IN01 / "inverse_design_tasks.csv")
    b0 = t[t.budget_measurements == 0]
    audit = {
        "n_task_rows": int(len(t)),
        "n_unique_task_id": int(t.task_id.nunique()),
        "n_base_tasks_budget0": int(len(b0)),
        "b0_dup_task_id": int(b0.task_id.duplicated().sum()),
        "n_groups": int(t.group.nunique()),
        "n_pairs": int(t.pair.nunique()),
        "n_dois": int(t.doi.nunique()),
        "n_group_xstar": int(b0.groupby(["group", "x_star"]).ngroups),
        "half_width_tiers": sorted(b0.half_width_tier.unique().tolist()),
        "task_sha256_16": sha16(IN01 / "inverse_design_tasks.csv"),
    }
    pd.DataFrame([audit]).to_csv(OUT / "task_dependency_audit.csv", index=False)

    # --- candidate count audit ---
    c = pd.read_csv(IN02 / "design02d_candidates.csv")
    cc = c.groupby(["doi", "pair", "T_K"]).agg(
        n_targets=("eps_target", "size"),
        eps_min=("eps_span_of_system", "first"),
    ).reset_index()
    cc.to_csv(OUT / "candidate_count_audit.csv", index=False)

    # --- data hashes ---
    for f in [IN01 / "inverse_design_tasks.csv", IN01 / "independent_mixture_testset.csv",
              IN02 / "design02d_candidates.csv", IN02 / "binary_viscosity_candidates.csv",
              IN02 / "design_precision_requirement.json"]:
        rows.append({"file": str(f.relative_to(ROOT)), "sha256_16": sha16(f)})
    pd.DataFrame(rows).to_csv(OUT / "design02_reproduction.csv", index=False)

    # --- endpoint error definition ---
    defs = []
    for delta in [0.0, 0.1, 0.25, 0.5, 1.0, 2.0, 3.0, 5.0, 8.0, 12.0]:
        defs.append({"delta_sigma": delta,
                     "mae_if_gaussian": round(delta * np.sqrt(2 / np.pi), 4),
                     "rmse_if_gaussian": round(delta, 4),
                     "note": "delta is the Gaussian standard deviation sigma; MAE = sigma*sqrt(2/pi)"})
    pd.DataFrame(defs).to_csv(OUT / "endpoint_error_definition.csv", index=False)
    (OUT / "endpoint_error_definition.md").write_text(
        "# Endpoint error definition (DESIGN-03A)\n\n"
        "DESIGN-02A perturbs each pure-component permittivity by an independent Gaussian\n"
        "e ~ N(0, delta^2).  **delta is the standard deviation sigma**, not the MAE and not\n"
        "a deterministic absolute-error bound.  For a Gaussian:\n\n"
        "- MAE = sigma * sqrt(2/pi) = 0.7979 * sigma\n"
        "- RMSE = sigma\n\n"
        "So the reported threshold 'delta = 0.77 for 80% hit (aprotic, Lichtenecker)' means\n"
        "MAE = 0.61, and 'delta = 1.08 (Looyenga)' means MAE = 0.86.  The empirical\n"
        "perturbation distribution is Gaussian by construction in DESIGN-02A; real model\n"
        "residuals are NOT Gaussian (DESIGN-03B tests correlated, biased, relative,\n"
        "heteroscedastic, heavy-tailed, and residual-resampled errors).\n",
        encoding="utf-8")

    # --- multi-seed reproduction of 02A (aprotic Looyenga, tier 1.0, delta=1.0) ---
    test = pd.read_csv(IN01 / "independent_mixture_testset.csv")
    test["group"] = test.doi + "|" + test.pair + "|" + test["T"].astype(str)
    tasks = []
    for g, sub in test.groupby("group"):
        sub = sub.sort_values("x1")
        if sub.stratum.iloc[0] != "aprotic":
            continue
        interior = sub[(sub.x1 > 0.05) & (sub.x1 < 0.95)]
        if len(interior) < 5:
            continue
        e1 = float(sub.eps1.iloc[0]); e2 = float(sub.eps2.iloc[0])
        vm1 = float(sub.mw1.iloc[0] / sub.rho1.iloc[0]); vm2 = float(sub.mw2.iloc[0] / sub.rho2.iloc[0])
        interp = PchipInterpolator(sub.x1.to_numpy(), sub.epsilon_meas.to_numpy(), extrapolate=True)
        xg = np.linspace(0.10, 0.90, 201)
        seen = set()
        for xstar in (0.3, 0.5, 0.7):
            i = int(np.argmin(np.abs(interior.x1.to_numpy() - xstar)))
            r = interior.iloc[i]
            key = (round(float(r.x1), 4), round(float(r.epsilon_meas), 4))
            if key in seen:
                continue
            seen.add(key)
            for tier in (0.5, 1.0, 2.0):
                tasks.append({"group": g, "x_star": float(r.x1),
                              "center": float(r.epsilon_meas),
                              "half": max(tier, 0.05 * float(r.epsilon_meas)),
                              "tier": tier, "e1": e1, "e2": e2, "vm1": vm1, "vm2": vm2,
                              "interp": interp, "xg": xg})
    # vectorised per task for delta=1.0, Looyenga, tier 1.0, multiple seeds
    seed_hits = {}
    for seed in (1, 2, 3, 4, 5):
        rng = np.random.default_rng(seed)
        hits = []
        for tk in tasks:
            if tk["tier"] != 1.0:
                continue
            a1 = np.maximum(1.0, tk["e1"] + rng.normal(0, 1.0, size=100))
            a2 = np.maximum(1.0, tk["e2"] + rng.normal(0, 1.0, size=100))
            x = tk["xg"][None, :]
            arr = (x * a1[:, None] ** (1 / 3) + (1 - x) * a2[:, None] ** (1 / 3)) ** 3
            j = np.argmin(np.abs(arr - tk["center"]), axis=1)
            et = tk["interp"](tk["xg"][j])
            hits.append(np.mean(np.abs(et - tk["center"]) <= tk["half"]))
        seed_hits[seed] = float(np.mean(hits))
    rep = pd.DataFrame([{"metric": "aprotic_looyenga_tier1_delta1_hit",
                         "seed": s, "value": round(v, 4)} for s, v in seed_hits.items()])
    rep.to_csv(OUT / "multiseed_reproduction.csv", index=False)
    print("audit", json.dumps(audit, indent=1))
    print("seed hits", seed_hits)
    print("candidates", len(c), "systems", c.groupby(["doi", "pair"]).ngroups)


if __name__ == "__main__":
    main()
