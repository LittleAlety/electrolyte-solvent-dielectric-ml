#!/usr/bin/env python
"""DESIGN-06 inverse bootstrap CIs, external subset, tolerance 0.5 summary and joint eta replay."""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
sys.path.insert(0, str(ROOT / "scripts/design06"))
import data as D  # noqa: E402
OUT = ROOT / "outputs/design06"; DES = OUT / "design"; MET = OUT / "metrics"
SEED = 20261218


def boot_cond(df, cond, nboot=1000, seed=SEED):
    """Conditional mean of bool column with component cluster bootstrap."""
    d = df.dropna(subset=[cond])
    if len(d) == 0:
        return {}
    comps = d.component.dropna().unique()
    def stat(sub):
        return float(sub[cond].astype(float).mean()), len(sub)
    r0, n0 = stat(d)
    if len(comps) < 2:
        return {"estimate": r0, "ci95": [np.nan, np.nan], "n": n0, "n_clusters": int(len(comps))}
    agg = d.groupby("component")[cond].agg(["sum", "count"]).to_numpy(float)
    rng = np.random.default_rng(seed)
    vals = []
    for _ in range(nboot):
        pick = rng.integers(0, len(agg), len(agg))
        sums = agg[pick, 0].sum(); cnt = agg[pick, 1].sum()
        vals.append(float(sums / cnt) if cnt > 0 else np.nan)
    return {"estimate": r0, "ci95": [float(np.quantile(vals, 0.025)), float(np.quantile(vals, 0.975))],
            "n": n0, "n_clusters": int(len(comps))}


def main():
    grid = pd.read_csv(DES / "inverse_grid_replay.csv.gz")
    cont = pd.read_csv(DES / "inverse_continuous_replay.csv.gz")
    rows = []
    for name, df in [("grid", grid), ("continuous", cont)]:
        for model in ["M47", "M09", "M13", "M16"]:
            for b in ([1] if name == "continuous" else [0, 1, 2, 3]):
                d = df[(df.model == model) & (df.budget == b) & (df.tol == 1.0)].copy()
                if not len(d):
                    continue
                acc = boot_cond(d, "accepted", nboot=500)
                hit = boot_cond(d[d.accepted], "hit", nboot=500)
                succ = boot_cond(d, "hit", nboot=500)
                rows.append({"replay": name, "model": model, "budget": b,
                             "acceptance": acc.get("estimate"), "acceptance_ci": acc.get("ci95"),
                             "accepted_hit": hit.get("estimate"), "accepted_hit_ci": hit.get("ci95"),
                             "all_success": succ.get("estimate"), "all_success_ci": succ.get("ci95"),
                             "n": acc.get("n"), "n_clusters": acc.get("n_clusters")})
    bs = pd.DataFrame(rows)
    bs.to_csv(MET / "inverse_bootstrap.csv", index=False)
    # external subset (split_origin == external)
    ext_rows = []
    for name, df in [("grid", grid), ("continuous", cont)]:
        for model in ["M47", "M09", "M13", "M16"]:
            for b in sorted(df.budget.unique()):
                for tol in [1.0, 0.5]:
                    d = df[(df.model == model) & (df.budget == b) & (df.tol == tol) & (df.split_origin == "external")]
                    if not len(d):
                        continue
                    a = d[d.accepted]
                    ext_rows.append({"replay": name, "model": model, "budget": int(b), "tol": tol,
                                     "n": len(d), "acceptance": float(d.accepted.mean()),
                                     "accepted_hit": float(a.hit.mean()) if len(a) else np.nan,
                                     "all_success": float(d.hit.mean())})
    pd.DataFrame(ext_rows).to_csv(MET / "inverse_external_summary.csv", index=False)
    # tolerance 0.5 summary (already in summaries but explicit compact)
    s = pd.concat([pd.read_csv(MET / "inverse_grid_summary.csv"), pd.read_csv(MET / "inverse_continuous_summary.csv")], ignore_index=True)
    s.to_csv(MET / "inverse_all_summary.csv", index=False)

    # joint eta replay: merge grid replay with matched viscosity rows at same condition/composition
    curves, pts, aux, visc_j, diag = D.load_curves()
    jp = pd.read_csv(ROOT / "outputs/design04/viscosity/joint_property_dataset.csv")
    jp = jp[jp.x_a.bin if False else np.isfinite(jp.x_a)].copy()
    jp["T"] = pd.to_numeric(jp["T"], errors="coerce")
    jp["x"] = pd.to_numeric(jp.x_a, errors="coerce")
    jp = jp[np.isfinite(jp.x) & np.isfinite(jp["T"]) & np.isfinite(jp.viscosity_Pa_s)]
    # pure eta endpoints per system
    endpoints = jp.groupby(["doi", "pair_key", "T"]).agg(eta_a=("eta_a_pure_Pa_s", "first"),
                                                          eta_b=("eta_b_pure_Pa_s", "first"),
                                                          tier=("tier", "first")).reset_index()
    # match grid replay x_star to joint rows exact composition
    g = grid[grid.model.isin(["M47", "M09", "M13", "M16"]) & (grid.tol == 1.0)].copy()
    g["T"] = g["T"].astype(float)
    # merge on doi,pair,T,x_star~x; nearest tolerance 1e-4
    jp2 = jp[["doi", "pair_key", "T", "x", "viscosity_Pa_s", "tier"]].rename(columns={"x": "x_star", "pair_key": "pair"})
    # round compositions to 4 decimals for exact match
    jp2["xr"] = jp2.x_star.round(4); g["xr"] = g.x_star.round(4)
    m = g.merge(jp2, on=["doi", "pair", "T", "xr"], suffixes=("", "_j"))
    if len(m):
        ep = endpoints.rename(columns={"pair_key": "pair", "tier": "tier_sys"})
        m["T"] = m["T"].astype(float)
        m = m.merge(ep, on=["doi", "pair", "T"], how="left")
        m["eta_cap"] = 1.25 * np.sqrt(m.eta_a * m.eta_b)
        m["eta_pred_ideal"] = np.exp(m.x_star * np.log(m.eta_a) + (1 - m.x_star) * np.log(m.eta_b))
        m["joint_accepted"] = m.accepted & (m.eta_pred_ideal <= m.eta_cap)
        m["hit_eta"] = m.viscosity_Pa_s <= m.eta_cap
        m["hit_both"] = m.hit & m.hit_eta
        jr = []
        for (model, b, tier), d in m.groupby(["model", "budget", "tier_sys"]):
            acc = d[d.joint_accepted]
            jr.append({"model": model, "budget": int(b), "tier_group": tier, "n": len(d),
                       "n_systems": int(d.curve_id.nunique()), "n_pairs": int(d["pair"].nunique()),
                       "n_dois": int(d.doi.nunique()),
                       "joint_acceptance": float(d.joint_accepted.mean()),
                       "accepted_joint_hit": float(acc.hit_both.mean()) if len(acc) else np.nan,
                       "all_joint_success": float((d.joint_accepted & d.hit_both).mean()),
                       "eta_cap_feasible_rate": float(d.hit_eta.mean())})
        jdf = pd.DataFrame(jr)
        jdf.to_csv(MET / "joint_eta_summary.csv", index=False)
        # strict A/B summary
        strict = m[m.tier_sys.isin(["A", "B"])]
        jr2 = []
        for (model, b), d in strict.groupby(["model", "budget"]):
            acc = d[d.joint_accepted]
            jr2.append({"model": model, "budget": int(b), "tier_group": "A_B_strict", "n": len(d),
                        "n_systems": int(d.curve_id.nunique()), "n_pairs": int(d["pair"].nunique()),
                        "n_dois": int(d.doi.nunique()),
                        "joint_acceptance": float(d.joint_accepted.mean()),
                        "accepted_joint_hit": float(acc.hit_both.mean()) if len(acc) else np.nan,
                        "all_joint_success": float((d.joint_accepted & d.hit_both).mean()),
                        "eta_cap_feasible_rate": float(d.hit_eta.mean())})
        pd.concat([jdf, pd.DataFrame(jr2)], ignore_index=True).to_csv(MET / "joint_eta_summary.csv", index=False)
        print("joint rows", len(m), "tiers", m.tier_sys.value_counts().to_dict(),
              "systems", m[["doi", "pair", "T"]].drop_duplicates().shape[0])
        print(jdf[jdf.budget == 1].round(3).to_string(index=False))
    else:
        (MET / "joint_eta_summary.csv").write_text("no matched joint rows\n", encoding="utf-8")
    print(bs[bs.budget == 1].round(3).to_string(index=False))


if __name__ == "__main__":
    main()
