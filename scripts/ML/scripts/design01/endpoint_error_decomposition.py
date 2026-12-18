#!/usr/bin/env python
"""D01-B: endpoint error decomposition with density-based volume fraction (DESIGN-01.1).

Uses mix_utils.rules with phi1 from experimental density; S0 = M0 endpoints;
S1 = experimental endpoints; S2 = 1/3-point Redlich-Kister (n_coef 1/3, target excluded).

Outputs: outputs/design01/{endpoint_error_decomposition.json, endpoint_error_by_stratum.json}
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
sys.path.insert(0, str(ROOT / "scripts/design01"))
from mix_utils import rules, fit_rk, apply_rk  # noqa: E402

OUT = ROOT / "outputs/design01"
TEST = OUT / "independent_mixture_testset.csv"
M0 = OUT / "testset_endpoint_m0_predictions.json"


def group_mae(df, col):
    per = df.assign(ae=(df[col] - df.epsilon_meas).abs()).groupby("group").ae.mean()
    return float(per.mean()), float(per.median())


def main():
    t = pd.read_csv(TEST)
    t["group"] = t.doi + "|" + t.pair + "|" + t["T"].astype(str)
    m0 = json.loads(M0.read_text(encoding="utf-8"))
    t["e1_m0"] = t.ik1.map(m0); t["e2_m0"] = t.ik2.map(m0)
    ok = t.e1_m0.notna() & t.e2_m0.notna() & (t.e1_m0 > 1) & (t.e2_m0 > 1)

    r1 = rules(t.x1, t.phi1, t.eps1, t.eps2)
    for k, v in r1.items():
        t["S1_" + k] = v
    r0 = rules(t.x1, t.phi1, t.e1_m0.fillna(t.eps1), t.e2_m0.fillna(t.eps2))
    for k, v in r0.items():
        t["S0_" + k] = v
    t["m0_endpoint_ok"] = ok

    res = {"schema": "design01.endpoint_error_decomposition/v1.1",
           "n_rows": int(len(t)), "n_groups": int(t.group.nunique()),
           "n_pairs": int(t.pair.nunique()), "n_dois": int(t.doi.nunique()),
           "strata": t.stratum.value_counts().to_dict(),
           "phi_source": t.phi_source.value_counts().to_dict(),
           "models": {}}
    for cond, prefix in (("S0", "S0_"), ("S1", "S1_")):
        for rule in ("mole_linear", "vol_linear", "lichtenecker", "looyenga", "cm", "jouyban"):
            col = prefix + rule
            sub = t if cond == "S1" else t[t.m0_endpoint_ok]
            gm, gmed = group_mae(sub, col)
            e = sub[col] - sub.epsilon_meas
            res["models"][f"{cond}:{rule}"] = {
                "group_MAE": gm, "group_median": gmed,
                "point_MAE": float(e.abs().mean()), "point_bias": float(e.mean()),
                "point_RMSE": float(np.sqrt((e ** 2).mean())), "n": int(len(sub))}

    # per-stratum
    res["by_stratum"] = {}
    for s, sub in t.groupby("stratum"):
        d = {"n_rows": int(len(sub)), "n_pairs": int(sub.pair.nunique()),
             "n_groups": int(sub.group.nunique()), "S0": {}, "S1": {}}
        for rule in ("mole_linear", "lichtenecker", "looyenga", "cm"):
            d["S1"][rule] = {"group_MAE": group_mae(sub, "S1_" + rule)[0]}
            s0 = sub[sub.m0_endpoint_ok]
            d["S0"][rule] = {"group_MAE": group_mae(s0, "S0_" + rule)[0] if len(s0) else None}
        res["by_stratum"][s] = d

    # S2: 1-point / 3-point RK calibration with strict target exclusion
    s2_rows = []
    for g, sub in t.groupby("group"):
        sub = sub.sort_values("x1")
        e1 = float(sub.eps1.iloc[0]); e2 = float(sub.eps2.iloc[0])
        for k in (1, 3):
            for xstar in (0.3, 0.5, 0.7):
                interior = sub[(sub.x1 > 0.05) & (sub.x1 < 0.95)].reset_index(drop=True)
                i = int(np.argmin(np.abs(interior.x1.to_numpy() - xstar)))
                r = interior.iloc[i]
                tmask = (np.isclose(interior.x1.to_numpy(), float(r.x1)) &
                         np.isclose(interior.epsilon_meas.to_numpy(), float(r.epsilon_meas)))
                cand = interior[~tmask].reset_index(drop=True)
                xs = cand.x1.to_numpy()
                if len(xs) < k:
                    continue
                qs = (0.5,) if k == 1 else (0.25, 0.5, 0.75)
                ci = sorted({int(np.argmin(np.abs(xs - q))) for q in qs})
                if len(ci) < k:
                    continue
                cal = cand.iloc[ci]
                base = cal.x1.to_numpy() * e1 + (1 - cal.x1.to_numpy()) * e2
                coef = fit_rk(cal.x1.to_numpy(), cal.epsilon_meas.to_numpy() - base, n_coef=k)
                rest = cand.drop(index=cal.index)
                pred = rest.x1.to_numpy() * e1 + (1 - rest.x1.to_numpy()) * e2 + \
                    apply_rk(rest.x1.to_numpy(), coef)
                for (_, row), pv in zip(rest.iterrows(), pred):
                    s2_rows.append({"group": g, "k": k, "xstar": xstar, "x1": row.x1,
                                    "epsilon_meas": row.epsilon_meas, "pred": float(pv)})
    s2 = pd.DataFrame(s2_rows)
    s2.to_csv(OUT / "s2_calibration_predictions.csv", index=False)
    res["S2_redlich_kister"] = {}
    for k, g in s2.groupby("k"):
        per = g.assign(ae=(g.pred - g.epsilon_meas).abs()).groupby("group").ae.mean()
        res["S2_redlich_kister"][f"k={k}"] = {"group_MAE": float(per.mean()),
                                              "n_groups": int(g.group.nunique()),
                                              "n_points": int(len(g))}
    res["S1_interior_vs_endpoint"] = {
        "endpoint_MAE_mole_linear": float(np.abs(
            t.loc[(t.x1 <= 0.02) | (t.x1 >= 0.98), "S1_mole_linear"] -
            t.loc[(t.x1 <= 0.02) | (t.x1 >= 0.98), "epsilon_meas"]).mean()),
        "interior_MAE_mole_linear": float(np.abs(
            t.loc[(t.x1 > 0.02) & (t.x1 < 0.98), "S1_mole_linear"] -
            t.loc[(t.x1 > 0.02) & (t.x1 < 0.98), "epsilon_meas"]).mean()),
    }
    (OUT / "endpoint_error_decomposition.json").write_text(json.dumps(res, indent=2, ensure_ascii=False),
                                                          encoding="utf-8")
    (OUT / "endpoint_error_by_stratum.json").write_text(json.dumps(res, indent=2, ensure_ascii=False),
                                                       encoding="utf-8")
    print("models:")
    for k, v in res["models"].items():
        print(f"  {k:28s} groupMAE {v['group_MAE']:.3f} pointMAE {v['point_MAE']:.3f} n={v['n']}")
    print("by stratum:")
    for s, d in res["by_stratum"].items():
        print(" ", s, "n", d["n_rows"], "pairs", d["n_pairs"],
              "S1", {k: round(v["group_MAE"], 3) for k, v in d["S1"].items()},
              "S0", {k: round(v["group_MAE"], 3) if v["group_MAE"] else None for k, v in d["S0"].items()})
    print("S2", res["S2_redlich_kister"])


if __name__ == "__main__":
    main()
