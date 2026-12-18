#!/usr/bin/env python
"""D01-E: blind design cases on independent aprotic binary systems (DESIGN-01.1 fix).

Fixes vs DESIGN-01:
  * CRAFT training overlap classification is now explicit per molecule:
    the 11 endpoint molecules of the blind cases are ALL in the CRAFT training list
    (A class); the report no longer claims "not in CRAFT training".
  * volume fraction from density;
  * task key includes DOI + pair + T + x* + half-width tier;
  * hit = |eps_true_at_xrec - target| <= half_width;
  * S1 and CRAFT/M0 are compared on the COMMON task subset where all three sources
    produce a recommendation, with explicit denominators.

Outputs: outputs/design01/{blind_design_results.csv, blind_design_summary.json}
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.interpolate import PchipInterpolator

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
sys.path.insert(0, str(ROOT / "scripts/design01"))
from mix_utils import rules  # noqa: E402

OUT = ROOT / "outputs/design01"
TEST = OUT / "independent_mixture_testset.csv"
CRAFT = OUT / "testset_endpoint_craft_predictions.json"
M0 = OUT / "testset_endpoint_m0_predictions.json"
TRAIN = OUT / "craft_training_1393.json"


def main():
    t = pd.read_csv(TEST)
    t["group"] = t.doi + "|" + t.pair + "|" + t["T"].astype(str)
    craft = json.loads(CRAFT.read_text(encoding="utf-8")) if CRAFT.exists() else {}
    m0 = json.loads(M0.read_text(encoding="utf-8"))
    # CRAFT training membership (InChIKey) for A/B annotation
    from rdkit import Chem
    from rdkit.Chem import inchi
    tr = json.loads(TRAIN.read_text(encoding="utf-8"))
    tr_ik = set()
    for h, sm in tr.items():
        m = Chem.MolFromSmiles(sm)
        if m:
            tr_ik.add(inchi.MolToInchiKey(m))

    rows = []
    for g, sub in t.groupby("group"):
        sub = sub.sort_values("x1")
        if sub.stratum.iloc[0] != "aprotic":
            continue
        span = sub.epsilon_meas.max() - sub.epsilon_meas.min()
        interior = sub[(sub.x1 > 0.05) & (sub.x1 < 0.95)]
        if span < 3 or len(interior) < 5:
            continue
        e1 = float(sub.eps1.iloc[0]); e2 = float(sub.eps2.iloc[0])
        vm1 = float(sub.mw1.iloc[0] / sub.rho1.iloc[0]); vm2 = float(sub.mw2.iloc[0] / sub.rho2.iloc[0])
        interp = PchipInterpolator(sub.x1.to_numpy(), sub.epsilon_meas.to_numpy(), extrapolate=True)
        for xstar in (0.3, 0.5, 0.7):
            i = int(np.argmin(np.abs(interior.x1.to_numpy() - xstar)))
            r = interior.iloc[i]
            center = float(r.epsilon_meas)
            for tier in (0.5, 1.0, 2.0):
                half = max(tier, 0.05 * center)
                xg = np.linspace(0.10, 0.90, 801)
                phig = xg * vm1 / (xg * vm1 + (1 - xg) * vm2)
                for src, (a1, a2) in [("S1", (e1, e2)),
                                      ("M0", (m0.get(r.ik1), m0.get(r.ik2))),
                                      ("CRAFT", (craft.get(r.ik1, {}).get("epsilon_craft"),
                                                 craft.get(r.ik2, {}).get("epsilon_craft")))]:
                    if a1 is None or a2 is None or a1 <= 1 or a2 <= 1:
                        continue
                    rr = rules(xg, phig, float(a1), float(a2))
                    for rule in ("mole_linear", "lichtenecker", "looyenga"):
                        arr = rr[rule]
                        j = int(np.argmin(np.abs(arr - center)))
                        xrec = float(xg[j])
                        et = float(interp(xrec))
                        rows.append({"group": g, "doi": r.doi, "pair": r.pair,
                                     "n1": r.n1, "n2": r.n2, "T": float(r["T"]),
                                     "x_star": float(r.x1), "half_width_tier": tier,
                                     "eps_target": center, "half_width": half,
                                     "endpoint_source": src, "rule": rule,
                                     "craft_class_endpoints": "A_overlap" if (r.ik1 in tr_ik and r.ik2 in tr_ik) else "mixed_or_B",
                                     "x_rec": xrec, "eps_pred": float(arr[j]),
                                     "eps_true_at_xrec": et,
                                     "hit": abs(et - center) <= half,
                                     "abs_dev": abs(et - center),
                                     "abs_err_pred": abs(float(arr[j]) - et)})
    res = pd.DataFrame(rows)
    res.to_csv(OUT / "blind_design_results.csv", index=False)

    def agg(sub):
        return {"n": int(len(sub)), "hit_rate": float(sub.hit.mean()),
                "mean_abs_dev": float(sub.abs_dev.mean()),
                "mean_abs_err": float(sub.abs_err_pred.mean())}

    summary = {"schema": "design01.blind_design/v1.1",
               "n_rows": int(len(res)),
               "n_groups": int(res.group.nunique()),
               "n_pairs": int(res.pair.nunique()),
               "n_tasks": int(res.groupby(["group", "x_star", "half_width_tier"]).ngroups),
               "craft_class_endpoints": res.craft_class_endpoints.value_counts().to_dict(),
               "by_source_rule": {}, "common_all_three": {}}
    for (s, r), g in res.groupby(["endpoint_source", "rule"]):
        summary["by_source_rule"][f"{s}:{r}"] = agg(g)
    # common subset: tasks where S1, M0, CRAFT all produced a recommendation for the same rule
    for rule in ("looyenga", "lichtenecker", "mole_linear"):
        sub = res[res.rule == rule]
        key = ["group", "x_star", "half_width_tier"]
        piv = sub.pivot_table(index=key, columns="endpoint_source", values="hit", aggfunc="first")
        c = piv.dropna()
        summary["common_all_three"][rule] = {
            "n_common_tasks": int(len(c)),
            "S1_hit": float(c["S1"].mean()), "M0_hit": float(c["M0"].mean()),
            "CRAFT_hit": float(c["CRAFT"].mean())}
    (OUT / "blind_design_summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False),
                                                 encoding="utf-8")
    print(json.dumps({k: v for k, v in summary.items() if k != "by_source_rule"}, indent=1))
    for k, v in summary["by_source_rule"].items():
        print(f"{k:26s} n={v['n']:5d} hit={v['hit_rate']:.3f} dev={v['mean_abs_dev']:.2f} err={v['mean_abs_err']:.2f}")


if __name__ == "__main__":
    main()
