#!/usr/bin/env python
"""Post-hoc external validation on extracted new source Barthel 2000 PC+DME (DOI 10.1021/je000098x)."""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts/design07"))
import core as C  # noqa: E402

OUT = ROOT / "outputs/design07/new_sources"; OUT.mkdir(parents=True, exist_ok=True)
LAMS = C.LAMS; FRACS = C.FRACS; TOLS = C.TOLS
M_PC, M_DME = 102.09, 90.12
IK_PC, IK_DME = "RUOJZAUFBMNUDX-UHFFFAOYSA-N", "XTHFKEDIFFGKHM-UHFFFAOYSA-N"
PAIR = "|".join(sorted([IK_PC, IK_DME]))


def build_curves():
    raw = pd.read_csv(OUT / "barthel2000_table1.csv")
    eps = raw[raw.property == "relative_permittivity"]
    dens = raw[raw.property == "density"]
    curves = []
    for T, g in eps.groupby("T_K"):
        g = g.sort_values("x_PC")
        x = g.x_PC.to_numpy(float); e = g.value.to_numpy(float)
        # require both pure endpoints and at least 4 interior points
        if not (np.isclose(x[0], 0.0) and np.isclose(x[-1], 1.0)):
            continue
        xin = x[(x > 0) & (x < 1)]; ein = e[(x > 0) & (x < 1)]
        if len(xin) < 4:
            continue
        dg = dens[dens.T_K == T].set_index("x_PC").value
        if not (0.0 in dg.index and 1.0 in dg.index):
            continue
        V_PC = M_PC * 1000.0 / float(dg.loc[1.0])  # cm3/mol
        V_DME = M_DME * 1000.0 / float(dg.loc[0.0])
        curves.append({"curve_id": f"NEW|je000098x|PC+DME|T={T}", "doi": "10.1021/je000098x",
                       "pair_key": PAIR, "ik_a": IK_PC, "ik_b": IK_DME, "T": float(T),
                       "stratum": "aprotic", "family_str": "carbonate;ether",
                       "split_origin": "new_posthoc_extracted", "eps_a": float(e[-1]), "eps_b": float(e[0]),
                       "V_a": V_PC, "V_b": V_DME, "eps_PC": float(e[-1]), "eps_DME": float(e[0]),
                       "x": list(map(float, x)), "eps": list(map(float, e))})
    return curves


def main():
    curves = build_curves()
    rows = []
    fwd = []
    cont_rows = []
    for cr in curves:
        x = np.array(cr["x"]); eps = np.array(cr["eps"])
        interior = [(xx, ee) for xx, ee in zip(x, eps) if 0 < xx < 1]
        xi = np.array([z[0] for z in interior]); ei = np.array([z[1] for z in interior])
        ea, eb, Va, Vb = cr["eps_a"], cr["eps_b"], cr["V_a"], cr["V_b"]
        # b=1 and b=2 calibration nearest to 0.5 then 0.25
        cal_order = []
        avail = list(range(len(xi)))
        for target in [0.5, 0.25]:
            j = min(avail, key=lambda i: (abs(xi[i] - target), xi[i]))
            cal_order.append(j); avail.remove(j)
        for b in [1, 2]:
            cal_idx = cal_order[:b]
            cand = [i for i in range(len(xi)) if i not in cal_idx]
            xc = xi[cand]; ec = ei[cand]
            for lam in LAMS:
                pred, valid, _ = C.transform_predict("boxcox", lam, xc, Va, Vb, ea, eb,
                                                      xi[cal_idx], ei[cal_idx])
                for frac in FRACS:
                    target = eb + frac * (ea - eb)
                    pv = np.where(valid, pred, np.nan)
                    if np.isfinite(pv).any():
                        j = int(np.nanargmin(np.abs(pv - target)))
                        xstar = float(xc[j]); margin = float(abs(pv[j] - target)); truth = float(ec[j])
                        hit_truth = abs(truth - target)
                    else:
                        xstar = np.nan; margin = np.inf; truth = np.nan; hit_truth = np.inf
                    for tol in TOLS:
                        accepted = bool(np.isfinite(xstar) and margin <= tol)
                        truth_hit = bool(hit_truth <= tol)
                        rows.append({"curve_id": cr["curve_id"], "doi": cr["doi"], "pair": cr["pair_key"],
                                     "T": cr["T"], "family": cr["family_str"], "split_origin": cr["split_origin"],
                                     "budget": b, "frac": frac, "tol": tol, "lambda": lam,
                                     "x_star": xstar, "margin": margin, "true_eps": truth,
                                     "target": target, "accepted": accepted, "truth_hit": truth_hit,
                                     "hit": bool(accepted and truth_hit),
                                     "oracle": bool(np.any(np.abs(ec - target) <= tol)),
                                     "wrong_abstention": bool((not accepted) and np.any(np.abs(ec - target) <= tol)),
                                     "valid_inverse": bool(np.isfinite(xstar)), "n_cal": b,
                                     "grid_size": len(xc)})
        # supplementary continuous PCHIP external inverse (held-out measured points, no extrapolation)
        from scipy.interpolate import PchipInterpolator
        cal_idx1 = cal_order[:1]
        hold = [i for i in range(len(xi)) if i not in cal_idx1]
        xs_p = np.array([0.0] + [xi[i] for i in hold] + [1.0])
        ys_p = np.array([eb] + [ei[i] for i in hold] + [ea])
        order = np.argsort(xs_p); xs_p = xs_p[order]; ys_p = ys_p[order]
        pchip = PchipInterpolator(xs_p, ys_p)
        xg = np.round(np.arange(0.05, 0.9501, 0.005), 4)
        xg = xg[(xg >= xs_p.min()) & (xg <= xs_p.max())]
        eg = pchip(xg)
        for lam in LAMS:
            pred, valid, _ = C.transform_predict("boxcox", lam, xg, Va, Vb, ea, eb,
                                                  xi[cal_idx1], ei[cal_idx1])
            for frac in FRACS:
                target = eb + frac * (ea - eb)
                pv = np.where(valid, pred, np.nan)
                if np.isfinite(pv).any():
                    j = int(np.nanargmin(np.abs(pv - target)))
                    xstar = float(xg[j]); margin = float(abs(pv[j] - target))
                    truth = float(eg[j])
                else:
                    xstar = np.nan; margin = np.inf; truth = np.nan
                for tol in TOLS:
                    accepted = bool(np.isfinite(xstar) and margin <= tol)
                    truth_hit = bool(np.isfinite(truth) and abs(truth - target) <= tol)
                    cont_rows.append({"curve_id": cr["curve_id"], "doi": cr["doi"], "pair": cr["pair_key"],
                                      "T": cr["T"], "family": cr["family_str"], "split_origin": cr["split_origin"],
                                      "budget": 1, "frac": frac, "tol": tol, "lambda": lam,
                                      "x_star": xstar, "margin": margin, "true_eps": truth,
                                      "target": target, "accepted": accepted, "truth_hit": truth_hit,
                                      "hit": bool(accepted and truth_hit),
                                      "oracle": bool(np.any(np.abs(eg - target) <= tol)),
                                      "wrong_abstention": bool((not accepted) and np.any(np.abs(eg - target) <= tol)),
                                      "valid_inverse": bool(np.isfinite(xstar)), "n_cal": 1,
                                      "grid_size": len(xg), "grid": "pchip_continuous"})
        # forward evaluation on interior points, b=1 nearest midpoint excluding target
        for j in range(len(xi)):
            avail = [i for i in range(len(xi)) if i != j]
            cal = min(avail, key=lambda i: (abs(xi[i] - 0.5), xi[i]))
            for lam in LAMS:
                pred, valid, _ = C.transform_predict("boxcox", lam, np.array([xi[j]]), Va, Vb, ea, eb,
                                                      [xi[cal]], [ei[cal]])
                fwd.append({"curve_id": cr["curve_id"], "doi": cr["doi"], "T": cr["T"],
                            "lambda": lam, "x": xi[j], "true_eps": ei[j],
                            "pred_eps": float(pred[0]) if len(pred) else np.nan,
                            "valid": bool(valid[0]) if len(valid) else False})
    rows = pd.DataFrame(rows); fwd = pd.DataFrame(fwd); cont = pd.DataFrame(cont_rows)
    rows.to_csv(OUT / "external_inverse_rows.csv", index=False)
    fwd.to_csv(OUT / "external_forward_rows.csv", index=False)
    cont.to_csv(OUT / "external_inverse_pchip_rows.csv", index=False)
    # summary b=1 tol=1 primary
    summ = []
    for lam, g in rows[(rows.budget == 1) & (rows.tol == 1.0)].groupby("lambda"):
        acc = g[g.accepted]
        summ.append({"lambda": lam, "n_tasks": len(g), "n_curves": g.curve_id.nunique(),
                     "all_success": float(g.hit.mean()), "acceptance": float(g.accepted.mean()),
                     "accepted_hit": float(acc.hit.mean()) if len(acc) else np.nan,
                     "oracle": float(g.oracle.mean()), "wrong_abstention": float(g.wrong_abstention.mean()),
                     "invalid_rate": float((~g.valid_inverse).mean())})
    summ = pd.DataFrame(summ).sort_values("lambda")
    summ.to_csv(OUT / "external_summary_b1.csv", index=False)
    # forward RMSE per lambda (curve-equal mean of per-curve RMSE, fallback fref for invalid)
    frows = []
    for lam, g in fwd.groupby("lambda"):
        g = g.copy()
        fref = []
        for r in g.itertuples(index=False):
            cr = [c for c in curves if c["curve_id"] == r.curve_id][0]
            fref.append(C.fref(np.array([r.x]), cr["V_a"], cr["V_b"], cr["eps_a"], cr["eps_b"])[0])
        g["fallback"] = fref
        g["used"] = np.where(np.isfinite(g.pred_eps), g.pred_eps, g.fallback)
        g["err2"] = (g.used - g.true_eps) ** 2
        rm = g.groupby("curve_id").err2.mean().pow(0.5).mean()
        frows.append({"lambda": lam, "forward_curve_equal_rmse": float(rm),
                      "mae": float((g.used - g.true_eps).abs().mean()),
                      "invalid_rate": float((~g.valid).mean())})
    fwd_sum = pd.DataFrame(frows).sort_values("lambda")
    fwd_sum.to_csv(OUT / "external_forward_summary.csv", index=False)
    # continuous PCHIP summary b=1 tol=1
    csum = []
    for lam, g in cont[(cont.budget == 1) & (cont.tol == 1.0)].groupby("lambda"):
        acc = g[g.accepted]
        csum.append({"lambda": lam, "n_tasks": len(g), "all_success": float(g.hit.mean()),
                     "acceptance": float(g.accepted.mean()),
                     "accepted_hit": float(acc.hit.mean()) if len(acc) else np.nan,
                     "oracle": float(g.oracle.mean()),
                     "wrong_abstention": float(g.wrong_abstention.mean()),
                     "invalid_rate": float((~g.valid_inverse).mean())})
    csum = pd.DataFrame(csum).sort_values("lambda")
    csum.to_csv(OUT / "external_summary_pchip_b1.csv", index=False)
    # save extracted curves
    pd.DataFrame([{k: v for k, v in cr.items() if k not in ("x", "eps")} for cr in curves]).to_csv(OUT / "barthel2000_curves.csv", index=False)
    prim = summ[np.isclose(summ["lambda"], 1.0)].iloc[0].to_dict()
    lam23 = summ[np.isclose(summ["lambda"], 2/3)].iloc[0].to_dict()
    out = {"schema": "design07.external_new_source/v1", "source": "Barthel et al. 2000, J. Chem. Eng. Data 45, 1007-1011, DOI 10.1021/je000098x",
           "role": "post-hoc external source extracted after D07 preregistration; user-authorized; NOT used in fitting/selection; NOT pre-registered blind (D7-G9 remains NOT_TESTED)",
           "n_curves": len(curves), "temperatures_K": [c["T"] for c in curves],
           "n_tasks_b1_tol1": int(prim["n_tasks"]), "n_clusters_curves": len(curves),
           "primary_recommended_lambda1_M09": prim, "lambda_2_3": lam23,
           "all_lambdas_b1": summ.to_dict("records"),
           "measured_grid_reachability_note": "measured-grid oracle is 0/18 for all lambda because the 4-interior-point composition grid after excluding the b=1 midpoint calibration leaves 3 candidates whose eps are >1 from targets at f=0.25/0.50/0.75; primary measured-grid inverse external is NOT_EVALUABLE_BY_REACHABILITY (not a model failure/success claim).",
           "continuous_pchip_b1": csum.to_dict("records"),
           "continuous_pchip_note": "post-hoc supplementary independent continuous PCHIP grid through pure endpoints + 3 held-out measured points (calibration excluded), dense x in [0.05,0.95], no extrapolation; interpolation uncertainty; low power (6 curves/18 tasks).",
           "forward_lambda1": fwd_sum[np.isclose(fwd_sum["lambda"], 1.0)].iloc[0].to_dict(),
           "forward_lambda2_3": fwd_sum[np.isclose(fwd_sum["lambda"], 2/3)].iloc[0].to_dict(),
           "forward_all": fwd_sum.to_dict("records"),
           "note": "n=6 curves/18 tasks at b=1 primary; descriptive only, low power; b=2 rows also saved; dynamic measured grid (pure endpoints excluded from candidate x*, x* in [0.05,0.95]); common rule margin<=1; no tuning"}
    (OUT / "external_summary.json").write_text(json.dumps(out, indent=2, ensure_ascii=False), encoding="utf-8")
    print("curves", len(curves), "primary", {k: prim[k] for k in ["lambda", "all_success", "acceptance", "accepted_hit", "oracle"]})
    print("lambda23", {k: lam23[k] for k in ["all_success", "acceptance", "accepted_hit", "oracle"]})
    print(summ.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
