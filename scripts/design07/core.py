#!/usr/bin/env python
"""DESIGN-07 core: T1 Box-Cox representations, inverse replay, selection, hypotheses, strategies.

Primary task: neutral binary, pure endpoints, b=1 nearest-midpoint measurement, epsilon
tolerance 1.0 (0.5 secondary), target eps_B + f*(eps_A-eps_B), dynamic measured grid and
common unmeasured grid; abstention counts as failure; common decision rule (margin<=tol).
D01-D06 data are retrospective only; no new untouched DOI; no prospective experiment.
"""
from __future__ import annotations

import gzip
import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts/design06_1"))
import weights as W  # noqa: E402
D6 = ROOT / "outputs/design06"
OUT = ROOT / "outputs/design07"
for sub in ["data", "folds", "predictions", "metrics", "decision", "blind", "figures"]:
    (OUT / sub).mkdir(parents=True, exist_ok=True)
DOC = ROOT / "docs/design07"; DOC.mkdir(parents=True, exist_ok=True)
SEED = 20261218
LAMS = [-2.0, -1.0, -0.5, -1/3, 0.0, 1/3, 0.5, 2/3, 1.0, 2.0]
LAM_IDS = [f"R{11+i:02d}" for i in range(10)]
LAM_ID = dict(zip(LAMS, LAM_IDS))
FRACS = [0.25, 0.5, 0.75]
TOLS = [1.0, 0.5]
SIGMA_COMMON = 0.55  # common uncalibrated scale for reporting only; decision uses margin<=tol


def sha(p, content=False):
    b = Path(p).read_bytes()
    if content and str(p).endswith(".gz"):
        b = gzip.decompress(b)
    return hashlib.sha256(b).hexdigest()


def load():
    curves = pd.read_csv(D6 / "data/curves.csv")
    pts = pd.read_csv(D6 / "data/points.csv.gz")
    folds = pd.read_csv(D6 / "folds/main_folds.csv")
    curves = curves.merge(folds[["curve_id", "fold", "component"]], on="curve_id", how="left")
    return curves, pts, folds


def phi(x, Va, Vb):
    x = np.asarray(x, float)
    return x * Va / (x * Va + (1 - x) * Vb)


def fref(x, Va, Vb, ea, eb):
    p = phi(x, Va, Vb)
    return p * ea + (1 - p) * eb


# ---------------- transforms T1 ----------------
def g_lambda(y, lam):
    y = np.asarray(y, float)
    if lam == 0:
        return np.log(y)
    if abs(lam) < 1e-12:
        return np.log(y)
    return np.expm1(lam * np.log(y)) / lam


def inv_g_lambda(z, lam):
    z = np.asarray(z, float)
    if lam == 0 or abs(lam) < 1e-12:
        return np.exp(z)
    arg = 1.0 + lam * z
    out = np.full_like(z, np.nan, dtype=float)
    valid = arg > 0
    out[valid] = np.exp(np.log1p(lam * z[valid]) / lam)
    out[~valid] = np.nan
    return out


def cm_g(y):
    return (np.asarray(y, float) - 1) / (np.asarray(y, float) + 2)


def cm_inv(z):
    z = np.asarray(z, float)
    return (1 + 2 * z) / (1 - z)


def kf_g(y, einf=2.0):
    y = np.asarray(y, float)
    return (y - einf) * (2 * y + einf) / (9 * y)


def kf_inv(K, einf=2.0):
    K = np.asarray(K, float)
    b = einf + 9 * K
    out = (b + np.sqrt(b * b + 8 * einf * einf)) / 4
    return out


def transform_predict(kind, lam, x, Va, Vb, ea, eb, cal_x, cal_e, einf=2.0):
    """Predict epsilon at x for a representation with calibration points; returns pred, valid, domain info."""
    x = np.asarray(x, float)
    p = phi(x, Va, Vb)
    cx = np.asarray(cal_x, float); ce = np.asarray(cal_e, float)
    if kind == "boxcox":
        gb = g_lambda(eb, lam); ga = g_lambda(ea, lam)
        base_x = (1 - p) * gb + p * ga
        if len(cx) == 0:
            z = base_x
        else:
            pc = phi(cx, Va, Vb)
            base_c = (1 - pc) * gb + pc * ga
            denom = cx * (1 - cx)
            A0 = float(np.sum(denom * (g_lambda(ce, lam) - base_c)) / max(np.sum(denom * denom), 1e-15))
            z = base_x + x * (1 - x) * A0
        pred = inv_g_lambda(z, lam)
        return pred, np.isfinite(pred), {"domain": f"1+lam*z>0" if lam != 0 else "exp(z)"}
    if kind == "CM":
        base = (1 - p) * cm_g(eb) + p * cm_g(ea)
        if len(cx) == 0:
            z = base
        else:
            pc = phi(cx, Va, Vb); bc = (1 - pc) * cm_g(eb) + pc * cm_g(ea)
            den = cx * (1 - cx); A0 = float(np.sum(den * (cm_g(ce) - bc)) / max(np.sum(den * den), 1e-15))
            z = base + x * (1 - x) * A0
        pred = cm_inv(z)
        return pred, np.isfinite(pred) & (pred > 0), {"domain": "CM C!=1"}
    if kind == "KF":
        base = (1 - p) * kf_g(eb, einf) + p * kf_g(ea, einf)
        if len(cx) == 0:
            z = base
        else:
            pc = phi(cx, Va, Vb); bc = (1 - pc) * kf_g(eb, einf) + pc * kf_g(ea, einf)
            den = cx * (1 - cx); A0 = float(np.sum(den * (kf_g(ce, einf) - bc)) / max(np.sum(den * den), 1e-15))
            z = base + x * (1 - x) * A0
        pred = kf_inv(z, einf)
        return pred, np.isfinite(pred), {"domain": "KF simple root", "eps_inf": einf}
    if kind == "sqrt":
        base = (1 - p) * np.sqrt(eb) + p * np.sqrt(ea)
        if len(cx) == 0:
            z = base
        else:
            pc = phi(cx, Va, Vb); bc = (1 - pc) * np.sqrt(eb) + pc * np.sqrt(ea)
            den = cx * (1 - cx); A0 = float(np.sum(den * (np.sqrt(ce) - bc)) / max(np.sum(den * den), 1e-15))
            z = base + x * (1 - x) * A0
        pred = z * z
        return pred, np.isfinite(pred) & (z >= 0), {"domain": "sqrt inverse z>=0"}
    if kind == "volume_linear":
        return fref(x, Va, Vb, ea, eb), np.ones_like(x, dtype=bool), {"domain": "linear"}
    if kind == "mole_linear":
        return x * ea + (1 - x) * eb, np.ones_like(x, dtype=bool), {"domain": "linear"}
    if kind == "lichtenecker":
        return np.exp(p * np.log(ea) + (1 - p) * np.log(eb)), np.ones_like(x, dtype=bool), {"domain": "log"}
    if kind == "looyenga":
        return (p * ea ** (1/3) + (1 - p) * eb ** (1/3)) ** 3, np.ones_like(x, dtype=bool), {"domain": "looyenga"}
    if kind == "molar":
        CA = cm_g(ea); CB = cm_g(eb); VA = Va; VB = Vb
        Vm_x = x * VA + (1 - x) * VB
        baseP = p * CA * VA + (1 - p) * CB * VB
        if len(cx) == 0:
            P = baseP
        else:
            pc = phi(cx, VA, VB); Vmc = cx * VA + (1 - cx) * VB
            basec = pc * CA * VA + (1 - pc) * CB * VB
            den = cx * (1 - cx)
            A0 = float(np.sum(den * (cm_g(ce) * Vmc - basec)) / max(np.sum(den * den), 1e-15))
            P = baseP + x * (1 - x) * A0
        C = P / Vm_x
        pred = cm_inv(C)
        return pred, np.isfinite(pred) & (pred > 0), {"domain": "molar polarization"}
    raise KeyError(kind)


def design_cal(x_int, b):
    avail = list(range(len(x_int))); out = []
    for target in [0.5, 0.25, 0.75][:b]:
        if not avail:
            break
        j = min(avail, key=lambda i: (abs(x_int[i] - target), x_int[i]))
        out.append(j); avail.remove(j)
    return out


# ---------------- inverse replay for a transform ----------------
def replay_transform(curves, pts, kind="boxcox", lam=1.0, budgets=(0, 1, 2, 3), fracs=FRACS, tols=TOLS, grids=("dynamic", "common")):
    cp = pts[pts.interior == 1]
    rows = []
    for cr in curves.itertuples(index=False):
        cid = cr.curve_id
        g = cp[cp.curve_id == cid].sort_values("x")
        x_int = g.x.to_numpy(float); e_int = g.eps_meas.to_numpy(float)
        if len(x_int) < 4:
            continue
        ea, eb, Va, Vb = float(cr.eps_a), float(cr.eps_b), float(cr.V_a), float(cr.V_b)
        cal3 = design_cal(x_int, 3)
        for b in budgets:
            cal_idx = design_cal(x_int, b)
            cal_x = [x_int[i] for i in cal_idx]; cal_e = [e_int[i] for i in cal_idx]
            for grid in grids:
                if grid == "dynamic":
                    cand_idx = [i for i in range(len(x_int)) if i not in cal_idx]
                else:
                    cand_idx = [i for i in range(len(x_int)) if i not in cal3]
                if len(cand_idx) == 0:
                    continue
                xc = x_int[cand_idx]; ec = e_int[cand_idx]
                pred, valid, dinfo = transform_predict(kind, lam, xc, Va, Vb, ea, eb, cal_x, cal_e)
                for frac in fracs:
                    target = eb + frac * (ea - eb)
                    pv = np.where(valid, pred, np.nan)
                    if not np.isfinite(pv).any():
                        xstar = np.nan; pvbest = np.nan; margin = np.inf; truth = np.nan; truth_hit = False
                    else:
                        j = int(np.nanargmin(np.abs(pv - target)))
                        xstar = float(xc[j]); pvbest = float(pred[j]); margin = abs(pvbest - target)
                        truth = float(ec[j]); truth_hit = bool(abs(truth - target) <= tols[0]) if False else None
                    for tol in tols:
                        if not np.isfinite(xstar):
                            accepted = False; hit = False; truth_hit = False; reason = "INVALID_INVERSE"
                        else:
                            accepted = bool(margin <= tol)
                            truth_hit = bool(abs(truth - target) <= tol)
                            hit = bool(accepted and truth_hit)
                            reason = "" if accepted else "TARGET_UNREACHABLE"
                        oracle = bool(np.any(np.abs(ec - target) <= tol))
                        rows.append({"curve_id": cid, "fold": int(cr.fold), "doi": cr.doi,
                                     "pair": cr.pair_key, "T": float(cr.T), "stratum": cr.stratum,
                                     "family_str": getattr(cr, "family_str", ""), "split_origin": cr.split_origin,
                                     "kind": kind, "lam": float(lam), "budget": int(b), "grid": grid,
                                     "frac": frac, "tol": tol, "x_star": xstar, "pred_eps": pvbest,
                                     "target": target, "true_eps": truth, "margin": margin,
                                     "accepted": accepted, "hit": hit, "truth_hit": truth_hit,
                                     "oracle": oracle, "wrong_abstention": bool((not accepted) and oracle),
                                     "abstain_reason": reason, "valid_inverse": bool(np.isfinite(pvbest)),
                                     "grid_size": len(xc), "n_cal": b, "cost": float(b)})
    return pd.DataFrame(rows)


def forward_transform(curves, pts, kind="boxcox", lam=1.0, budgets=(1,)):
    """Forward prediction at every raw interior target point for b=1 (cal nearest midpoint excluding target)."""
    cp = pts[pts.interior == 1]
    rows = []
    for cr in curves.itertuples(index=False):
        cid = cr.curve_id
        g = cp[cp.curve_id == cid].sort_values("x")
        x_int = g.x.to_numpy(float); e_int = g.eps_meas.to_numpy(float)
        if len(x_int) < 4:
            continue
        ea, eb, Va, Vb = float(cr.eps_a), float(cr.eps_b), float(cr.V_a), float(cr.V_b)
        for j in range(len(x_int)):
            # b=1 calibration nearest unused to 0.5 excluding target
            avail = [i for i in range(len(x_int)) if i != j]
            cal = [min(avail, key=lambda i: (abs(x_int[i] - 0.5), x_int[i]))]
            pred, valid, _ = transform_predict(kind, lam, np.array([x_int[j]]), Va, Vb, ea, eb,
                                                [x_int[cal[0]]], [e_int[cal[0]]])
            rows.append({"curve_id": cid, "fold": int(cr.fold), "doi": cr.doi, "pair": cr.pair_key,
                         "T": float(cr.T), "stratum": cr.stratum, "split_origin": cr.split_origin,
                         "task_id": f"{cid}|x={x_int[j]:.6f}", "x": float(x_int[j]),
                         "true_eps": float(e_int[j]), "lam": float(lam), "kind": kind,
                         "pred_eps": float(pred[0]) if len(pred) else np.nan,
                         "valid_inverse": bool(valid[0]) if len(valid) else False,
                         "cost": 1.0, "n_cal": 1})
    return pd.DataFrame(rows)


def hier_rmse(df, predcol="pred_eps"):
    d = df.copy()
    d["pred_used"] = np.where(np.isfinite(d[predcol]), d[predcol], d["fallback_eps"] if "fallback_eps" in d else np.nan)
    d = d[np.isfinite(d["pred_used"])].copy()
    d["err2"] = (d.pred_used - d.true_eps) ** 2
    w = W.weights_correct(d.rename(columns={"pair_key": "pair"}) if "pair_key" in d.columns else d)
    return float(np.sqrt(np.sum(w * d.err2) / np.sum(w))), int(len(df) - len(d))


def inverse_summary(df, tol=1.0, budget=1, grid="dynamic"):
    g = df[(df.tol == tol) & (df.budget == budget) & (df.grid == grid)]
    if not len(g):
        return {}
    acc = g[g.accepted]
    return {"n_tasks": int(len(g)), "n_curves": int(g.curve_id.nunique()),
            "acceptance": float(g.accepted.mean()),
            "accepted_hit": float(acc.hit.mean()) if len(acc) else np.nan,
            "all_success": float(g.hit.mean()),
            "oracle_upper_bound": float(g.oracle.mean()),
            "wrong_abstention": float(g.wrong_abstention.mean()),
            "not_evaluable": int((~g.valid_inverse).sum()),
            "invalid_inverse_rate": float((~g.valid_inverse).mean()),
            "mean_cost": float(g.cost.mean()),
            "cost_per_hit": float(g.cost.sum() / max(g.hit.sum(), 1))}


def component_bootstrap_diff(df_a, df_b, key_cols=("curve_id", "frac", "tol", "budget", "grid"), nboot=10000, seed=SEED):
    """Paired difference in task success (a-b); component cluster bootstrap shared draws."""
    a = df_a[["curve_id", "fold", "frac", "tol", "budget", "grid", "hit"]].copy()
    b = df_b[["curve_id", "fold", "frac", "tol", "budget", "grid", "hit"]].copy()
    m = a.merge(b, on=list(key_cols) + ["fold"], suffixes=("_a", "_b"), validate="one_to_one")
    m["d"] = m.hit_a.astype(float) - m.hit_b.astype(float)
    folds = pd.read_csv(D6 / "folds/main_folds.csv").set_index("curve_id")
    m = m.merge(folds[["component"]], left_on="curve_id", right_index=True, how="left")
    g = m.groupby("component")[["d"]].sum().reset_index()
    comps = g.component.to_numpy(); vals = g.d.to_numpy(float)
    n_tasks = len(m)
    rng = np.random.default_rng(seed); draws = rng.integers(0, len(g), size=(nboot, len(g)))
    diff = vals[draws].sum(axis=1) / n_tasks
    point = float(m.d.mean())
    return {"point_diff": point, "ci95": [float(np.quantile(diff, 0.025)), float(np.quantile(diff, 0.975))],
            "nboot": nboot, "n_clusters": int(len(g)), "n_tasks": n_tasks,
            "tail_diff_le_0": float(np.mean(diff <= 0))}


if __name__ == "__main__":
    curves, pts, folds = load()
    print(len(curves), len(pts), curves.fold.value_counts().to_dict())
