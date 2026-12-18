#!/usr/bin/env python
"""DESIGN-04E: minimum experimental information, reliable intervals, hit probabilities.

This script is deterministic (seed 20261217, per-task SHA-256 derived RNG seeds).
It consumes ONLY frozen DESIGN-01 input curves/tasks and the DESIGN-04 common
canonical frames.  The independent test curves are used for final evaluation only:
no acquisition-policy choice, conformal calibration or tuning uses test labels.

Main pieces
-----------
1. Acquisition-policy benchmark on the 1,737 frozen test base tasks (budgets 0-3).
   Policies: P0 none, P1 fixed equal grid, P2 nested midpoint, P5 target-anchored,
   P6 D-optimal, P7 Bayesian RK information gain, P8 adaptive rule committee,
   P9 expected design loss, P10 expected hit probability.
   Strict target isolation: no acquisition policy may measure at x* (within 0.02),
   use the measured target value at x*, or use the target curve value at x*.
   Pure endpoints are the measured S1 endpoints.  Mixture measurements are
   noise-free PCHIP values of the measured curve (explicit assumption).
2. Property prediction intervals (split conformal) calibrated on dev curves/tasks
   and evaluated on independent test curves/tasks: global, stratum Mondrian,
   HBD-family Mondrian, normalized by committee spread, normalized+stratum and
   DOI-cluster max conformal.  Point-level and recommended-x targets are kept
   separate.  Coverage is reported per stratum and per DOI cluster.
3. Design hit probability and composition uncertainty (separate from property
   intervals).  Hit probabilities come from a dev-calibrated Gaussian posterior
   predictive model (RK coefficient uncertainty + residual scale/bias per stratum
   per budget).  Composition intervals come from posterior MC inversion.
4. Minimum-information table and a markdown report.

Outputs (all under outputs/design04/acquisition/ except the report):
  policy_benchmark.csv
  policy_summary.csv
  conformal_coverage.csv
  conformal_group_loo.csv        (dev-only group-held-out feasibility)
  hit_probability_calibration.csv
  calibration_summary.json
  task_uncertainty.csv           (per-task composition/property/hit probability)
  minimum_information_table.csv
  docs/design04/UNCERTAINTY_CALIBRATION_REPORT.md
"""

from __future__ import annotations

import hashlib
import json
import math
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.interpolate import PchipInterpolator
from scipy.special import ndtr
from scipy.stats import spearmanr
from sklearn.metrics import roc_auc_score

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
COMMON = ROOT / "outputs/design04/common"
DESIGN01 = ROOT / "outputs/design01"
OUT = ROOT / "outputs/design04/acquisition"
DOC = ROOT / "docs/design04"

SEED = 20261217
POLICY_RULE = "looyenga"
BUDGETS = (0, 1, 2, 3)
N_BOOT = 2000
N_BOOT_HIT = 1000
NOMINALS = (0.80, 0.90, 0.95)
HALF_WIDTH_TIERS = (0.5, 1.0, 2.0)
EXCL = 0.02                             # target x* exclusion half-width
POINT_EXCL = 0.02
POINT_CAL_POINTS = np.array([0.25, 0.50, 0.75])
MIN_STRATUM_CAL = 10
MIN_FAMILY_CAL = 20
MC_ACQ_DRAWS = 64                       # P9/P10 future-measurement MC draws
MC_COMP_DRAWS = 128                     # composition uncertainty MC draws
BIN_EDGES = np.linspace(0.0, 1.0, 11)
RULES = ("mole_linear", "vol_linear", "lichtenecker", "looyenga", "cm", "jouyban")

XG = np.round(np.linspace(0.10, 0.90, 801), 6)      # design/evaluation grid
XCOMP = XG[::5]                                     # 161-point inversion grid
FGRID = None                                        # set in main
ACQ_GRID = np.round(np.arange(0.10, 0.9001, 0.01), 4)
P1_IDEALS = {1: [0.50], 2: [0.25, 0.75], 3: [0.25, 0.50, 0.75]}
P2_IDEALS = {1: [0.50], 2: [0.50, 0.30], 3: [0.30, 0.50, 0.70]}
POLICY_BUDGETS = {
    "P0_none": (0, 1, 2, 3),
    "P1_fixed_equal": (0, 1, 2, 3),
    "P2_midpoint": (1, 2, 3),
    "P5_target": (1, 2, 3),
    "P6_dopt": (1, 2, 3),
    "P7_info_gain": (1, 2, 3),
    "P8_committee": (1, 2, 3),
    "P9_expected_loss": (1, 2, 3),
    "P10_expected_hit": (1, 2, 3),
}


# ---------------------------------------------------------------------------
# small utilities
# ---------------------------------------------------------------------------
def stable_int(*parts) -> int:
    h = hashlib.sha256("|".join(map(str, parts)).encode("utf-8")).hexdigest()
    return int(h[:12], 16)


def phi_from_x(x, vm_a, vm_b):
    x = np.asarray(x, float)
    return x * vm_a / (x * vm_a + (1.0 - x) * vm_b)


def rk_basis(x):
    x = np.asarray(x, float)
    z = 2.0 * x - 1.0
    return np.column_stack([x * (1.0 - x), x * (1.0 - x) * z, x * (1.0 - x) * z ** 2])


def looyenga(x, e1, e2, vm_a, vm_b):
    x = np.asarray(x, float)
    phi = phi_from_x(x, vm_a, vm_b)
    return (phi * e1 ** (1.0 / 3.0) + (1.0 - phi) * e2 ** (1.0 / 3.0)) ** 3


def rule_predictions(x, e1, e2, vm_a, vm_b):
    x = np.asarray(x, float)
    phi = phi_from_x(x, vm_a, vm_b)
    cm = phi * (e1 - 1.0) / (e1 + 2.0) + (1.0 - phi) * (e2 - 1.0) / (e2 + 2.0)
    return {
        "mole_linear": x * e1 + (1.0 - x) * e2,
        "vol_linear": phi * e1 + (1.0 - phi) * e2,
        "lichtenecker": np.exp(phi * np.log(e1) + (1.0 - phi) * np.log(e2)),
        "looyenga": (phi * e1 ** (1.0 / 3.0) + (1.0 - phi) * e2 ** (1.0 / 3.0)) ** 3,
        "cm": (1.0 + 2.0 * cm) / (1.0 - cm),
        "jouyban": np.exp(x * np.log(e1) + (1.0 - x) * np.log(e2)),
    }


def rule_spread(x, e1, e2, vm_a, vm_b):
    p = rule_predictions(x, e1, e2, vm_a, vm_b)
    return np.std(np.stack([p[r] for r in RULES], axis=0), axis=0)


def fit_rk_ls(xs, y, e1, e2, vm_a, vm_b, n_coef):
    xs = np.asarray(xs, float)
    y = np.asarray(y, float)
    if n_coef <= 0 or len(xs) == 0:
        return np.array([], float)
    base = looyenga(xs, e1, e2, vm_a, vm_b)
    F = rk_basis(xs)[:, :n_coef]
    coef, *_ = np.linalg.lstsq(F, y - base, rcond=None)
    return coef


def predict_with_coef(xg, coef, e1, e2, vm_a, vm_b):
    pred = looyenga(xg, e1, e2, vm_a, vm_b)
    if len(coef):
        pred = pred + rk_basis(xg)[:, : len(coef)] @ coef
    return pred


def allowed_candidates(xstar):
    return ACQ_GRID[np.abs(ACQ_GRID - xstar) > EXCL + 1e-9]


def snap_design(ideals, allowed, b):
    chosen = []
    for q in ideals:
        if len(chosen) >= b:
            break
        pool = [x for x in allowed if all(abs(x - c) > 1e-9 for c in chosen)]
        if not pool:
            break
        pool = np.asarray(pool, float)
        chosen.append(float(pool[int(np.argmin(np.abs(pool - q)))]))
    if len(chosen) < b:
        for x in allowed:
            if all(abs(x - c) > 1e-9 for c in chosen):
                chosen.append(float(x))
            if len(chosen) == b:
                break
    return sorted(chosen)


def first_available(target_x, allowed, chosen):
    pool = np.asarray([x for x in allowed if all(abs(x - c) > 1e-9 for c in chosen)], float)
    if len(pool) == 0:
        return None
    return float(pool[int(np.argmin(np.abs(pool - target_x)))])


# ---------------------------------------------------------------------------
# data
# ---------------------------------------------------------------------------
def curve_frames():
    dev = pd.read_csv(COMMON / "dev_mixture.csv")
    test = pd.read_csv(COMMON / "test_mixture.csv")
    dev["cg"] = dev.doi.astype(str) + "|" + dev.pair_key.astype(str) + "|" + dev["T"].astype(str)
    test["cg"] = test.doi.astype(str) + "|" + test.pair_key.astype(str) + "|" + test["T"].astype(str)
    return dev, test


def group_meta(df):
    gm = (
        df.groupby("cg")
        .agg(
            doi=("doi", "first"),
            pair_key=("pair_key", "first"),
            stratum=("stratum", "first"),
            eps_a=("eps_a", "first"),
            eps_b=("eps_b", "first"),
            vm_a=("V_m_a_cm3_mol", "first"),
            vm_b=("V_m_b_cm3_mol", "first"),
            hbd_a=("hbd_a", "first"),
            hbd_b=("hbd_b", "first"),
            T=("T", "first"),
            xmin=("x_a", "min"),
            xmax=("x_a", "max"),
        )
        .reset_index()
    )
    return gm


def make_interp(df):
    interp = {}
    for g, s in df.groupby("cg"):
        s = s.sort_values("x_a")
        s = s.groupby("x_a", as_index=False).agg(epsilon_meas=("epsilon_meas", "mean"))
        if len(s) >= 3:
            interp[g] = PchipInterpolator(s.x_a.to_numpy(float), s.epsilon_meas.to_numpy(float),
                                          extrapolate=True)
    return interp


def load_tasks(dev, test, gm_dev, gm_test):
    # ---- test tasks: canonical (ik_a < ik_b) orientation ----
    t = pd.read_csv(DESIGN01 / "inverse_design_tasks.csv")
    t = t[t.budget_measurements == 0].copy()
    t["ik_a"] = np.where(t.ik1 <= t.ik2, t.ik1, t.ik2)
    t["ik_b"] = np.where(t.ik1 <= t.ik2, t.ik2, t.ik1)
    t["pair_key"] = t.ik_a + "|" + t.ik_b
    t["cg"] = t.doi.astype(str) + "|" + t.pair_key + "|" + t.T_K.astype(str)
    t["x_star_a"] = np.where(t.ik1 <= t.ik2, t.x_star, 1.0 - t.x_star)
    t = t.drop(columns=["stratum", "group", "pair", "doi"]).rename(columns={"pair_key": "pair_key_old"})
    t = t.drop(columns=["pair_key_old"])
    t = t.merge(
        gm_test[["cg", "doi", "pair_key", "stratum", "eps_a", "eps_b", "vm_a", "vm_b",
                 "hbd_a", "hbd_b", "T"]],
        on="cg", how="left",
    )
    assert len(t) == 1737, len(t)
    assert t.task_id.nunique() == len(t)
    assert t[["eps_a", "eps_b", "vm_a", "vm_b", "stratum", "doi"]].notna().all().all()

    # ---- dev tasks: already canonical; add molar volumes for phi ---- #
    d = pd.read_csv(COMMON / "dev_tasks_base.csv")
    d = d.rename(columns={"group": "cg", "x_star": "x_star_a"})
    d["pair_key"] = d["pair"]
    d = d.merge(gm_dev[["cg", "vm_a", "vm_b"]], on="cg", how="left")
    assert len(d) == 1341, len(d)
    assert d.task_id.nunique() == len(d)
    assert d[["vm_a", "vm_b"]].notna().all().all()
    return t, d


def estimate_priors(dev, interp):
    """Dev-only Gaussian prior covariance and residual scale for RK orders 1-3."""
    coefs = {d: [] for d in (1, 2, 3)}
    rmses = {d: [] for d in (1, 2, 3)}
    for cg, s in dev.groupby("cg"):
        if cg not in interp:
            continue
        s = s.sort_values("x_a")
        x = s.x_a.to_numpy(float)
        y = s.epsilon_meas.to_numpy(float)
        e1 = float(s.eps_a.iloc[0]); e2 = float(s.eps_b.iloc[0])
        va = float(s.V_m_a_cm3_mol.iloc[0]); vb = float(s.V_m_b_cm3_mol.iloc[0])
        base = looyenga(x, e1, e2, va, vb)
        F = rk_basis(x)
        for d in (1, 2, 3):
            A = F[:, :d]
            coef = np.linalg.lstsq(A, y - base, rcond=None)[0]
            coefs[d].append(coef)
            rmses[d].append(float(np.sqrt(np.mean((y - base - A @ coef) ** 2))))
    priors = {}
    for d in (1, 2, 3):
        C = np.asarray(coefs[d], float)
        cov = np.array([[np.var(C[:, 0], ddof=1)]]) if d == 1 else np.cov(C.T)
        cov = cov + 1e-8 * np.eye(d)
        priors[d] = {
            "mean": np.zeros(d),
            "cov": cov,
            "sigma": float(np.sqrt(np.mean(np.square(rmses[d])))),
            "n_curves": int(len(C)),
        }
    return priors


# ---------------------------------------------------------------------------
# acquisition policies
# ---------------------------------------------------------------------------
def acquire_points(policy, b, ctx, curve, priors, allowed):
    if policy == "P0_none":
        return []
    if policy == "P1_fixed_equal":
        if b == 0:
            return []
        return snap_design(P1_IDEALS[b], allowed, b)
    if policy == "P2_midpoint":
        return snap_design(P2_IDEALS[b], allowed, b)

    target = ctx["target"]; half = ctx["half"]
    e1 = ctx["e1"]; e2 = ctx["e2"]; va = ctx["va"]; vb = ctx["vb"]
    chosen = []

    if policy == "P5_target":
        for _ in range(b):
            if chosen:
                ys = np.array([float(curve(x)) for x in chosen])
                coef = fit_rk_ls(chosen, ys, e1, e2, va, vb, min(len(chosen), 3))
            else:
                coef = np.array([])
            pred = predict_with_coef(XG, coef, e1, e2, va, vb)
            xq = float(XG[int(np.argmin(np.abs(pred - target)))])
            xch = first_available(xq, allowed, chosen)
            if xch is None:
                break
            chosen.append(xch)
        return sorted(chosen)

    if policy == "P6_dopt":
        d = min(b, 3)
        for _ in range(b):
            best_score = -np.inf
            best_x = None
            for cand in allowed:
                if any(abs(cand - c) < 1e-9 for c in chosen):
                    continue
                xs = np.asarray(chosen + [float(cand)], float)
                F = rk_basis(xs)[:, :d]
                A = F.T @ F + 1e-6 * np.eye(d)
                sign, logdet = np.linalg.slogdet(A)
                score = logdet if sign > 0 else -np.inf
                if score > best_score:
                    best_score = score
                    best_x = float(cand)
            if best_x is None:
                break
            chosen.append(best_x)
        return sorted(chosen)

    if policy == "P7_info_gain":
        d = min(b, 3)
        pr = priors[d]
        sigma2 = pr["sigma"] ** 2
        P = np.linalg.inv(pr["cov"])
        m = np.zeros(d)
        for _ in range(b):
            Sigma = np.linalg.inv(P)
            best_gain = -np.inf
            best_x = None
            for cand in allowed:
                if any(abs(cand - c) < 1e-9 for c in chosen):
                    continue
                f = rk_basis([cand])[0, :d]
                gain = 0.5 * math.log(1.0 + float(f @ Sigma @ f) / sigma2)
                if gain > best_gain:
                    best_gain = gain
                    best_x = float(cand)
            if best_x is None:
                break
            chosen.append(best_x)
            f = rk_basis([best_x])[0, :d]
            y = float(curve(best_x))
            base = float(looyenga(best_x, e1, e2, va, vb))
            delta = y - (base + float(f @ m))
            P_new = P + np.outer(f, f) / sigma2
            Sigma_new = np.linalg.inv(P_new)
            m = m + Sigma_new @ f * delta / sigma2
            P = P_new
        return sorted(chosen)

    if policy == "P8_committee":
        Xall = np.asarray(allowed, float)
        for _ in range(b):
            ncoef = min(len(chosen), 3)
            xs = np.asarray(chosen, float)
            pred_all = rule_predictions(Xall, e1, e2, va, vb)
            if ncoef > 0:
                F = rk_basis(xs)[:, :ncoef]
                y_xs = np.array([float(curve(x)) for x in xs])
                pred_xs = rule_predictions(xs, e1, e2, va, vb)
            stack = []
            for r in RULES:
                pr = pred_all[r]
                if ncoef > 0:
                    coef = np.linalg.lstsq(F, y_xs - pred_xs[r], rcond=None)[0]
                    pr = pr + rk_basis(Xall)[:, :ncoef] @ coef
                stack.append(pr)
            spread = np.std(np.stack(stack, axis=0), axis=0)
            best_val = -np.inf
            best_x = None
            for i, cand in enumerate(Xall):
                if any(abs(cand - c) < 1e-9 for c in chosen):
                    continue
                if spread[i] > best_val:
                    best_val = float(spread[i])
                    best_x = float(cand)
            if best_x is None:
                break
            chosen.append(best_x)
        return sorted(chosen)

    if policy in ("P9_expected_loss", "P10_expected_hit"):
        d = min(b, 3)
        pr = priors[d]
        sigma = pr["sigma"]
        sigma2 = sigma ** 2
        P = np.linalg.inv(pr["cov"])
        m = np.zeros(d)
        for step in range(b):
            if chosen:
                ys = np.array([float(curve(x)) for x in chosen])
                coef = fit_rk_ls(chosen, ys, e1, e2, va, vb, min(len(chosen), 3))
            else:
                coef = np.array([])
            pred = predict_with_coef(XG, coef, e1, e2, va, vb)
            xrec = float(XG[int(np.argmin(np.abs(pred - target)))])
            f_e = rk_basis([xrec])[0, :d]
            base_e = float(looyenga(xrec, e1, e2, va, vb))
            cands = np.asarray([x for x in allowed if all(abs(x - c) > 1e-9 for c in chosen)], float)
            C = rk_basis(cands)[:, :d]
            P_new = P[None, :, :] + np.einsum("ni,nj->nij", C, C) / sigma2
            Sigma_new = np.linalg.inv(P_new)
            g = np.einsum("i,nij,j->n", f_e, Sigma_new, f_e)
            Sigma_cur = np.linalg.inv(P)
            L = np.linalg.cholesky(Sigma_cur + 1e-12 * np.eye(d))
            rng = np.random.default_rng(stable_int(SEED, ctx["task_id"], b, step, policy))
            z = rng.standard_normal((MC_ACQ_DRAWS, d))
            theta_delta = z @ L.T
            eps = rng.standard_normal(MC_ACQ_DRAWS) * sigma
            delta = C @ theta_delta.T + eps[None, :]
            mu = base_e + float(f_e @ m) + g[:, None] * delta / sigma2
            var = sigma2 + g
            sd = np.sqrt(var)[:, None]
            dvec = mu - target
            if policy == "P9_expected_loss":
                loss = sd * np.sqrt(2.0 / np.pi) * np.exp(-0.5 * (dvec / sd) ** 2) + dvec * (2.0 * ndtr(dvec / sd) - 1.0)
                score = loss.mean(axis=1)
                j = int(np.argmin(score))
            else:
                ph = ndtr((half - dvec) / sd) - ndtr((-half - dvec) / sd)
                score = ph.mean(axis=1)
                j = int(np.argmax(score))
            xch = float(cands[j])
            chosen.append(xch)
            f = rk_basis([xch])[0, :d]
            y = float(curve(xch))
            base_ch = float(looyenga(xch, e1, e2, va, vb))
            delta_actual = y - (base_ch + float(f @ m))
            P_new_ch = P + np.outer(f, f) / sigma2
            Sigma_ch = np.linalg.inv(P_new_ch)
            m = m + Sigma_ch @ f * delta_actual / sigma2
            P = P_new_ch
        return sorted(chosen)

    raise ValueError(policy)


# ---------------------------------------------------------------------------
# task evaluation
# ---------------------------------------------------------------------------
def ctx_from_rec(rec):
    return {
        "task_id": str(rec["task_id"]),
        "cg": str(rec["cg"]),
        "doi": str(rec["doi"]),
        "pair_key": str(rec["pair_key"]),
        "stratum": str(rec["stratum"]),
        "xstar": float(rec["x_star_a"]),
        "target": float(rec["eps_target_center"]),
        "half": float(rec["half_width"]),
        "tier": float(rec["half_width_tier"]),
        "e1": float(rec["eps_a"]),
        "e2": float(rec["eps_b"]),
        "va": float(rec["vm_a"]),
        "vb": float(rec["vm_b"]),
        "hbd_a": rec.get("hbd_a", np.nan),
        "hbd_b": rec.get("hbd_b", np.nan),
    }


def evaluate_design(ctx, xs, curve, base_grid):
    xs = sorted([float(x) for x in xs])
    if xs:
        ys = np.array([float(curve(x)) for x in xs])
        coef = fit_rk_ls(xs, ys, ctx["e1"], ctx["e2"], ctx["va"], ctx["vb"], min(len(xs), 3))
    else:
        coef = np.array([])
    pred = base_grid + (rk_basis(XG)[:, : len(coef)] @ coef if len(coef) else 0.0)
    j = int(np.argmin(np.abs(pred - ctx["target"])))
    xrec = float(XG[j])
    true = float(curve(xrec))
    abs_dev = abs(true - ctx["target"])
    unreach = bool(ctx["target"] < pred.min() - 1e-9 or ctx["target"] > pred.max() + 1e-9)
    boundary = bool(xrec <= XG[0] + 1e-9 or xrec >= XG[-1] - 1e-9)
    return {
        "x_rec": xrec,
        "eps_pred_x_rec": float(pred[j]),
        "eps_meas_x_rec": true,
        "abs_dev": float(abs_dev),
        "hit": bool(abs_dev <= ctx["half"]),
        "unreachable": unreach,
        "boundary": boundary,
        "n_acq": len(xs),
        "x_acq": ";".join(f"{x:.3f}" for x in xs),
        "coef": coef,
        "pred_grid": pred,
    }


# ---------------------------------------------------------------------------
# conformal helpers
# ---------------------------------------------------------------------------
def conformal_q(scores, nominal):
    scores = np.asarray(scores, float)
    n = len(scores)
    if n == 0:
        return float("inf")
    k = int(math.ceil((n + 1) * nominal))
    k = min(max(k, 1), n)
    return float(np.sort(scores)[k - 1])


def fit_conformal_q(C, T, nominal, method):
    """Return per-test-row absolute-residual allowance q_T (interval = pred +- q_T)."""
    q_T = np.empty(len(T), float)
    resid_C = np.abs(C.resid.to_numpy(float))
    q_global = conformal_q(resid_C, nominal)
    if method == "global_split":
        q_T[:] = q_global
    elif method == "stratum_mondrian":
        qmap = {}
        for s, g in C.groupby("stratum"):
            if len(g) >= MIN_STRATUM_CAL:
                qmap[s] = conformal_q(np.abs(g.resid.to_numpy(float)), nominal)
        for i, s in enumerate(T.stratum.astype(str)):
            q_T[i] = qmap.get(s, q_global)
    elif method == "family_mondrian":
        qmap_s = {}
        for s, g in C.groupby("stratum"):
            if len(g) >= MIN_STRATUM_CAL:
                qmap_s[s] = conformal_q(np.abs(g.resid.to_numpy(float)), nominal)
        qmap_f = {}
        for f, g in C.groupby("family"):
            if len(g) >= MIN_FAMILY_CAL:
                qmap_f[f] = conformal_q(np.abs(g.resid.to_numpy(float)), nominal)
        for i, (s, f) in enumerate(zip(T.stratum.astype(str), T.family.astype(str))):
            q_T[i] = qmap_f.get(f, qmap_s.get(s, q_global))
    elif method == "normalized_split":
        sc = np.abs(C.resid.to_numpy(float)) / C.scale.to_numpy(float)
        q = conformal_q(sc, nominal)
        q_T[:] = q * T.scale.to_numpy(float)
    elif method == "normalized_stratum":
        qmap = {}
        for s, g in C.groupby("stratum"):
            if len(g) >= MIN_STRATUM_CAL:
                sc = np.abs(g.resid.to_numpy(float)) / g.scale.to_numpy(float)
                qmap[s] = conformal_q(sc, nominal)
        sc_all = np.abs(C.resid.to_numpy(float)) / C.scale.to_numpy(float)
        qg = conformal_q(sc_all, nominal)
        for i, s in enumerate(T.stratum.astype(str)):
            q_T[i] = qmap.get(s, qg) * float(T.scale.iloc[i])
    elif method == "cluster_max":
        stats = C.groupby("doi")["resid"].apply(
            lambda s: float(np.max(np.abs(s.to_numpy(float))))
        ).to_numpy(float)
        q_T[:] = conformal_q(stats, nominal)
    else:
        raise ValueError(method)
    return q_T


def cluster_boot_mean(values, clusters, n_boot=N_BOOT, seed=SEED):
    values = np.asarray(values, float)
    clusters = np.asarray(clusters)
    if len(values) == 0:
        return float("nan"), float("nan"), 0
    t = pd.DataFrame({"c": clusters, "v": values})
    g = t.groupby("c").v.agg(["sum", "count"])
    sums = g["sum"].to_numpy(float)
    counts = g["count"].to_numpy(float)
    G = len(g)
    if G == 0:
        return float("nan"), float("nan"), 0
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, G, size=(n_boot, G))
    boot = sums[idx].sum(axis=1) / counts[idx].sum(axis=1)
    return float(np.quantile(boot, 0.025)), float(np.quantile(boot, 0.975)), int(G)


def per_doi_coverage(covered, clusters):
    t = pd.DataFrame({"c": np.asarray(clusters), "v": np.asarray(covered, float)})
    return t.groupby("c").v.mean()


# ---------------------------------------------------------------------------
# metric helpers
# ---------------------------------------------------------------------------
def ece_bins(p, y, nbins=10):
    edges = np.linspace(0.0, 1.0, nbins + 1)
    rows = []
    p = np.asarray(p, float)
    y = np.asarray(y, float)
    ece = 0.0
    n = len(p)
    for i in range(nbins):
        lo, hi = edges[i], edges[i + 1]
        m = (p >= lo) & ((p < hi) if i < nbins - 1 else (p <= hi))
        nb = int(m.sum())
        if nb > 0:
            mp = float(p[m].mean())
            my = float(y[m].mean())
            ece += nb / n * abs(mp - my)
            rows.append((lo, hi, mp, my, nb, int(y[m].sum())))
        else:
            rows.append((lo, hi, np.nan, np.nan, 0, 0))
    return ece, rows


def logistic_calibration(p, y):
    p = np.clip(np.asarray(p, float), 1e-6, 1.0 - 1e-6)
    y = np.asarray(y, float)
    if len(np.unique(y)) < 2:
        return {"intercept": None, "slope": None, "intercept_ci": [None, None],
                "slope_ci": [None, None], "se": [None, None]}
    x = np.log(p / (1.0 - p))
    X = np.column_stack([np.ones_like(x), x])
    beta = np.zeros(2)
    H = np.eye(2)
    for _ in range(100):
        eta = X @ beta
        mu = 1.0 / (1.0 + np.exp(-eta))
        w = np.clip(mu * (1.0 - mu), 1e-10, None)
        H = X.T @ (X * w[:, None]) + 1e-9 * np.eye(2)
        g = X.T @ (y - mu)
        try:
            step = np.linalg.solve(H, g)
        except np.linalg.LinAlgError:
            break
        beta = beta + step
        if np.max(np.abs(step)) < 1e-8:
            break
    cov = np.linalg.inv(H)
    se = np.sqrt(np.maximum(np.diag(cov), 0.0))
    return {
        "intercept": float(beta[0]),
        "slope": float(beta[1]),
        "intercept_ci": [float(beta[0] - 1.96 * se[0]), float(beta[0] + 1.96 * se[0])],
        "slope_ci": [float(beta[1] - 1.96 * se[1]), float(beta[1] + 1.96 * se[1])],
        "se": [float(se[0]), float(se[1])],
    }


def linear_calibration(p, y):
    p = np.asarray(p, float); y = np.asarray(y, float)
    if len(np.unique(y)) < 2 or np.std(p) < 1e-12:
        return {"intercept": None, "slope": None}
    slope, intercept = np.polyfit(p, y, 1)
    return {"intercept": float(intercept), "slope": float(slope)}


def calibration_metrics(p, y):
    p = np.asarray(p, float); y = np.asarray(y, float)
    ece, _ = ece_bins(p, y)
    auc = float(roc_auc_score(y, p)) if len(np.unique(y)) > 1 else None
    return {
        "n": int(len(y)),
        "n_positive": int(y.sum()),
        "n_negative": int(len(y) - y.sum()),
        "brier": float(np.mean((p - y) ** 2)),
        "ece": float(ece),
        "auc": auc,
        "mean_predicted": float(p.mean()),
        "observed_hit_rate": float(y.mean()),
        "logistic_calibration": logistic_calibration(p, y),
        "linear_calibration": linear_calibration(p, y),
    }


def risk_coverage_curve(p, y, coverages=(0.15, 0.25, 0.50, 0.75, 1.00)):
    p = np.asarray(p, float); y = np.asarray(y, float)
    order = np.argsort(-p, kind="stable")
    out = {}
    for cov in coverages:
        k = max(1, int(round(cov * len(y))))
        out[f"{cov:.2f}"] = {
            "coverage": cov,
            "n_keep": int(k),
            "hit_rate": float(y[order[:k]].mean()),
        }
    return out


def clean_json(o):
    if isinstance(o, dict):
        return {str(k): clean_json(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean_json(v) for v in o]
    if isinstance(o, (np.floating, float)):
        v = float(o)
        if not np.isfinite(v):
            return None
        return v
    if isinstance(o, (np.integer, int)):
        return int(o)
    if isinstance(o, (np.bool_, bool)):
        return bool(o)
    if o is None:
        return None
    return o


def md_table(df):
    cols = list(df.columns)
    lines = ["| " + " | ".join(cols) + " |",
             "| " + " | ".join(["---"] * len(cols)) + " |"]
    for _, row in df.iterrows():
        vals = []
        for c in cols:
            v = row[c]
            if isinstance(v, (float, np.floating)):
                if not np.isfinite(v):
                    vals.append("NA")
                elif abs(v) >= 1000:
                    vals.append(f"{v:.0f}")
                elif abs(v) >= 1:
                    vals.append(f"{v:.3f}")
                else:
                    vals.append(f"{v:.4f}")
            else:
                vals.append(str(v))
        lines.append("| " + " | ".join(vals) + " |")
    return "\n".join(lines)


# ---------------------------------------------------------------------------
# main
# ---------------------------------------------------------------------------
def main():
    global FGRID
    t0 = time.time()
    OUT.mkdir(parents=True, exist_ok=True)
    DOC.mkdir(parents=True, exist_ok=True)

    print("[1/8] loading frozen data ...")
    dev, test = curve_frames()
    gm_dev = group_meta(dev)
    gm_test = group_meta(test)
    interp_dev = make_interp(dev)
    interp_test = make_interp(test)
    test_tasks, dev_tasks = load_tasks(dev, test, gm_dev, gm_test)
    FGRID = rk_basis(XG)
    priors = estimate_priors(dev, interp_dev)
    print("   curves dev/test:", len(interp_dev), len(interp_test),
          "| test tasks:", len(test_tasks), "| dev tasks:", len(dev_tasks))
    for d in (1, 2, 3):
        print(f"   prior d={d}: sigma={priors[d]['sigma']:.4f} "
              f"cov_diag={np.round(np.diag(priors[d]['cov']), 3).tolist()}")

    # ------------------------------------------------------------------
    # 2. acquisition benchmark (test tasks only)
    # ------------------------------------------------------------------
    print("[2/8] acquisition benchmark (test, budgets 0-3) ...")
    bench_rows = []
    test_records = test_tasks.to_dict("records")
    for n_i, rec in enumerate(test_records):
        ctx = ctx_from_rec(rec)
        curve = interp_test[ctx["cg"]]
        base_grid = looyenga(XG, ctx["e1"], ctx["e2"], ctx["va"], ctx["vb"])
        allowed = allowed_candidates(ctx["xstar"])
        for policy, bvals in POLICY_BUDGETS.items():
            for b in bvals:
                xs = acquire_points(policy, b, ctx, curve, priors, allowed)
                res = evaluate_design(ctx, xs, curve, base_grid)
                bench_rows.append({
                    "task_id": ctx["task_id"], "doi": ctx["doi"],
                    "pair_key": ctx["pair_key"], "cg": ctx["cg"],
                    "stratum": ctx["stratum"], "half_width_tier": ctx["tier"],
                    "budget": b, "policy": policy, "x_star_a": ctx["xstar"],
                    "eps_target_center": ctx["target"], "half_width": ctx["half"],
                    "x_rec": res["x_rec"], "eps_pred_x_rec": res["eps_pred_x_rec"],
                    "eps_meas_x_rec": res["eps_meas_x_rec"], "hit": res["hit"],
                    "abs_dev": res["abs_dev"], "unreachable": res["unreachable"],
                    "boundary": res["boundary"], "n_acq": res["n_acq"],
                    "x_acq": res["x_acq"],
                })
        if (n_i + 1) % 300 == 0:
            print(f"   tasks {n_i + 1}/{len(test_records)} elapsed {time.time() - t0:.1f}s")
    bench = pd.DataFrame(bench_rows)
    bench.to_csv(OUT / "policy_benchmark.csv", index=False)
    print("   benchmark rows:", len(bench), "elapsed", round(time.time() - t0, 1))

    # ---- policy summary with DOI-cluster bootstrap ----
    print("[3/8] policy summary + cluster bootstrap ...")
    summary_rows = []
    strata_all = ["ALL", "aprotic", "protic", "water"]
    for b in BUDGETS:
        bdf = bench[bench.budget == b]
        p1 = bdf[bdf.policy == "P1_fixed_equal"][["task_id", "hit"]].rename(columns={"hit": "hit_p1"})
        for policy in sorted(bdf.policy.unique()):
            pdf = bdf[bdf.policy == policy]
            merged = pdf[["task_id", "doi", "stratum", "hit", "abs_dev", "unreachable"]].merge(
                p1, on="task_id", how="left"
            )
            merged["delta"] = merged.hit.astype(float) - merged.hit_p1.astype(float)
            for stratum in strata_all:
                sub = merged if stratum == "ALL" else merged[merged.stratum == stratum]
                if len(sub) == 0:
                    continue
                lo, hi, G = cluster_boot_mean(
                    sub.hit.astype(float), sub.doi,
                    seed=stable_int(SEED, "policy_hit", b, policy, stratum),
                )
                dlo, dhi, _ = cluster_boot_mean(
                    sub.delta, sub.doi, seed=stable_int(SEED, "policy_delta", b, policy, stratum)
                )
                summary_rows.append({
                    "budget": b, "policy": policy, "stratum": stratum,
                    "n": int(len(sub)), "n_dois": G,
                    "hit_rate": float(sub.hit.mean()),
                    "ci_low": lo, "ci_high": hi,
                    "abs_dev": float(sub.abs_dev.mean()),
                    "unreachable_frac": float(sub.unreachable.mean()),
                    "delta_vs_P1": float(sub.delta.mean()),
                    "delta_ci_low": dlo, "delta_ci_high": dhi,
                })
    psum = pd.DataFrame(summary_rows)
    psum.to_csv(OUT / "policy_summary.csv", index=False)
    print(psum[(psum.stratum == "ALL")][
        ["budget", "policy", "n", "hit_rate", "ci_low", "ci_high", "delta_vs_P1", "delta_ci_low", "delta_ci_high"]
    ].to_string(index=False))

    # ------------------------------------------------------------------
    # dev & test P1 recommended-x frames for conformal / calibration
    # ------------------------------------------------------------------
    print("[4/8] P1 recommended-x frames (dev/test) ...")

    def run_p1_frame(tasks_df, interp, label):
        rows = []
        for rec in tasks_df.to_dict("records"):
            ctx = ctx_from_rec(rec)
            curve = interp[ctx["cg"]]
            base_grid = looyenga(XG, ctx["e1"], ctx["e2"], ctx["va"], ctx["vb"])
            for b in BUDGETS:
                xs = acquire_points("P1_fixed_equal", b, ctx, curve, priors, allowed_candidates(ctx["xstar"]))
                res = evaluate_design(ctx, xs, curve, base_grid)
                rows.append({
                    "split": label, "task_id": ctx["task_id"], "doi": ctx["doi"],
                    "pair_key": ctx["pair_key"], "cg": ctx["cg"], "stratum": ctx["stratum"],
                    "half_width_tier": ctx["tier"], "hbd_a": ctx["hbd_a"], "hbd_b": ctx["hbd_b"],
                    "x_star_a": ctx["xstar"], "target": ctx["target"], "half_width": ctx["half"],
                    "budget": b, "x_rec": res["x_rec"],
                    "eps_pred_x_rec": res["eps_pred_x_rec"],
                    "eps_meas_x_rec": res["eps_meas_x_rec"],
                    "resid": res["eps_meas_x_rec"] - res["eps_pred_x_rec"],
                    "abs_dev": res["abs_dev"], "hit": res["hit"],
                    "unreachable": res["unreachable"], "n_acq": res["n_acq"],
                    "x_acq": res["x_acq"],
                })
        return pd.DataFrame(rows)

    # test P1 all 1737 tasks (tiens); dev P1 all 1341 tasks
    test_p1 = run_p1_frame(test_tasks, interp_test, "test")
    dev_p1 = run_p1_frame(dev_tasks, interp_dev, "dev")
    dev_sites = dev_tasks.drop_duplicates(subset=["cg", "x_star_a"])
    dev_p1_sites = dev_p1.drop_duplicates(subset=["cg", "x_star_a", "budget"])
    test_p1_sites = test_p1.drop_duplicates(subset=["cg", "x_star_a", "budget"])
    print("   dev unique sites:", len(dev_sites), "| test unique sites:", len(test_tasks.drop_duplicates(subset=["cg", "x_star_a"])))

    # ------------------------------------------------------------------
    # conformal frames
    # ------------------------------------------------------------------
    print("[5/8] conformal calibration (dev) / evaluation (test) ...")

    def add_family(df):
        df = df.copy()
        df["family"] = (
            pd.to_numeric(df.hbd_a, errors="coerce").fillna(-1).round().astype(int).astype(str)
            + "-"
            + pd.to_numeric(df.hbd_b, errors="coerce").fillna(-1).round().astype(int).astype(str)
        )
        return df

    def build_point_frame(mix, interp, budget):
        rows = []
        for cg, s in mix.groupby("cg"):
            if cg not in interp:
                continue
            s = s.sort_values("x_a")
            x = s.x_a.to_numpy(float)
            y = s.epsilon_meas.to_numpy(float)
            m = (x >= 0.10 - 1e-9) & (x <= 0.90 + 1e-9)
            x = x[m]; y = y[m]
            if len(x) == 0:
                continue
            e1 = float(s.eps_a.iloc[0]); e2 = float(s.eps_b.iloc[0])
            va = float(s.V_m_a_cm3_mol.iloc[0]); vb = float(s.V_m_b_cm3_mol.iloc[0])
            pred = looyenga(x, e1, e2, va, vb)
            if budget > 0:
                xs_cal = POINT_CAL_POINTS[: min(budget, 3)]
                y_cal = np.array([float(interp[cg](q)) for q in xs_cal])
                coef = fit_rk_ls(xs_cal, y_cal, e1, e2, va, vb, len(xs_cal))
                pred = pred + rk_basis(x)[:, : len(coef)] @ coef
                keep = np.ones(len(x), bool)
                for q in xs_cal:
                    keep &= np.abs(x - q) > POINT_EXCL
                x = x[keep]; y = y[keep]; pred = pred[keep]
            if len(x) == 0:
                continue
            scale = rule_spread(x, e1, e2, va, vb) + 0.05
            doi = str(s.doi.iloc[0]); pair_key = str(s.pair_key.iloc[0])
            stratum = str(s.stratum.iloc[0])
            hbd_a = s.hbd_a.iloc[0]; hbd_b = s.hbd_b.iloc[0]
            for i in range(len(x)):
                rows.append({
                    "doi": doi, "pair_key": pair_key, "cg": cg, "stratum": stratum,
                    "hbd_a": hbd_a, "hbd_b": hbd_b, "x": float(x[i]),
                    "y_true": float(y[i]), "y_pred": float(pred[i]),
                    "resid": float(y[i] - pred[i]), "scale": float(scale[i]),
                })
        out = pd.DataFrame(rows)
        return add_family(out) if len(out) else out

    point = {}
    for name, mix, interp in (("dev", dev, interp_dev), ("test", test, interp_test)):
        for b in (0, 3):
            point[(name, b)] = build_point_frame(mix, interp, b)
    print("   point-level rows dev/test b0:",
          len(point[("dev", 0)]), len(point[("test", 0)]),
          "| b3:", len(point[("dev", 3)]), len(point[("test", 3)]))

    def rec_frame(df):
        df = df.copy()
        df["resid"] = df.eps_meas_x_rec - df.eps_pred_x_rec
        # scale at recommended x
        scales = []
        for rec in df.to_dict("records"):
            scales.append(float(rule_spread(np.array([rec["x_rec"]]), rec["eps_a"] if "eps_a" in rec else np.nan,
                                            rec["eps_b"] if "eps_b" in rec else np.nan,
                                            rec["vm_a"] if "vm_a" in rec else np.nan,
                                            rec["vm_b"] if "vm_b" in rec else np.nan)[0]))
        return df

    # recommended-x frames need endpoints; merge from task records
    def build_rec_conformal(tasks_df, p1_df, name):
        out = []
        for b in BUDGETS:
            sub = p1_df[p1_df.budget == b].drop_duplicates(subset=["cg", "x_star_a"]).copy()
            keys = tasks_df[["task_id", "eps_a", "eps_b", "vm_a", "vm_b"]].drop_duplicates("task_id")
            sub = sub.merge(keys, on="task_id", how="left")
            vals = []
            for rec in sub.to_dict("records"):
                vals.append({
                    "split": name, "budget": b, "doi": rec["doi"], "pair_key": rec["pair_key"],
                    "cg": rec["cg"], "stratum": rec["stratum"], "hbd_a": rec["hbd_a"],
                    "hbd_b": rec["hbd_b"], "x_star_a": rec["x_star_a"], "x_rec": rec["x_rec"],
                    "y_pred": rec["eps_pred_x_rec"], "y_true": rec["eps_meas_x_rec"],
                    "resid": rec["eps_meas_x_rec"] - rec["eps_pred_x_rec"],
                    "scale": float(rule_spread(np.array([rec["x_rec"]]), rec["eps_a"], rec["eps_b"],
                                               rec["vm_a"], rec["vm_b"])[0]) + 0.05,
                })
            out.append(add_family(pd.DataFrame(vals)))
        return pd.concat(out, ignore_index=True)

    rec_dev = build_rec_conformal(dev_tasks, dev_p1, "dev")
    rec_test = build_rec_conformal(test_tasks, test_p1, "test")
    print("   recommended-x unique rows dev/test b0:", len(rec_dev[rec_dev.budget == 0]), len(rec_test[rec_test.budget == 0]))

    # conformal coverage table
    methods = ["global_split", "stratum_mondrian", "family_mondrian",
               "normalized_split", "normalized_stratum", "cluster_max"]
    cov_rows = []
    target_specs = [("points", (0, 3), lambda b: (point[("dev", b)], point[("test", b)]))]
    for target in ("points", "recommended_x"):
        if target == "points":
            budgets = (0, 3)
            get_CT = lambda b: (point[("dev", b)], point[("test", b)])
        else:
            budgets = BUDGETS
            get_CT = lambda b: (rec_dev[rec_dev.budget == b].copy(), rec_test[rec_test.budget == b].copy())
        for b in budgets:
            C, T = get_CT(b)
            for nominal in NOMINALS:
                for method in methods:
                    qT = fit_conformal_q(C, T, nominal, method)
                    covered = (np.abs(T.resid.to_numpy(float)) <= qT).astype(float)
                    width = 2.0 * qT
                    T2 = T.copy()
                    T2["covered"] = covered
                    T2["width"] = width
                    for stratum in ["ALL", "aprotic", "protic", "water"]:
                        sub = T2 if stratum == "ALL" else T2[T2.stratum == stratum]
                        if len(sub) == 0:
                            continue
                        y_cov = sub.covered.to_numpy(float)
                        lo, hi, G = cluster_boot_mean(
                            y_cov, sub.doi.to_numpy(),
                            seed=stable_int(SEED, "conformal_cov", target, b, method, stratum, nominal),
                        )
                        doi_cov = per_doi_coverage(y_cov, sub.doi.to_numpy())
                        cov_rows.append({
                            "target": target, "budget": b, "method": method,
                            "stratum": stratum, "nominal": nominal,
                            "empirical_coverage": float(y_cov.mean()),
                            "mean_width": float(sub.width.mean()),
                            "median_width": float(sub.width.median()),
                            "n": int(len(sub)), "n_dois": int(G),
                            "ci_low": lo, "ci_high": hi,
                            "mean_doi_coverage": float(doi_cov.mean()),
                            "min_doi_coverage": float(doi_cov.min()),
                            "frac_dois_ge_nominal": float((doi_cov >= nominal).mean()),
                            "median_abs_y": float(np.median(np.abs(sub.y_true.to_numpy(float)))),
                            "eps_range": float(sub.y_true.max() - sub.y_true.min()),
                            "n_calibration": int(len(C)),
                            "n_calibration_clusters": int(C.doi.nunique()),
                        })
    covdf = pd.DataFrame(cov_rows)
    base = covdf[covdf.method == "global_split"][
        ["target", "budget", "stratum", "nominal", "mean_width"]
    ].rename(columns={"mean_width": "global_mean_width"})
    covdf = covdf.merge(base, on=["target", "budget", "stratum", "nominal"], how="left")
    covdf["width_ratio_vs_global"] = covdf.mean_width / covdf.global_mean_width
    covdf["flag_width_gt_2x_global"] = covdf.width_ratio_vs_global > 2.0
    covdf["flag_trivially_wide"] = covdf.mean_width > 0.5 * covdf.median_abs_y
    covdf["abs_coverage_error"] = (covdf.empirical_coverage - covdf.nominal).abs()
    covdf["coverage_within_0p10"] = covdf.abs_coverage_error <= 0.10
    covdf["width_increase_le_20pct"] = covdf.width_ratio_vs_global <= 1.20
    covdf.to_csv(OUT / "conformal_coverage.csv", index=False)
    print("   conformal rows:", len(covdf))
    show = covdf[(covdf.target == "recommended_x") & (covdf.stratum == "ALL") & (covdf.nominal == 0.90)]
    print(show[["budget", "method", "empirical_coverage", "mean_width", "width_ratio_vs_global"]].to_string(index=False))

    # ---- dev-only group-held-out conformal feasibility ----
    loo_rows = []
    for target, budgets, get_CT in (
        ("points", (0, 3), lambda b: (point[("dev", b)], point[("test", b)])),
        ("recommended_x", BUDGETS, lambda b: (rec_dev[rec_dev.budget == b].copy(), rec_test[rec_test.budget == b].copy())),
    ):
        for b in budgets:
            C, _ = get_CT(b)
            for nominal in NOMINALS:
                for method in ("global_split", "stratum_mondrian"):
                    for unit in ("doi", "pair_key"):
                        covs = []
                        for g in C[unit].unique():
                            cal = C[C[unit] != g]
                            test_g = C[C[unit] == g].copy()
                            if len(cal) == 0:
                                continue
                            q = fit_conformal_q(cal, test_g, nominal, method)
                            covs.append(float((np.abs(test_g.resid.to_numpy(float)) <= q).mean()))
                        if not covs:
                            continue
                        loo_rows.append({
                            "target": target, "budget": b, "method": method,
                            "holdout_unit": unit, "nominal": nominal,
                            "n_groups": int(len(covs)),
                            "n_obs": int(len(C)),
                            "mean_coverage": float(np.mean(covs)),
                            "min_coverage": float(np.min(covs)),
                            "max_coverage": float(np.max(covs)),
                            "frac_groups_ge_nominal": float(np.mean(np.asarray(covs) >= nominal)),
                        })
    pd.DataFrame(loo_rows).to_csv(OUT / "conformal_group_loo.csv", index=False)

    # ------------------------------------------------------------------
    # hit probability + composition uncertainty
    # ------------------------------------------------------------------
    print("[6/8] hit-probability calibration + composition uncertainty ...")

    # dev-calibrated sigma and bias at recommended x, per budget x stratum (unique sites)
    calib = {}
    for b in BUDGETS:
        sub = dev_p1_sites[dev_p1_sites.budget == b]
        sig_g = float(sub.resid.std(ddof=1))
        bias_g = float(sub.resid.mean())
        sig_s = sub.groupby("stratum").resid.std(ddof=1).to_dict()
        bias_s = sub.groupby("stratum").resid.mean().to_dict()
        n_s = sub.groupby("stratum").size().to_dict()
        calib[b] = {
            "sigma_global": sig_g, "bias_global": bias_g,
            "sigma_stratum": {str(k): float(v) for k, v in sig_s.items()},
            "bias_stratum": {str(k): float(v) for k, v in bias_s.items()},
            "n_stratum": {str(k): int(v) for k, v in n_s.items()},
        }
        print(f"   b={b} sigma_global={sig_g:.4f} bias_global={bias_g:.4f} "
              f"sigma_stratum={ {k: round(v,4) for k,v in calib[b]['sigma_stratum'].items()} }")

    def sigma_bias(b, stratum):
        c = calib[b]
        # fall back to global if a dev stratum has too few sites
        if c["n_stratum"].get(stratum, 0) >= 10:
            return c["sigma_stratum"][stratum], c["bias_stratum"][stratum]
        return c["sigma_global"], c["bias_global"]

    # task-level P1 uncertainty rows
    unc_rows = []
    for n_i, rec in enumerate(test_tasks.to_dict("records")):
        ctx = ctx_from_rec(rec)
        curve = interp_test[ctx["cg"]]
        base_grid = looyenga(XG, ctx["e1"], ctx["e2"], ctx["va"], ctx["vb"])
        allowed = allowed_candidates(ctx["xstar"])
        for b in BUDGETS:
            xs = acquire_points("P1_fixed_equal", b, ctx, curve, priors, allowed)
            res = evaluate_design(ctx, xs, curve, base_grid)
            d = min(len(xs), 3)
            if d > 0:
                F = rk_basis(np.asarray(xs))[:, :d]
                coef = res["coef"]
                xr = res["x_rec"]
                f_e = rk_basis([xr])[0, :d]
                lev = float(f_e @ np.linalg.solve(F.T @ F + 1e-8 * np.eye(d), f_e))
            else:
                coef = np.array([]); lev = 0.0
            sig_used, bias_used = sigma_bias(b, ctx["stratum"])
            sig_glob, bias_glob = calib[b]["sigma_global"], calib[b]["bias_global"]
            sd_str = sig_used * math.sqrt(1.0 + lev) if b > 0 else sig_used
            sd_glob = sig_glob * math.sqrt(1.0 + lev) if b > 0 else sig_glob
            mu_str = res["eps_pred_x_rec"] + bias_used
            mu_glob = res["eps_pred_x_rec"] + bias_glob
            tgt = ctx["target"]; h = ctx["half"]
            p_str = float(ndtr((tgt + h - mu_str) / sd_str) - ndtr((tgt - h - mu_str) / sd_str))
            p_glob = float(ndtr((tgt + h - mu_glob) / sd_glob) - ndtr((tgt - h - mu_glob) / sd_glob))
            # property intervals at x_rec (80% and 90%) using the same predictive model
            z80, z90 = 1.2815515655446004, 1.6448536269514722
            prop80_lo, prop80_hi = mu_str - z80 * sd_str, mu_str + z80 * sd_str
            prop90_lo, prop90_hi = mu_str - z90 * sd_str, mu_str + z90 * sd_str
            # composition uncertainty by MC inversion
            xr = res["x_rec"]
            if b == 0:
                pr = priors[3]
                dcomp = 3
                theta_hat = np.zeros(3)
                cov_theta = pr["cov"]
                base_comp = looyenga(XCOMP, ctx["e1"], ctx["e2"], ctx["va"], ctx["vb"])
            else:
                dcomp = min(b, 3)
                theta_hat = res["coef"]
                cov_theta = (sig_used ** 2) * np.linalg.inv(F.T @ F + 1e-8 * np.eye(dcomp))
                base_comp = looyenga(XCOMP, ctx["e1"], ctx["e2"], ctx["va"], ctx["vb"])
            rng = np.random.default_rng(stable_int(SEED, "comp", ctx["task_id"], b))
            Lc = np.linalg.cholesky(cov_theta + 1e-12 * np.eye(dcomp))
            draws = theta_hat[None, :] + rng.standard_normal((MC_COMP_DRAWS, dcomp)) @ Lc.T
            Fcomp = rk_basis(XCOMP)[:, :dcomp]
            pred_draws = base_comp[None, :] + draws @ Fcomp.T
            xdraw = XCOMP[np.argmin(np.abs(pred_draws - tgt), axis=1)]
            feasible = (tgt >= pred_draws.min(axis=1) - 1e-9) & (tgt <= pred_draws.max(axis=1) + 1e-9)
            if feasible.sum() >= 10:
                xf = xdraw[feasible]
                c05, c10, c90, c95 = np.quantile(xf, [0.05, 0.10, 0.90, 0.95])
                comp_lo, comp_hi = float(c05), float(c95)
                comp80_lo, comp80_hi = float(c10), float(c90)
            else:
                comp_lo = comp_hi = comp80_lo = comp80_hi = float("nan")
            unc_rows.append({
                "task_id": ctx["task_id"], "doi": ctx["doi"], "pair_key": ctx["pair_key"],
                "cg": ctx["cg"], "stratum": ctx["stratum"], "half_width_tier": ctx["tier"], "budget": b,
                "x_star_a": ctx["xstar"], "x_rec": xr, "target": tgt, "half_width": h,
                "eps_pred_x_rec": res["eps_pred_x_rec"], "eps_meas_x_rec": res["eps_meas_x_rec"],
                "resid": res["eps_meas_x_rec"] - res["eps_pred_x_rec"],
                "abs_dev": res["abs_dev"], "hit": res["hit"],
                "p_hit": p_str, "p_hit_global": p_glob,
                "sigma_pred": sd_str, "sigma_pred_global": sd_glob,
                "bias": bias_used, "leverage": lev,
                "prop80_lo": prop80_lo, "prop80_hi": prop80_hi,
                "prop80_covers_true": bool(prop80_lo <= res["eps_meas_x_rec"] <= prop80_hi),
                "prop90_lo": prop90_lo, "prop90_hi": prop90_hi,
                "prop90_covers_true": bool(prop90_lo <= res["eps_meas_x_rec"] <= prop90_hi),
                "comp_lo": comp_lo, "comp_hi": comp_hi,
                "comp80_lo": comp80_lo, "comp80_hi": comp80_hi,
                "comp_contains_xstar": bool(comp_lo <= ctx["xstar"] <= comp_hi) if np.isfinite(comp_lo) else False,
                "comp80_contains_xstar": bool(comp80_lo <= ctx["xstar"] <= comp80_hi) if np.isfinite(comp80_lo) else False,
                "comp_width": (comp_hi - comp_lo) if np.isfinite(comp_lo) else float("nan"),
                "comp80_width": (comp80_hi - comp80_lo) if np.isfinite(comp80_lo) else float("nan"),
                "comp_feasible_frac": float(feasible.mean()),
                "comp_n_draws": int(MC_COMP_DRAWS),
            })
        if (n_i + 1) % 300 == 0:
            print(f"   uncertainty tasks {n_i + 1}/{len(test_tasks)} elapsed {time.time() - t0:.1f}s")
    unc = pd.DataFrame(unc_rows)
    unc.to_csv(OUT / "task_uncertainty.csv", index=False)
    print("   uncertainty rows:", len(unc))

    # ---- hit probability calibration ----
    def add_metrics_block(df, pcol, ycol="hit", boot=False, seed_tag=""):
        p = df[pcol].to_numpy(float)
        y = df[ycol].astype(float).to_numpy()
        m = calibration_metrics(p, y)
        if boot:
            bseed = stable_int(SEED, "hit_boot", seed_tag)
            lo_b, hi_b, _ = cluster_boot_mean((p - y) ** 2, df.doi.to_numpy(), n_boot=N_BOOT_HIT, seed=bseed + 1)
            # ECE cluster bootstrap
            rng = np.random.default_rng(bseed + 2)
            dois = df.doi.unique()
            idx_by_doi = {d: np.where(df.doi.to_numpy() == d)[0] for d in dois}
            G = len(dois)
            eces = []
            for _ in range(N_BOOT_HIT):
                pick = rng.integers(0, G, size=G)
                inds = np.concatenate([idx_by_doi[dois[j]] for j in pick])
                e, _ = ece_bins(p[inds], y[inds])
                eces.append(e)
            m["brier_ci95"] = [lo_b, hi_b]
            m["ece_ci95"] = [float(np.quantile(eces, 0.025)), float(np.quantile(eces, 0.975))]
        return m

    # bin-level table for primary (stratum+bias) model
    bin_rows = []
    blocks = [("0", unc[unc.budget == 0]), ("1", unc[unc.budget == 1]),
              ("2", unc[unc.budget == 2]), ("3", unc[unc.budget == 3]),
              ("FROZEN_013", unc[unc.budget.isin([0, 1, 3])]),
              ("ALL", unc)]
    for bname, sub in blocks:
        e, rows = ece_bins(sub.p_hit.to_numpy(float), sub.hit.astype(float).to_numpy())
        for lo, hi, mp, my, nb, npos in rows:
            bin_rows.append({
                "budget": bname, "model": "stratum_sigma_bias",
                "bin_low": lo, "bin_high": hi, "predicted": mp, "observed": my,
                "n": nb, "n_positive": npos,
            })
    pd.DataFrame(bin_rows).to_csv(OUT / "hit_probability_calibration.csv", index=False)

    # metrics blocks
    hit_metrics = {
        "primary_model": "stratum_sigma_bias (dev-calibrated sigma and bias at recommended x, posterior leverage)",
        "comparison_model": "global_sigma_bias (dev-calibrated global sigma/bias)",
        "frozen_budgets_0_1_3": {
            "primary": add_metrics_block(unc[unc.budget.isin([0, 1, 3])], "p_hit",
                                         boot=True, seed_tag="frozen_primary"),
            "global": add_metrics_block(unc[unc.budget.isin([0, 1, 3])], "p_hit_global",
                                        boot=True, seed_tag="frozen_global"),
        },
        "all_budgets_0_3": {
            "primary": add_metrics_block(unc, "p_hit", boot=True, seed_tag="all_primary"),
            "global": add_metrics_block(unc, "p_hit_global", boot=True, seed_tag="all_global"),
        },
        "by_budget": {},
        "by_stratum_frozen": {},
        "risk_coverage": {},
    }
    for b in BUDGETS:
        sub = unc[unc.budget == b]
        hit_metrics["by_budget"][str(b)] = {
            "primary": add_metrics_block(sub, "p_hit"),
            "global": add_metrics_block(sub, "p_hit_global"),
            "risk_coverage_primary": risk_coverage_curve(sub.p_hit, sub.hit),
        }
    for s in ("aprotic", "protic", "water"):
        sub = unc[(unc.budget.isin([0, 1, 3])) & (unc.stratum == s)]
        if len(sub):
            hit_metrics["by_stratum_frozen"][s] = add_metrics_block(sub, "p_hit")
    for b in BUDGETS:
        sub = unc[unc.budget == b]
        hit_metrics["risk_coverage"][str(b)] = risk_coverage_curve(sub.p_hit, sub.hit)
    hit_metrics["risk_coverage"]["FROZEN_013"] = risk_coverage_curve(
        unc[unc.budget.isin([0, 1, 3])].p_hit, unc[unc.budget.isin([0, 1, 3])].hit
    )
    hit_metrics["d3_g3_original_threshold"] = {
        "definition": "selective design: coverage >= 50% and hit >= 90%",
        "historical_setting": "budget 0 (no mixture calibration point; matches historical full-coverage hit 0.557)",
        "budget0_coverage_0.5": hit_metrics["risk_coverage"]["0"]["0.50"],
        "meets_original_threshold_at_budget0": bool(
            hit_metrics["risk_coverage"]["0"]["0.50"]["hit_rate"] >= 0.90
        ),
        "note": "D3-G3 historical FAIL is retained unless this original threshold is met.",
    }

    # composition and property summary
    comp_summary = {}
    for name, lo_col, hi_col, cov_col in (
        ("nominal90", "comp_lo", "comp_hi", "comp_contains_xstar"),
        ("nominal80", "comp80_lo", "comp80_hi", "comp80_contains_xstar"),
    ):
        blocks_c = {}
        for b in BUDGETS:
            sub = unc[unc.budget == b]
            widths = (sub[hi_col] - sub[lo_col]).to_numpy(float)
            blocks_c[str(b)] = {
                "n": int(len(sub)),
                "n_finite": int(np.isfinite(widths).sum()),
                "median_width": float(np.nanmedian(widths)),
                "mean_width": float(np.nanmean(widths)),
                "coverage_of_x_star": float(sub[cov_col].mean()),
                "mean_feasible_frac": float(sub.comp_feasible_frac.mean()),
            }
        blocks_c["ALL"] = {
            "n": int(len(unc)),
            "median_width": float(np.nanmedian((unc[hi_col] - unc[lo_col]).to_numpy(float))),
            "mean_width": float(np.nanmean((unc[hi_col] - unc[lo_col]).to_numpy(float))),
            "coverage_of_x_star": float(unc[cov_col].mean()),
            "mean_feasible_frac": float(unc.comp_feasible_frac.mean()),
        }
        comp_summary[name] = blocks_c

    property_gauss = {}
    for level, cov_col in (("0.80", "prop80_covers_true"), ("0.90", "prop90_covers_true")):
        blocks_p = {}
        for b in BUDGETS:
            sub = unc[unc.budget == b]
            blocks_p[str(b)] = {
                "n": int(len(sub)),
                "coverage": float(sub[cov_col].mean()),
                "mean_width": float((sub[{"0.80": "prop80_hi", "0.90": "prop90_hi"}[level]] -
                                     sub[{"0.80": "prop80_lo", "0.90": "prop90_lo"}[level]]).mean()),
                "mean_doi_coverage": float(per_doi_coverage(sub[cov_col].astype(float).to_numpy(), sub.doi.to_numpy()).mean()),
            }
        property_gauss[level] = blocks_p

    # D4-G1 evidence: Spearman predicted uncertainty vs true |x_rec - x*| and |resid|
    d4g1 = {"by_budget": {}, "note": "WP04E partial evidence only; CRPS improvement vs first-order Gaussian is a WP04B deliverable."}
    for b in BUDGETS:
        # unique sites to avoid counting the three tiers three times
        sub = unc[unc.budget == b].drop_duplicates(subset=["cg", "x_star_a"])
        # derivative of predicted curve at x_rec from eps_pred grid? approximate slope from model predictions at x_rec
        # use finite difference analytically via rule+ls fit: recompute on XG is costly; use stored pred not grid.
        # Recompute the slope with a small helper over rec rows using the same P1 design.
        slopes = []
        for rec in sub.to_dict("records"):
            # locate task record
            tr = test_tasks[test_tasks.task_id == rec["task_id"]].iloc[0]
            ctx = ctx_from_rec(tr.to_dict())
            curve = interp_test[ctx["cg"]]
            xs = acquire_points("P1_fixed_equal", b, ctx, curve, priors, allowed_candidates(ctx["xstar"]))
            if xs:
                ys = np.array([float(curve(x)) for x in xs])
                coef = fit_rk_ls(xs, ys, ctx["e1"], ctx["e2"], ctx["va"], ctx["vb"], min(len(xs), 3))
            else:
                coef = np.array([])
            h = 1e-3
            xr = rec["x_rec"]
            p1 = predict_with_coef(np.array([max(0.10, xr - h)]), coef, ctx["e1"], ctx["e2"], ctx["va"], ctx["vb"])[0]
            p2 = predict_with_coef(np.array([min(0.90, xr + h)]), coef, ctx["e1"], ctx["e2"], ctx["va"], ctx["vb"])[0]
            slopes.append(abs((p2 - p1) / (min(0.90, xr + h) - max(0.10, xr - h))))
        slopes = np.asarray(slopes, float)
        sigma_x = sub.sigma_pred.to_numpy(float) / np.maximum(slopes, 1e-9)
        abs_dx = np.abs(sub.x_rec.to_numpy(float) - sub.x_star_a.to_numpy(float))
        if len(sub) > 2:
            rho_x, p_x = spearmanr(sigma_x, abs_dx)
            rho_e, p_e = spearmanr(sub.sigma_pred.to_numpy(float), np.abs(sub.resid.to_numpy(float)))
        else:
            rho_x = p_x = rho_e = p_e = float("nan")
        d4g1["by_budget"][str(b)] = {
            "n_unique_sites": int(len(sub)),
            "spearman_sigma_x_vs_abs_dx": float(rho_x),
            "spearman_p": float(p_x),
            "spearman_sigma_pred_vs_abs_resid": float(rho_e),
            "spearman_resid_p": float(p_e),
            "prop80_coverage": float(sub.prop80_covers_true.mean()),
            "comp80_coverage_of_x_star": float(sub.comp80_contains_xstar.mean()),
        }

    # ------------------------------------------------------------------
    # minimum information table
    # ------------------------------------------------------------------
    print("[7/8] minimum-information table ...")
    p1_bench = bench[bench.policy == "P1_fixed_equal"].copy()
    min_rows = []
    design_label = {0: "none (S1 endpoints only)", 1: "x~0.5", 2: "x~0.25,0.75",
                    3: "x~0.25,0.5,0.75"}
    for stratum in ["ALL", "aprotic", "protic", "water"]:
        for tier in HALF_WIDTH_TIERS:
            for target_rate in (0.80, 0.90):
                bh = []
                for b in BUDGETS:
                    sub = p1_bench[(p1_bench.budget == b) &
                                   (p1_bench.half_width_tier == tier) &
                                   ((p1_bench.stratum == stratum) if stratum != "ALL" else True)]
                    if len(sub) == 0:
                        bh.append(None)
                        continue
                    lo, hi, G = cluster_boot_mean(
                        sub.hit.astype(float), sub.doi,
                        seed=stable_int(SEED, "mininfo", stratum, tier, target_rate, b),
                    )
                    bh.append({"b": b, "n": int(len(sub)), "n_dois": G,
                               "hit": float(sub.hit.mean()), "lo": lo, "hi": hi})
                chosen = None
                for item in bh:
                    if item is not None and item["hit"] >= target_rate:
                        chosen = item
                        break
                if chosen is None:
                    last = next((x for x in reversed(bh) if x is not None), None)
                    chosen = last
                    reachable = False
                    minb = 4
                else:
                    reachable = True
                    minb = chosen["b"]
                if chosen is None:
                    continue
                row = {
                    "stratum": stratum, "half_width_tier": tier,
                    "target_hit": target_rate, "min_budget": int(minb),
                    "reachable_within_0_3": bool(reachable),
                    "empirical_hit": chosen["hit"], "ci_low": chosen["lo"],
                    "ci_high": chosen["hi"], "n": chosen["n"], "n_dois": chosen["n_dois"],
                    "policy": "P1_fixed_equal",
                    "acquisition_design": design_label.get(minb, design_label[3] + " (not reached <=3)"),
                }
                for b in BUDGETS:
                    item = bh[b]
                    row[f"hit_b{b}"] = item["hit"] if item is not None else float("nan")
                min_rows.append(row)
    mtab = pd.DataFrame(min_rows)
    mtab.to_csv(OUT / "minimum_information_table.csv", index=False)
    print(mtab[["stratum", "half_width_tier", "target_hit", "min_budget", "reachable_within_0_3",
                "empirical_hit", "ci_low", "ci_high"]].to_string(index=False))

    # ------------------------------------------------------------------
    # gates / verdicts
    # ------------------------------------------------------------------
    # H408: any complex policy significantly above P1 at each budget 1/2/3
    complex_policies = ["P6_dopt", "P7_info_gain", "P8_committee", "P9_expected_loss", "P10_expected_hit"]
    h408_by_budget = {}
    h408_all_budgets = True
    for b in (1, 2, 3):
        rows = psum[(psum.budget == b) & (psum.stratum == "ALL") & (psum.policy.isin(complex_policies))]
        best = rows.sort_values("delta_vs_P1", ascending=False).head(1)
        ok = bool(len(best) and best.delta_vs_P1.iloc[0] > 0 and best.delta_ci_low.iloc[0] > 0)
        h408_by_budget[str(b)] = {
            "best_policy": None if best.empty else best.policy.iloc[0],
            "delta_vs_P1": None if best.empty else float(best.delta_vs_P1.iloc[0]),
            "delta_ci_low": None if best.empty else float(best.delta_ci_low.iloc[0]),
            "delta_ci_high": None if best.empty else float(best.delta_ci_high.iloc[0]),
            "significant_positive": ok,
        }
        h408_all_budgets = h408_all_budgets and ok
    h408_supported = bool(h408_all_budgets)

    # H407 interval component: a non-global method must satisfy coverage +-0.10 AND
    # width ratio <=1.20 at ALL THREE nominal levels for a given target/budget.
    # (An isolated passing nominal cell is not sufficient for "reliable intervals".)
    h407_interval_by_target = {}
    for target in ("points", "recommended_x"):
        sub = covdf[(covdf.target == target) & (covdf.stratum == "ALL") & (covdf.method != "global_split")]
        ok_rows = sub[sub.coverage_within_0p10 & sub.width_increase_le_20pct]
        h407_interval_by_target[target] = {
            "n_rows": int(len(sub)),
            "n_isolated_passing_rows": int(len(ok_rows)),
            "isolated_passing_examples": ok_rows[["budget", "method", "nominal", "empirical_coverage",
                                                  "width_ratio_vs_global"]].head(10).to_dict("records"),
        }
    strict_cells = (
        covdf[(covdf.method != "global_split") & (covdf.stratum == "ALL")]
        .groupby(["target", "budget", "method"])
        .agg(n_nominal=("nominal", "nunique"),
             n_coverage_pass=("coverage_within_0p10", "sum"),
             n_width_pass=("width_increase_le_20pct", "sum"))
        .reset_index()
    )
    strict_cells["strict_pass"] = (
        (strict_cells.n_nominal == len(NOMINALS))
        & (strict_cells.n_coverage_pass == len(NOMINALS))
        & (strict_cells.n_width_pass == len(NOMINALS))
    )
    h407_strict = strict_cells[strict_cells.strict_pass]
    h407_interval_supported = bool(len(h407_strict) > 0)
    # H407 requires reliable intervals AND design hit probability ECE <= 0.10.
    frozen_primary = hit_metrics["frozen_budgets_0_1_3"]["primary"]
    h407_hitprob_ok = bool(frozen_primary["ece"] <= 0.10)
    h407_supported = bool(h407_interval_supported and h407_hitprob_ok)

    # D4-G3: Brier<=0.20, ECE<=0.10, slope in [0.7,1.3] or intercept CI contains 0.
    def d4g3_eval(m):
        crit_brier = bool(m["brier"] <= 0.20)
        crit_ece = bool(m["ece"] <= 0.10)
        lg = m.get("logistic_calibration", {})
        slope = lg.get("slope"); ici = lg.get("intercept_ci", [None, None])
        crit_cal = bool((slope is not None and 0.7 <= slope <= 1.3) or
                        (ici[0] is not None and ici[0] <= 0.0 <= ici[1]))
        npass = int(crit_brier) + int(crit_ece) + int(crit_cal)
        return {"brier_le_0.20": crit_brier, "ece_le_0.10": crit_ece,
                "slope_0.7_1.3_or_intercept_ci_has_0": crit_cal,
                "criteria_passed": npass,
                "verdict": "PASS" if npass == 3 else ("PARTIAL" if npass == 2 else "FAIL")}
    d4g3_frozen = d4g3_eval(hit_metrics["frozen_budgets_0_1_3"]["primary"])
    d4g3_all = d4g3_eval(hit_metrics["all_budgets_0_3"]["primary"])
    d4g3_by_budget = {str(b): d4g3_eval(hit_metrics["by_budget"][str(b)]["primary"]) for b in BUDGETS}

    # ------------------------------------------------------------------
    # calibration_summary.json
    # ------------------------------------------------------------------
    summary = {
        "seed": SEED,
        "assumptions": {
            "rule": "Looyenga (volume fraction from molar volumes); RK Redlich-Kister correction",
            "endpoints": "S1 measured pure-component endpoints (no endpoint uncertainty in acquisition)",
            "mixture_measurements": "noise-free PCHIP values of the measured curve",
            "target_isolation": "no acquisition at |x-x*|<=0.02; no use of measured target value/curve",
            "conformal_calibration": "dev curves/tasks only; independent test DOI evaluation",
            "budgets": "0,1,2,3 (4/5 extension not run)",
            "orientation": "canonical ik_a<ik_b frame for both dev and test; test x* converted accordingly",
            "multiplicity": "H408/H407 main criteria pre-registered; other metrics descriptive",
        },
        "data": {
            "test_base_tasks": int(len(test_tasks)),
            "dev_base_tasks": int(len(dev_tasks)),
            "test_dois": int(test.doi.nunique()),
            "dev_dois": int(dev.doi.nunique()),
            "test_pairs": int(test.pair_key.nunique()),
            "dev_pairs": int(dev.pair_key.nunique()),
            "test_points": int(len(test)),
            "dev_points": int(len(dev)),
        },
        "hit_probability": hit_metrics,
        "property_intervals": {
            "conformal": {
                "methods": methods,
                "note": "see conformal_coverage.csv; coverage is cluster-bootstrap CI; flags mark width>2x global and trivial width",
            },
            "gaussian_at_recommended_x": property_gauss,
        },
        "composition_uncertainty": comp_summary,
        "d4_g1_evidence": d4g1,
        "verdicts": {
            "H408_supported": h408_supported,
            "H408_by_budget": h408_by_budget,
            "H407_supported": h407_supported,
            "H407_interval_supported": h407_interval_supported,
            "H407_strict_cells_all_nominals": h407_strict.to_dict("records"),
            "H407_interval_by_target": h407_interval_by_target,
            "H407_hitprob_ece_le_0.10": h407_hitprob_ok,
            "H407_note": "strict interval criterion requires coverage within 0.10 and width ratio <=1.20 at all three nominal levels (0.80/0.90/0.95) for a target/budget; no non-global method passed.",
            "D4_G3_frozen_budgets_0_1_3": d4g3_frozen,
            "D4_G3_all_budgets_0_3": d4g3_all,
            "D4_G3_by_budget": d4g3_by_budget,
            "D3_G3_original_threshold": hit_metrics["d3_g3_original_threshold"],
            "D3_G3_status": "FAIL (retained)" if not hit_metrics["d3_g3_original_threshold"]["meets_original_threshold_at_budget0"] else "original threshold met at budget 0 by this risk model",
            "D4_G1": "partial WP04E evidence only; full gate (including CRPS) belongs to WP04B",
        },
    }
    with open(OUT / "calibration_summary.json", "w", encoding="utf-8") as f:
        json.dump(clean_json(summary), f, indent=2, ensure_ascii=False)
    print("   wrote calibration_summary.json")

    # ------------------------------------------------------------------
    # report
    # ------------------------------------------------------------------
    print("[8/8] writing markdown report ...")
    # compact tables
    t_policy = psum[(psum.stratum == "ALL") &
                    (psum.policy.isin(["P0_none", "P1_fixed_equal", "P2_midpoint", "P5_target"] + complex_policies))][
        ["budget", "policy", "n", "hit_rate", "ci_low", "ci_high",
         "delta_vs_P1", "delta_ci_low", "delta_ci_high", "unreachable_frac"]
    ].copy()
    t_policy_strat = psum[(psum.budget == 3) & (psum.policy.isin(["P1_fixed_equal"] + complex_policies))][
        ["policy", "stratum", "n", "hit_rate", "ci_low", "ci_high", "delta_vs_P1"]
    ].copy()
    t_conf = covdf[(covdf.target == "recommended_x") & (covdf.stratum == "ALL") &
                   (covdf.nominal.isin([0.80, 0.90]))][
        ["budget", "method", "nominal", "empirical_coverage", "ci_low", "ci_high",
         "mean_width", "width_ratio_vs_global", "flag_width_gt_2x_global"]
    ].copy()
    t_conf_pts = covdf[(covdf.target == "points") & (covdf.stratum == "ALL") &
                       (covdf.nominal == 0.90)][
        ["budget", "method", "empirical_coverage", "mean_width", "width_ratio_vs_global"]
    ].copy()
    t_conf_strat = covdf[(covdf.target == "recommended_x") & (covdf.budget == 3) &
                         (covdf.nominal == 0.90) & (covdf.method == "global_split")][
        ["stratum", "empirical_coverage", "mean_width", "mean_doi_coverage", "frac_dois_ge_nominal"]
    ].copy()
    t_hit = pd.DataFrame([
        {"budget": b, **{k: hit_metrics["by_budget"][str(b)]["primary"][k]
                         for k in ("n", "brier", "ece", "auc", "observed_hit_rate", "mean_predicted")}}
        for b in BUDGETS
    ])
    # slope/intercept separate
    t_hit["slope"] = [hit_metrics["by_budget"][str(b)]["primary"]["logistic_calibration"]["slope"] for b in BUDGETS]
    t_hit["intercept"] = [hit_metrics["by_budget"][str(b)]["primary"]["logistic_calibration"]["intercept"] for b in BUDGETS]
    t_min = mtab[["stratum", "half_width_tier", "target_hit", "min_budget",
                  "reachable_within_0_3", "empirical_hit", "ci_low", "ci_high"]].copy()

    report = f"""# UNCERTAINTY CALIBRATION REPORT — DESIGN-04E

Date: 2026-12-17. Script: `scripts/design04/acquisition_conformal.py`. Seed: {SEED}.
This WP owns only `scripts/design04/acquisition_conformal.py`, the files under
`outputs/design04/acquisition/` and this report.  DESIGN-01/02/03 outputs, the
DESIGN-04 common frames and all other DESIGN-04 docs were left untouched.

## 1. Scope, frozen inputs and assumptions

- Test: 1,737 frozen base design tasks (21 DOI / 79 pairs / 193 groups; budgets 0/1/2/3
  evaluated, budget 2 constructed from the same frozen rule because the frozen task file
  contains only 0/1/3).  Curves: 2,788 points / 22 DOI / 83 pairs.
- Dev: 1,341 base tasks (12 task DOIs / 149 groups) and 2,278 curve points / 13 DOI.
  Dev is used for all calibration and prior/hyper-parameter estimation; test labels are
  never used for acquisition-policy selection, conformal calibration or model tuning.
- Canonical orientation `ik_a < ik_b` is used for both dev and test.  Test tasks were
  converted to the canonical frame (`x_star_a = x*` if `ik1 < ik2`, else `1-x*`), which
  leaves the target `epsilon_meas` unchanged.  The test task file's original task_id is
  retained.
- Pure endpoints are the measured S1 endpoints from the curve.  Mixture "measurements"
  are noise-free PCHIP values of the measured curve: **measurement noise and endpoint
  uncertainty are not included** in this WP.  Acquisition points are on a 0.01 grid over
  [0.10, 0.90].  Recommended compositions are on a 0.001 grid over the same interval.
- **Strict target isolation**: every acquisition policy excludes `|x - x*| <= 0.02`;
  the fixed grids are snapped to the nearest allowed grid point when a fixed point would
  hit x*.  No acquisition policy uses the measured target value at x*.  Policies P5/P9/P10
  use the design target `epsilon_target_center` and the current model recommendation, not
  x*.  RK calibration uses only acquired points.  P9/P10 evaluate design loss/hit
  probability at the current model recommendation (the strict-isolation surrogate for x*).
- Fit: Looyenga rule + Redlich-Kister (RK) correction on acquired points with
  `n_coef = min(budget, 3)`; budget 0 uses the uncalibrated Looyenga rule.
- UNREACHABLE means the target is outside the fitted model's achievable range on the
  allowed interval (no root); the target is by construction reachable in the measured
  curve, so `unreachable_frac` is a model-feasibility diagnostic, not a data-level
  impossibility.

## 2. Acquisition policy benchmark (H408)

Policies: P0 none; P1 fixed equal grid (1 pt 0.5; 2 pts 0.25/0.75; 3 pts 0.25/0.5/0.75);
P2 nested midpoint (0.5; 0.5/0.3; 0.3/0.5/0.7); P5 sequential target-anchored;
P6 sequential D-optimal on the RK design; P7 sequential Bayesian expected RK information
gain; P8 adaptive committee disagreement across six classical rules (each RK-calibrated);
P9 expected design loss via MC over the Gaussian posterior; P10 expected hit probability
via MC.  All policies use the same final LS RK fit; only acquisition differs.
DOI-cluster bootstrap: {N_BOOT} resamples.

### Overall results (stratum=ALL)

{md_table(t_policy)}

### Budget-3 stratified results

{md_table(t_policy_strat)}

**H408 verdict: {"SUPPORTED" if h408_supported else "NOT SUPPORTED (negative result retained)"}.**
Per-budget best complex policy vs P1:
{json.dumps(clean_json(h408_by_budget), indent=2)}

P1 is already at a ceiling at budget 2-3 (hit rate 0.975 / 1.000 overall), so a complex
policy cannot improve there; at budget 1 the paired DOI-cluster CI must exclude 0.
CIs crossing 0 are reported as negative evidence, not as a trend.

## 3. Property prediction intervals (split conformal, H407)

Calibration: dev residuals at the same target type and budget.  Methods: global split
(symmetric absolute residual); stratum Mondrian (aprotic/protic/water); HBD-family
Mondrian (`hbd_a-hbd_b`, fallback to stratum/global if dev n<{MIN_FAMILY_CAL}/{MIN_STRATUM_CAL});
normalized split (score |resid|/s(x), s = std of six rule predictions + 0.05); normalized
stratum; DOI-cluster max (one max-residual statistic per dev DOI, finite-sample conformal
order statistic capped at n; with 13 dev DOI the 95% level is conservative/not strictly
guaranteed).  `n` is observation count; `n_dois` is the number of test DOI clusters;
`n_calibration` is the dev calibration size.  Intervals are centered at the model
prediction.  No width is accepted as success merely because coverage is high: flags mark
width > 2x the global-split width and widths > 50% of median |epsilon|.

### Recommended-x property intervals (nominal 0.80 / 0.90)

{md_table(t_conf)}

### Point-level property intervals at a given x (nominal 0.90, budget 0 / 3)

{md_table(t_conf_pts)}

### Per-stratum coverage example (recommended x, budget 3, global split, nominal 0.90)

{md_table(t_conf_strat)}

Full per-stratum coverage, all methods/nominals and cluster-level coverage are in
`conformal_coverage.csv` (`mean_doi_coverage`, `min_doi_coverage`,
`frac_dois_ge_nominal`).  Dev-only leave-one-DOI-out and leave-one-pair-out group
coverage feasibility is in `conformal_group_loo.csv`.

**H407 verdict: {"SUPPORTED" if h407_supported else "NOT SUPPORTED / PARTIAL (honest negative)"}.**
Strict interval criterion (non-global method, all three nominal levels 0.80/0.90/0.95,
coverage within +/-0.10 and width ratio <=1.20 for a given target/budget):
{int(len(h407_strict))} strict cells passed.  Isolated passing rows are not sufficient
and are reported for transparency:
{json.dumps(clean_json(h407_interval_by_target), indent=2)}
Hit-probability ECE (frozen budgets 0/1/3) <= 0.10: {h407_hitprob_ok}; note that the
per-budget budget-0 ECE fails even though the frozen-pooled ECE passes.
The practical bottleneck is dev-to-test shift in rule residual scale (test is harder),
not the conformal score construction; cluster-max intervals become wide and are flagged.
No over-wide interval is counted as success.

## 4. Design hit probability and composition uncertainty (D4-G3, separated from 3)

Hit probability is computed at the fixed model recommendation, not from the property
interval.  Predictive distribution: Gaussian with mean `pred(x_rec) + dev bias` and scale
`sigma_b * sqrt(1 + leverage)` using dev-calibrated residual sigma/bias at each budget
(stratum-specific with global fallback).  Actual hit is `|epsilon_meas(x_rec) - target| <=
half_width` under the same P1 acquisition.  Composition intervals come from MC inversion
of the calibrated predictive model ({MC_COMP_DRAWS} draws; 5-95% and 10-90% intervals);
they are not the same object as property intervals.

### Hit-probability calibration by budget (primary: stratum-specific sigma+bias)

{md_table(t_hit)}

Frozen-budget primary metrics (0/1/3 pooled): {json.dumps(clean_json(hit_metrics["frozen_budgets_0_1_3"]["primary"]), indent=2)}
All-budget (0-3) primary metrics: {json.dumps(clean_json(hit_metrics["all_budgets_0_3"]["primary"]), indent=2)}
Global (non-stratified) comparison, frozen budgets: {json.dumps(clean_json(hit_metrics["frozen_budgets_0_1_3"]["global"]), indent=2)}

Reliability-curve bins are in `hit_probability_calibration.csv` (10 equal-width bins;
predicted = mean predicted probability in bin, observed = empirical hit rate, n = bin count).

### Composition vs property uncertainty (separated)

Composition intervals (MC inversion; coverage of the task solution x*):
{json.dumps(clean_json(comp_summary), indent=2)}

Gaussian property intervals at the recommended x (same predictive model; coverage of
the true measured epsilon at x_rec):
{json.dumps(clean_json(property_gauss), indent=2)}

Per-task composition interval, property interval, hit probability and actual hit are in
`task_uncertainty.csv` (6,948 task-budget rows, P1 acquisition, budgets 0-3).

### D4-G3 and D3-G3

D4-G3 on the frozen budgets (0/1/3), primary model:
{json.dumps(clean_json(d4g3_frozen), indent=2)}
D4-G3 on all budgets 0-3, primary model: {json.dumps(clean_json(d4g3_all), indent=2)}
D4-G3 by budget: {json.dumps(clean_json(d4g3_by_budget), indent=2)}

Calibration-slope definition matters.  Logistic calibration (outcome ~ logit(p)) gives
slope {hit_metrics["frozen_budgets_0_1_3"]["primary"]["logistic_calibration"]["slope"]:.3f} on frozen
budgets and {hit_metrics["all_budgets_0_3"]["primary"]["logistic_calibration"]["slope"]:.3f} on all
budgets; linear-probability calibration (outcome ~ p) gives
{hit_metrics["frozen_budgets_0_1_3"]["primary"]["linear_calibration"]["slope"]:.3f} and
{hit_metrics["all_budgets_0_3"]["primary"]["linear_calibration"]["slope"]:.3f} respectively.  The
pre-registered slope criterion is judged on the standard logistic definition here, which
fails (slope << 0.7); the linear definition would pass.  This ambiguity is reported rather
than hidden.  Brier and ECE pass on the frozen budgets, but budget 0 alone fails both.

D3-G3 original threshold (coverage >=50% and hit >=90%), re-evaluated at budget 0 using
the new predicted hit probabilities: coverage 0.50 keeps
{hit_metrics["d3_g3_original_threshold"]["budget0_coverage_0.5"]["n_keep"]} tasks with hit
rate {hit_metrics["d3_g3_original_threshold"]["budget0_coverage_0.5"]["hit_rate"]:.3f}.
**D3-G3 status: {summary["verdicts"]["D3_G3_status"]}.**
The historical D3-G3 FAIL is not rewritten unless its original threshold is met.

## 5. Minimum experimental information

Table uses the strong P1 fixed-grid baseline (P0 at budget 0) because no complex policy
was shown to beat it (H408 negative).  `min_budget` is the smallest budget in 0..3 whose
empirical hit rate reaches the target; 4 means not reached within the tested budgets.
CIs are DOI-cluster bootstrap over tasks at the selected budget.  `half_width_tier` is
the task tolerance tier; actual half-width is `max(tier, 5% of target)`.

{md_table(t_min)}

Interpretation: the minimum number of mixture measurements depends strongly on stratum and
on the requested tolerance.  With S1 endpoints and noise-free mixture points, aprotic
systems are often already reliable at budget 0, protic systems need the fixed-grid
measurements, and water is data-poor (1 task DOI / 1 pair) and remains the hardest
stratum.  Numbers should be read with the DOI-cluster CIs and the width/coverage caveats
above: water and aprotic cluster CIs are based on only 1 and 3 DOI clusters respectively
(1000/2000-resample bootstrap CIs from 1 cluster are degenerate and are not evidence of
precision).

## 6. D4-G1 evidence (partial; full gate is WP04B)

Predicted composition uncertainty = `sigma_pred(x_rec) / |d epsilon_pred/dx|`; true
design error = `|x_rec - x*|`.  Predicted property uncertainty vs true `|resid|` is also
reported.  Nominal 80% coverage is reported for the Gaussian property interval and for
the MC composition interval (coverage of x*).

{json.dumps(clean_json(d4g1), indent=2)}

**D4-G1 status: NOT fully adjudicated by WP04E.**  Spearman and 80% coverage evidence are
provided above, but the pre-registered CRPS improvement versus a first-order Gaussian
baseline and the full error-propagation construction are WP04B deliverables.  Do not count
this WP's partial evidence as a D4-G1 PASS.

## 7. Honest negatives / limitations

- S1 endpoints are treated as measured and noise-free; endpoint measurement error is not
  propagated here.  Mixture measurements are noise-free; real laboratory noise would widen
  intervals and change acquisition.
- Dev and test distributions differ materially in Looyenga residual scale (test is
  harder); dev-calibrated conformal intervals can under-cover the independent test,
  especially at budget 0.
- Recommended x is obtained by choosing a grid point minimizing `|pred - target|`; curves
  with multiple roots are not separately resolved (a descriptively low concern for this
  monotone-dominated set).
- H408 is evaluated with DOI-cluster bootstrap on the frozen test tasks; P1's ceiling at
  2-3 measurements makes a significant positive delta essentially unattainable.
- Budget 4/5 extension was not run; budget 2 was constructed from the same frozen rule.
- The hit-probability model is Gaussian and uses dev-estimated residual scales; heavy
  tails / water-specific calibration are only partly represented.  The reliability curve
  is in `hit_probability_calibration.csv`; do not use Brier/ECE alone without checking
  the risk-coverage/D3-G3 behavior.
- No new experiments, MD or literature claims are made here.
"""
    (DOC / "UNCERTAINTY_CALIBRATION_REPORT.md").write_text(report, encoding="utf-8")
    print("   wrote report")
    print(f"done in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
