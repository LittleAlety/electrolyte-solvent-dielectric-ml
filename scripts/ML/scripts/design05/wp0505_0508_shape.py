#!/usr/bin/env python
"""DESIGN-05 WP0505-0508: amplitude-shape decomposition, effective dimensionality,
single-point identifiability and non-ideal response classification.

Splits:
  dev  = 13 DOI, canonical frames (outputs/design04/common/dev_mixture.csv)
  test = 22 DOI, canonical frames (outputs/design04/common/test_mixture.csv)
  external = 13 new systems / 5 pairs / 2 DOI (outputs/design05/wp0504/external_curves.csv)
Reference rule and shape bases are selected/fitted on DEV only.  Test and external are
used for confirmation only.  Deterministic seed 20261217.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.interpolate import PchipInterpolator
from scipy.special import erf

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OUT = ROOT / "outputs/design05"
for i in range(5, 9):
    (OUT / f"wp05{i:02d}").mkdir(parents=True, exist_ok=True)
SEED = 20261217
RULE_NAMES = ["mole_linear", "vol_linear", "lichtenecker", "looyenga", "cm"]
GRID = np.round(np.linspace(0.05, 0.95, 19), 4)
RW = {"protic": [], "aprotic": [], "water": []}


def rule_eval(rule, x, phi, e1, e2):
    x = np.asarray(x, float); phi = np.asarray(phi, float)
    if rule == "mole_linear":
        return x * e1 + (1 - x) * e2
    if rule == "vol_linear":
        return phi * e1 + (1 - phi) * e2
    if rule == "lichtenecker":
        return np.exp(phi * np.log(e1) + (1 - phi) * np.log(e2))
    if rule == "looyenga":
        return (phi * e1 ** (1 / 3) + (1 - phi) * e2 ** (1 / 3)) ** 3
    if rule == "cm":
        c1 = (e1 - 1) / (e1 + 2); c2 = (e2 - 1) / (e2 + 2)
        c = phi * c1 + (1 - phi) * c2
        return (1 + 2 * c) / (1 - c)
    raise KeyError(rule)


def load_curves():
    frames = []
    for name, path in [("dev", OUT / "common_none"),
                       ]:
        pass
    dev = pd.read_csv(ROOT / "outputs/design04/common/dev_mixture.csv")
    test = pd.read_csv(ROOT / "outputs/design04/common/test_mixture.csv")
    ext = pd.read_csv(OUT / "wp0504/external_curves.csv")
    dev = dev.rename(columns={"epsilon_meas": "eps"})
    test = test.rename(columns={"epsilon_meas": "eps"})
    dev["split"] = "dev"; test["split"] = "test"
    dev["T"] = dev["T"].astype(float); test["T"] = test["T"].astype(float)
    cols = ["split", "doi", "pair_key", "T", "stratum", "x_a", "phi_a", "eps", "eps_a", "eps_b",
            "name1", "name2"] if "name1" in dev.columns else \
           ["split", "doi", "pair_key", "T", "stratum", "x_a", "phi_a", "eps", "eps_a", "eps_b"]
    dev["name1"] = ""; dev["name2"] = ""
    d = dev[cols].copy()
    test["name1"] = ""; test["name2"] = ""
    t = test[cols].copy()
    e = ext.rename(columns={"x_mole": "x_a", "phi_ideal": "phi_a", "T_K": "T",
                            "basis_conversion": "basis"}).copy()
    e["split"] = "external"
    ecols = ["split", "doi", "pair_key", "T", "stratum", "x_a", "phi_a", "eps", "eps_a", "eps_b",
             "name1", "name2"]
    return pd.concat([d, t, e[ecols]], ignore_index=True)


def build_group_tables(curves, ref_rule):
    groups = []
    for (split, doi, pair, T), g in curves.groupby(["split", "doi", "pair_key", "T"]):
        g = g.sort_values("x_a")
        g = g[np.isfinite(g.x_a) & np.isfinite(g.eps)]
        g = g.drop_duplicates("x_a")
        if len(g) < 5:
            continue
        e1 = float(g.eps_a.iloc[0]); e2 = float(g.eps_b.iloc[0])
        if not (np.isfinite(e1) and np.isfinite(e2)):
            continue
        x = g.x_a.to_numpy(float); eps = g.eps.to_numpy(float)
        phi = g.phi_a.to_numpy(float)
        if not np.isfinite(phi).all():
            continue
        fref = rule_eval(ref_rule, x, phi, e1, e2)
        E = eps - fref
        interior = (x > 0.01) & (x < 0.99)
        if interior.sum() < 4:
            continue
        # PCHIP including physical endpoints E(0)=E(1)=0
        xx = np.concatenate([[0.0], x, [1.0]])
        EE = np.concatenate([[0.0], E, [0.0]])
        order = np.argsort(xx)
        xx = xx[order]; EE = EE[order]
        # average duplicates if any
        ud, inv = np.unique(np.round(xx, 10), return_inverse=True)
        if len(ud) < 4:
            continue
        Ee = np.bincount(inv, weights=EE) / np.bincount(inv)
        try:
            interp = PchipInterpolator(ud, Ee, extrapolate=True)
            Egrid = interp(GRID)
        except Exception:
            continue
        groups.append({"split": split, "doi": doi, "pair_key": pair, "T": float(T),
                       "stratum": str(g.stratum.iloc[0]), "name1": str(g.name1.iloc[0]),
                       "name2": str(g.name2.iloc[0]), "eps_a": e1, "eps_b": e2,
                       "x": x, "eps": eps, "phi": phi, "E": E, "Egrid": Egrid,
                       "n_points": int(len(x))})
    return groups


def rk_basis(x, k):
    x = np.asarray(x, float); z = 2 * x - 1
    cols = [x * (1 - x)] + [x * (1 - x) * z ** j for j in range(1, k)]
    return np.column_stack(cols[:k])


def grid_matrix(groups):
    return np.array([g["Egrid"] for g in groups], float)


def svd_basis(D, k):
    U, s, Vt = np.linalg.svd(D, full_matrices=False)
    return Vt[:k], s


def interp_shape_from_modes(vt, k, grid=GRID):
    """Modes are defined on GRID (0.05..0.95).  Extend to [0,1] with zero endpoints."""
    out = []
    for j in range(k):
        xx = np.concatenate([[0.0], grid, [1.0]])
        yy = np.concatenate([[0.0], vt[j], [0.0]])
        out.append(PchipInterpolator(xx, yy, extrapolate=True))
    return out


def fit_and_reconstruct(D_test, cal_idx, eval_idx, mode_funcs, k):
    """Least-squares fit of k shape coefficients on cal_idx; RMSE on eval_idx."""
    X = np.column_stack([f(GRID) for f in mode_funcs])  # 19 x k
    A = X[cal_idx]
    y = D_test[cal_idx]
    if k > len(cal_idx):
        return np.nan
    coef, *_ = np.linalg.lstsq(A, y, rcond=None)
    pred = X @ coef
    return float(np.sqrt(np.mean((pred[eval_idx] - D_test[eval_idx]) ** 2)))


def eval_models(groups_test, bases, cal_idx_by_budget):
    """Evaluate models for a list of groups given shape mode dictionaries.
    bases: dict name -> list of mode functions on grid (callable).
    """
    rows = []
    for gi, g in enumerate(groups_test):
        D = g["Egrid"]
        n = len(GRID)
        for budget, cal_idx in cal_idx_by_budget.items():
            eval_idx = np.array([i for i in range(n) if i not in set(cal_idx)])
            for name, modes in bases.items():
                k = min(len(modes), len(cal_idx))
                if k == 0:
                    continue
                # fit k modes on cal_idx
                X = np.column_stack([m(GRID) for m in modes[:k]])
                coef, *_ = np.linalg.lstsq(X[cal_idx], D[cal_idx], rcond=None)
                pred = X @ coef
                rmse = float(np.sqrt(np.mean((pred[eval_idx] - D[eval_idx]) ** 2)))
                rows.append({"split": g["split"], "doi": g["doi"], "pair_key": g["pair_key"],
                             "T": g["T"], "stratum": g["stratum"], "budget": budget,
                             "model": name, "k_params": k, "rmse": rmse,
                             "rmse_all": float(np.sqrt(np.mean((pred - D) ** 2)))})
            # RK / classical baselines at same budget
            for k in ([1, 3] if budget == 3 else [1]):
                if k > len(cal_idx):
                    continue
                X = rk_basis(GRID, k)
                coef, *_ = np.linalg.lstsq(X[cal_idx], D[cal_idx], rcond=None)
                pred = X @ coef
                rmse = float(np.sqrt(np.mean((pred[eval_idx] - D[eval_idx]) ** 2)))
                rows.append({"split": g["split"], "doi": g["doi"], "pair_key": g["pair_key"],
                             "T": g["T"], "stratum": g["stratum"], "budget": budget,
                             "model": f"RK{k}", "k_params": k, "rmse": rmse,
                             "rmse_all": float(np.sqrt(np.mean((pred - D) ** 2)))})
            rows.append({"split": g["split"], "doi": g["doi"], "pair_key": g["pair_key"],
                         "T": g["T"], "stratum": g["stratum"], "budget": budget,
                         "model": "classical_ref", "k_params": 0,
                         "rmse": float(np.sqrt(np.mean(D[eval_idx] ** 2))),
                         "rmse_all": float(np.sqrt(np.mean(D ** 2)))})
    return pd.DataFrame(rows)


def cluster_bootstrap_delta(df, a, b, cluster="doi", nboot=2000, seed=SEED):
    """Paired difference (a - b) of per-curve RMSE, DOI cluster bootstrap."""
    piv = df.pivot_table(index=["doi", "pair_key", "T", "stratum"], columns="model", values="rmse").reset_index()
    piv = piv.dropna(subset=[a, b])
    d = (piv[a] - piv[b]).to_numpy()
    clusters = piv.cluster if "cluster" in piv else piv.doi
    uniq = piv.doi.unique()
    vals = {u: d[piv.doi.to_numpy() == u] for u in uniq}
    rng = np.random.default_rng(seed)
    draws = []
    for _ in range(nboot):
        pick = rng.integers(0, len(uniq), len(uniq))
        arr = np.concatenate([vals[uniq[i]] for i in pick])
        draws.append(arr.mean())
    return {"mean_delta": float(d.mean()), "ci95": [float(np.quantile(draws, 0.025)),
                                                    float(np.quantile(draws, 0.975))],
            "n_curves": int(len(piv)), "n_clusters": int(len(uniq)),
            "relative_change": float(d.mean() / max(np.mean(piv[b]), 1e-12))}


def main():
    rng = np.random.default_rng(SEED)
    curves = load_curves()
    # ---- choose reference rule on DEV only ----
    dev_curves = curves[curves.split == "dev"]
    ref_scores = []
    for rule in RULE_NAMES:
        sq = []
        for (doi, pair, T), g in dev_curves.groupby(["doi", "pair_key", "T"]):
            g = g.sort_values("x_a")
            m = (g.x_a > 0.01) & (g.x_a < 0.99)
            if m.sum() < 3:
                continue
            e1 = float(g.eps_a.iloc[0]); e2 = float(g.eps_b.iloc[0])
            f = rule_eval(rule, g.x_a[m].to_numpy(), g.phi_a[m].to_numpy(), e1, e2)
            sq.extend(((g.eps[m].to_numpy() - f) ** 2).tolist())
        ref_scores.append({"rule": rule, "dev_rmse": float(np.sqrt(np.mean(sq))), "n_points": len(sq)})
    ref_scores = pd.DataFrame(ref_scores).sort_values("dev_rmse")
    ref_rule = ref_scores.iloc[0].rule
    print("dev reference rule:", ref_rule, ref_scores.round(4).to_string(index=False))

    groups = build_group_tables(curves, ref_rule)
    gdev = [g for g in groups if g["split"] == "dev"]
    gtest = [g for g in groups if g["split"] == "test"]
    gext = [g for g in groups if g["split"] == "external"]
    print("curves dev/test/external:", len(gdev), len(gtest), len(gext))

    Ddev = grid_matrix(gdev); Dtest = grid_matrix(gtest); Dext = grid_matrix(gext) if gext else np.zeros((0, len(GRID)))
    # ---- WP0505/0506: SVD / effective dimension ----
    U, s, Vt = np.linalg.svd(Ddev, full_matrices=False)
    var = s ** 2 / np.sum(s ** 2)
    modes_global = interp_shape_from_modes(Vt, min(5, Vt.shape[0]))
    bases = {"shape_global": modes_global,
             "shape_sym": [lambda x: np.asarray(x, float) * (1 - np.asarray(x, float))]}
    # family-specific bases (stratum) from dev
    fam_bases = {}
    for st in ("protic", "aprotic", "water"):
        gs = [g for g in gdev if g["stratum"] == st]
        if len(gs) >= 5:
            Ds = grid_matrix(gs)
            _, ss, Vts = np.linalg.svd(Ds, full_matrices=False)
            fam_bases[st] = interp_shape_from_modes(Vts, min(5, Vts.shape[0]))
    # low-dim projection on test/external
    dim_rows = []
    for split, D in [("dev", Ddev), ("test", Dtest), ("external", Dext)]:
        if len(D) == 0:
            continue
        Dm = D - D.mean(axis=0)
        _, s_own, _ = np.linalg.svd(Dm, full_matrices=False)
        for K in range(1, min(10, Vt.shape[0]) + 1):
            # project each curve onto first K dev modes (full coefficient fit on all grid points)
            X = np.column_stack([m(GRID) for m in modes_global[:K]])
            coef, *_ = np.linalg.lstsq(X, D.T, rcond=None)
            pred = (X @ coef).T
            sse = np.sum((pred - D) ** 2); sst_mean = np.sum((D - D.mean(axis=0)) ** 2)
            sst_zero = np.sum(D ** 2)
            dim_rows.append({"split": split, "K": K, "n_curves": len(D),
                             "rmse_recon": float(np.sqrt(np.mean((pred - D) ** 2))),
                             "r2_vs_mean": float(1 - sse / max(sst_mean, 1e-12)),
                             "r2_vs_zero": float(1 - sse / max(sst_zero, 1e-12)),
                             "own_svd_var_explained": float(np.sum(s_own[:K] ** 2) / max(np.sum(s_own ** 2), 1e-12))})
    dim = pd.DataFrame(dim_rows)
    dim.to_csv(OUT / "wp0506/effective_dimension.csv", index=False)
    # SVD variance curated
    svd_rows = []
    for split, D in [("dev", Ddev), ("test", Dtest), ("external", Dext)]:
        if len(D) == 0:
            continue
        Dc = D - D.mean(axis=0)
        _, ss, _ = np.linalg.svd(Dc, full_matrices=False)
        for K in range(1, min(10, len(ss)) + 1):
            svd_rows.append({"split": split, "K": K, "variance_explained": float(np.sum(ss[:K] ** 2) / np.sum(ss ** 2))})
    pd.DataFrame(svd_rows).to_csv(OUT / "wp0506/svd_variance.csv", index=False)

    # ---- WP0505: fit/reconstruct on test/external for budgets 1 and 3 ----
    n = len(GRID)
    mid = int(np.argmin(np.abs(GRID - 0.5)))
    idx3 = [int(np.argmin(np.abs(GRID - t))) for t in (0.25, 0.5, 0.75)]
    cal = {1: [mid], 3: sorted(set(idx3))}
    # build bases per group: global + family (same stratum) + sym
    eval_rows = []
    for split, glist in [("test", gtest), ("external", gext)]:
        for g in glist:
            fam = fam_bases.get(g["stratum"])
            b = {"shape_global": modes_global, "shape_sym": bases["shape_sym"]}
            if fam is not None:
                b["shape_family"] = fam
            dfg = eval_models([g], b, cal)
            eval_rows.append(dfg)
    ev = pd.concat(eval_rows, ignore_index=True)
    ev.to_csv(OUT / "wp0505/amplitude_shape_benchmark.csv", index=False)
    # summary by split/budget/model
    summ = ev.groupby(["split", "budget", "model"]).agg(
        n_curves=("rmse", "size"), mean_rmse=("rmse", "mean"), median_rmse=("rmse", "median"),
        mean_rmse_all=("rmse_all", "mean")).reset_index()
    summ.to_csv(OUT / "wp0505/amplitude_shape_summary.csv", index=False)
    # D5-G1 contrast: shape vs RK same budget, by split/budget
    contrasts = []
    for split in ev.split.unique():
        for budget in (1, 3):
            sub = ev[(ev.split == split) & (ev.budget == budget)]
            kk = 1 if budget == 1 else 3
            for smodel in ["shape_global", "shape_family", "shape_sym"]:
                try:
                    cb = cluster_bootstrap_delta(sub, smodel, f"RK{kk}")
                    cb.update({"split": split, "budget": budget, "shape_model": smodel, "rk_model": f"RK{kk}"})
                    contrasts.append(cb)
                except Exception:
                    pass
    cont = pd.DataFrame(contrasts)
    cont.to_csv(OUT / "wp0505/shape_vs_rk_contrasts.csv", index=False)
    # shape vs classical (exploratory)
    cont2 = []
    for split in ev.split.unique():
        for budget in (1, 3):
            sub = ev[(ev.split == split) & (ev.budget == budget)]
            for smodel in ["shape_global", "shape_family"]:
                try:
                    cb = cluster_bootstrap_delta(sub, smodel, "classical_ref")
                    cb.update({"split": split, "budget": budget, "shape_model": smodel, "rk_model": "classical_ref"})
                    cont2.append(cb)
                except Exception:
                    pass
    pd.DataFrame(cont2).to_csv(OUT / "wp0505/shape_vs_classical_contrasts.csv", index=False)

    # ---- WP0507: single-point identifiability ----
    # theoretical s(x) profiles
    s_global = modes_global[0](GRID)
    s_sym = (GRID * (1 - GRID))
    def prof_summary(s, name):
        s = np.asarray(s, float)
        opt = int(np.argmax(np.abs(s)))
        mid_i = int(np.argmin(np.abs(GRID - 0.5)))
        return {"shape": name, "opt_x": float(GRID[opt]), "s_mid": float(s[mid_i]),
                "s_opt": float(s[opt]), "var_ratio_mid_over_opt": float((s[mid_i] / s[opt]) ** 2) if s[opt] else np.nan}
    prof = [prof_summary(s_global, "global_s1"), prof_summary(s_sym, "symmetric_x1-x")]
    for st, fb in fam_bases.items():
        prof.append(prof_summary(fb[0](GRID), f"family_{st}_s1"))
    # empirical: reconstruction with one point at each grid position (shape_global K=1)
    emp_rows = []
    for split, glist in [("test", gtest), ("external", gext)]:
        for g in glist:
            D = g["Egrid"]
            for j in range(n):
                cal_idx = [j]
                eval_idx = [i for i in range(n) if i != j]
                rmse = fit_and_reconstruct(D, cal_idx, eval_idx, modes_global[:1], 1)
                emp_rows.append({"split": split, "doi": g["doi"], "pair_key": g["pair_key"], "T": g["T"],
                                 "stratum": g["stratum"], "x_m": float(GRID[j]),
                                 "rmse": rmse})
    emp = pd.DataFrame(emp_rows)
    emp.to_csv(OUT / "wp0507/single_point_scan.csv", index=False)
    emp_sum = emp.groupby(["split", "x_m"]).agg(n=("rmse", "size"), mean_rmse=("rmse", "mean"),
                                                median_rmse=("rmse", "median")).reset_index()
    emp_sum.to_csv(OUT / "wp0507/single_point_scan_summary.csv", index=False)
    # compare midpoint vs optimal (global s1 argmax) per split
    opt_x = float(GRID[int(np.argmax(np.abs(s_global)))])
    comp_rows = []
    for split in ["test", "external"]:
        sub = emp[emp.split == split]
        if not len(sub):
            continue
        mid_x = 0.5
        piv = sub.pivot_table(index=["doi", "pair_key", "T"], columns="x_m", values="rmse")
        a = sub[np.isclose(sub.x_m, opt_x)].set_index(["doi", "pair_key", "T"]).rmse
        b = sub[np.isclose(sub.x_m, mid_x)].set_index(["doi", "pair_key", "T"]).rmse
        common = a.index.intersection(b.index)
        d = (a.loc[common] - b.loc[common]).to_numpy()
        # DOI cluster bootstrap
        dd = pd.DataFrame({"doi": [i[0] for i in common], "d": d})
        clusters = dd.doi.unique()
        rngb = np.random.default_rng(SEED + 3)
        draws = []
        for _ in range(2000):
            pick = rngb.integers(0, len(clusters), len(clusters))
            arr = np.concatenate([dd[dd.doi == clusters[i]].d.to_numpy() for i in pick])
            draws.append(arr.mean())
        comp_rows.append({"split": split, "opt_x": opt_x, "mid_x": mid_x,
                          "mean_rmse_opt": float(a.loc[common].mean()),
                          "mean_rmse_mid": float(b.loc[common].mean()),
                          "mean_delta_opt_minus_mid": float(d.mean()),
                          "ci95": [float(np.quantile(draws, 0.025)), float(np.quantile(draws, 0.975))],
                          "relative_change": float(d.mean() / max(b.loc[common].mean(), 1e-12)),
                          "n_curves": int(len(common)), "n_clusters": int(len(clusters)),
                          "best_x_empirical": float(emp_sum[emp_sum.split == split].sort_values("mean_rmse").x_m.iloc[0])})
    comp = pd.DataFrame(comp_rows)
    comp.to_csv(OUT / "wp0507/midpoint_vs_optimal.csv", index=False)
    pd.DataFrame(prof).to_csv(OUT / "wp0507/identifiability_profiles.csv", index=False)

    # multi-parameter: 3-point fixed grid vs D-optimal vs random (K=3)
    X3 = np.column_stack([m(GRID) for m in modes_global[:3]])
    # D-optimal 3 points over grid by brute force (19 choose 3 = 969)
    from itertools import combinations
    best_det = -1; best_idx = None
    for comb in combinations(range(n), 3):
        A = X3[list(comb)]
        det = abs(np.linalg.det(A.T @ A))
        if det > best_det:
            best_det = det; best_idx = list(comb)
    dopt_x = [float(GRID[i]) for i in best_idx]
    multi_rows = []
    for split, glist in [("test", gtest), ("external", gext)]:
        for g in glist:
            D = g["Egrid"]
            for name, cidx in [("fixed_025_05_075", idx3), ("d_optimal", best_idx)]:
                rmse = fit_and_reconstruct(D, cidx, [i for i in range(n) if i not in set(cidx)], modes_global[:3], 3)
                multi_rows.append({"split": split, "doi": g["doi"], "pair_key": g["pair_key"], "T": g["T"],
                                   "stratum": g["stratum"], "design": name, "x_points": ";".join(f"{GRID[i]:.2f}" for i in cidx),
                                   "rmse": rmse})
    multi = pd.DataFrame(multi_rows)
    multi.to_csv(OUT / "wp0507/multipoint_design.csv", index=False)
    multi_sum = multi.groupby(["split", "design"]).rmse.agg(["mean", "median", "size"]).reset_index()
    multi_sum.to_csv(OUT / "wp0507/multipoint_design_summary.csv", index=False)

    # endpoint-error and model/shape uncertainty scenarios for single-point (K=1, midpoint)
    # endpoint error: perturb eps_a/eps_b by sigma 0.5/1/2; recompute E and fit A from one point
    noise_rows = []
    for split, glist in [("test", gtest), ("external", gext)]:
        for g in glist:
            for sig in (0.0, 0.5, 1.0, 2.0):
                rm = []
                for rep in range(20):
                    if sig == 0:
                        e1 = g["eps_a"]; e2 = g["eps_b"]
                    else:
                        e1 = g["eps_a"] + rng.normal(0, sig); e2 = g["eps_b"] + rng.normal(0, sig)
                    # E under perturbed endpoints at grid: E = E_orig + [F_ref(e1,e2)-F_ref(e1_orig,e2_orig)]
                    a_old = rule_eval(ref_rule, GRID, GRID, g["eps_a"], g["eps_b"]) if False else None
                    phi_grid = np.interp(GRID, np.concatenate([[0], g["x"], [1]]),
                                         np.concatenate([[0], g["phi"], [1]]))
                    f_old = rule_eval(ref_rule, GRID, phi_grid, g["eps_a"], g["eps_b"])
                    f_new = rule_eval(ref_rule, GRID, phi_grid, e1, e2)
                    Ep = g["Egrid"] + (f_old - f_new)
                    Ahat = Ep[mid] / s_global[mid] if abs(s_global[mid]) > 1e-12 else 0.0
                    pred = Ahat * s_global
                    rm.append(float(np.sqrt(np.mean((pred[[i for i in range(n) if i != mid]] - Ep[[i for i in range(n) if i != mid]]) ** 2))))
                noise_rows.append({"split": split, "doi": g["doi"], "pair_key": g["pair_key"], "T": g["T"],
                                   "endpoint_sigma": sig, "mean_rmse": float(np.mean(rm))})
    pd.DataFrame(noise_rows).to_csv(OUT / "wp0507/endpoint_error_robustness.csv", index=False)

    # ---- WP0508: classification of excess shapes ----
    cls = []
    for g in groups:
        Eg = g["Egrid"]
        dx = GRID
        d = np.gradient(Eg, dx)
        sign_changes = int(np.sum(np.diff(np.sign(d)) != 0))
        extrema = sign_changes
        amp = float(np.max(np.abs(Eg)))
        contrast = abs(g["eps_a"] - g["eps_b"])
        rel = amp / max(contrast, 1e-9)
        meanE = float(np.mean(Eg))
        if amp < 1e-6:
            signclass = "near_zero"
        elif np.all(Eg >= -1e-9):
            signclass = "positive"
        elif np.all(Eg <= 1e-9):
            signclass = "negative"
        else:
            signclass = "sign_change"
        if amp < 0.5 and rel < 0.05:
            strength = "near_ideal"
        elif rel < 0.10:
            strength = "weak"
        elif rel < 0.30:
            strength = "moderate"
        else:
            strength = "strong"
        shapeclass = "single_extremum" if extrema <= 1 else "multi_extremum"
        cls.append({"split": g["split"], "doi": g["doi"], "pair_key": g["pair_key"], "T": g["T"],
                    "stratum": g["stratum"], "name1": g["name1"], "name2": g["name2"],
                    "eps_a": g["eps_a"], "eps_b": g["eps_b"], "max_abs_E": amp,
                    "E_at_mid": float(Eg[mid]), "mean_E": meanE, "contrast": contrast,
                    "relative_amplitude": rel, "sign_class": signclass, "strength": strength,
                    "n_extrema": extrema, "shape_class": shapeclass})
    cl = pd.DataFrame(cls)
    cl.to_csv(OUT / "wp0508/response_classification.csv", index=False)
    cl_sum = cl.groupby(["split", "stratum", "sign_class"]).size().reset_index(name="n")
    cl_sum.to_csv(OUT / "wp0508/class_by_stratum_sign.csv", index=False)
    strength_sum = cl.groupby(["split", "stratum", "strength"]).size().reset_index(name="n")
    strength_sum.to_csv(OUT / "wp0508/class_by_stratum_strength.csv", index=False)

    # ---- summaries & D5-G1/D5-G2 verdicts ----
    # variance explained by K=3 dev basis on test (r2_vs_mean) from dim table
    def dim_val(split, K, col):
        r = dim[(dim.split == split) & (dim.K == K)]
        return float(r[col].iloc[0]) if len(r) else np.nan
    r2_test_k3 = dim_val("test", 3, "r2_vs_mean")
    r2_ext_k3 = dim_val("external", 3, "r2_vs_mean")
    # shape vs RK contrasts primary: test split, budget 1 & 3, shape_global
    def get_contrast(split, budget, smodel):
        r = cont[(cont.split == split) & (cont.budget == budget) & (cont.shape_model == smodel)]
        return r.iloc[0].to_dict() if len(r) else None
    c1 = get_contrast("test", 1, "shape_global")
    c3 = get_contrast("test", 3, "shape_global")
    def improved(c, thresh=0.10):
        return bool(c is not None and c["relative_change"] <= -thresh and c["ci95"][1] < 0)
    d5g1_i = improved(c1) or improved(c3)
    d5g1_ii = bool(np.isfinite(r2_test_k3) and r2_test_k3 >= 0.80)
    if d5g1_i and d5g1_ii:
        d5g1 = "PASS"
    elif d5g1_i or d5g1_ii:
        d5g1 = "PARTIAL"
    else:
        d5g1 = "FAIL"
    # D5-G2: midpoint vs optimal single point, test split
    midopt_test = comp[comp.split == "test"].iloc[0].to_dict() if len(comp[comp.split == "test"]) else None
    d5g2 = "PARTIAL"
    if midopt_test is not None:
        rel = midopt_test["relative_change"]; ci = midopt_test["ci95"]
        if rel <= -0.10 and ci[1] < 0:
            d5g2 = "PASS"
        elif abs(rel) <= 0.05 and ci[0] > -0.10 and ci[1] < 0.10:
            d5g2 = "PASS_NEGATIVE_EQUIVALENT"
        else:
            d5g2 = "PARTIAL_OR_FAIL"
    summary = {
        "schema": "design05.wp0505_0508/v1",
        "reference_rule_selected_on_dev": ref_rule,
        "reference_rule_scores": ref_scores.to_dict(orient="records"),
        "n_curves": {"dev": len(gdev), "test": len(gtest), "external": len(gext)},
        "dev_svd_variance_explained_first10": var[:10].round(4).tolist(),
        "dim_test_K3_r2_vs_mean": r2_test_k3,
        "dim_external_K3_r2_vs_mean": r2_ext_k3,
        "shape_vs_RK_contrast_budget1_test": c1,
        "shape_vs_RK_contrast_budget3_test": c3,
        "D5_G1_verdict": d5g1,
        "D5_G1_criteria": {"same_budget_improvement_ge10pct_CI_excl0": d5g1_i,
                           "K3_explains_ge80pct": d5g1_ii},
        "D5_G2_verdict": d5g2,
        "single_point_test": midopt_test,
        "single_point_external": comp[comp.split == "external"].iloc[0].to_dict() if len(comp[comp.split == "external"]) else None,
        "multipoint_design_summary": multi_sum.to_dict(orient="records"),
        "classification_counts": cl.groupby(["split", "stratum"]).size().to_dict()
        if False else cl.groupby(["split", "stratum"]).size().reset_index(name="n").to_dict(orient="records"),
        "note": "reference rule and shape basis fitted on dev only; test = historical independent test; "
                "external = new unused DOIs (13 systems) with mixed endpoint provenance; amplitude/shape "
                "models with 1/3 calibration points are compared to RK with the same budget; "
                "classical_ref has zero mixture calibration and is not the same-budget comparator.",
    }
    (OUT / "wp0505/result_summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8")
    # additional per-wp summaries
    (OUT / "wp0506/result_summary.json").write_text(json.dumps({
        "n_dev_curves": len(gdev), "n_test_curves": len(gtest), "n_external_curves": len(gext),
        "dev_svd_variance_explained": var[:10].round(4).tolist(),
        "test_K3_r2_vs_mean": r2_test_k3, "external_K3_r2_vs_mean": r2_ext_k3,
        "note": "low-dimensional structure assessed on independent test/external curves with dev basis; "
                "see effective_dimension.csv and svd_variance.csv"}, indent=2), encoding="utf-8")
    (OUT / "wp0507/result_summary.json").write_text(json.dumps({
        "profiles": prof, "midpoint_vs_optimal": comp.to_dict(orient="records"),
        "multipoint_design": multi_sum.to_dict(orient="records"),
        "dopt_x_points": dopt_x, "D5_G2_verdict": d5g2,
        "note": "Fisher variance sigma^2/s(x)^2 is a standard result; this work tests its practical "
                "value on independent systems and includes shape/model uncertainty and endpoint errors."},
        indent=2, ensure_ascii=False), encoding="utf-8")
    (OUT / "wp0508/result_summary.json").write_text(json.dumps({
        "n_curves": {k: int(v) for k, v in cl.groupby("split").size().items()},
        "sign_counts": {k: int(v) for k, v in cl.groupby(["split", "sign_class"]).size().items()} if False else cl.groupby(["split", "sign_class"]).size().reset_index(name="n").to_dict(orient="records"),
        "strength_counts": cl.groupby(["split", "strength"]).size().reset_index(name="n").to_dict(orient="records"),
        "shape_counts": cl.groupby(["split", "shape_class"]).size().reset_index(name="n").to_dict(orient="records"),
        "note": "classification uses excess relative to the dev-selected reference rule; amplitude relative to endpoint contrast"},
        indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps({k: summary[k] for k in ("reference_rule_selected_on_dev", "n_curves",
                                               "dim_test_K3_r2_vs_mean", "dim_external_K3_r2_vs_mean",
                                               "shape_vs_RK_contrast_budget1_test",
                                               "shape_vs_RK_contrast_budget3_test",
                                               "D5_G1_verdict", "D5_G2_verdict")}, indent=1, default=str))


if __name__ == "__main__":
    main()
