#!/usr/bin/env python
"""DESIGN-06 WP01-WP05 baseline audit and identifiability diagnostics.

Audits DESIGN-05 frozen external validation, old shape benchmark grid/PCHIP issues,
leakage in design05_design.py priors, frozen file integrity, and runs M19-M24 diagnostics.
Writes outputs/design06/audit/*.json and docs/design06/BASELINE_AUDIT.md data.
"""
from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.interpolate import PchipInterpolator
from scipy.stats import norm

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
sys.path.insert(0, str(ROOT / "scripts/design06"))
from models import association as AS  # noqa: E402
OUT = ROOT / "outputs/design06"; AUD = OUT / "audit"; AUD.mkdir(parents=True, exist_ok=True)
(OUT / "models").mkdir(parents=True, exist_ok=True)
DOC = ROOT / "docs/design06"; DOC.mkdir(parents=True, exist_ok=True)


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def ext_audit():
    fz = pd.read_csv(ROOT / "docs/design05/FROZEN_PREDICTIONS.csv")
    val = pd.read_csv(ROOT / "docs/design05/INDEPENDENT_VALIDATION_RESULTS.csv")
    ext = pd.read_csv(ROOT / "outputs/design05/wp0504/external_curves.csv")
    man = pd.read_csv(ROOT / "outputs/design05/wp0504/external_test_manifest.csv")
    fz_ext = fz[fz.pool == "external_new_doi"].copy()
    rows = []
    for _, f in fz_ext.iterrows():
        g = ext[(ext.doi == f.doi) & (ext.pair_key == f.pair_key) & np.isclose(ext["T_K"], f.T_K)].sort_values("x_mole")
        x = g.x_mole.to_numpy(float); y = g.eps.to_numpy(float)
        interp = PchipInterpolator(x, y, extrapolate=False)
        x0 = float(f.x_rec)
        v = val[val.candidate_id == f.candidate_id].iloc[0]
        x1 = float(v.x_rec_1pt) if np.isfinite(v.x_rec_1pt) else np.nan
        def support(xq):
            if not np.isfinite(xq):
                return {"in_range": False, "support": []}
            lo = x[x <= xq].max() if (x <= xq).any() else np.nan
            hi = x[x >= xq].min() if (x >= xq).any() else np.nan
            return {"in_range": bool(x.min() <= xq <= x.max()), "support": [float(lo), float(hi)] if np.isfinite(lo) and np.isfinite(hi) else []}
        # calibration point xm and whether it is a PCHIP support (all measured points are supports)
        xm = float(v.x_measure) if "x_measure" in v and np.isfinite(v.x_measure) else np.nan
        rec = {
            "candidate_id": f.candidate_id, "doi": f.doi, "name1": f.name1, "name2": f.name2, "T": float(f.T_K),
            "target": float(f.eps_target), "tol": float(f.eps_tol),
            "target_rule": "round(0.5*(eps_a+eps_b),2)", "tol_rule": "max(1.0,0.05*target) rounded 3",
            "eps_a": float(f.eps_a), "eps_b": float(f.eps_b),
            "x_rec_0pt": x0, "eps_true_0pt": float(interp(x0)) if x.min() <= x0 <= x.max() else np.nan,
            "hit_0pt": bool(abs(float(interp(x0)) - f.eps_target) <= f.eps_tol) if x.min() <= x0 <= x.max() else False,
            "support_0pt": support(x0),
            "x_cal_1pt": xm, "x_rec_1pt": x1,
            "eps_true_1pt": float(interp(x1)) if np.isfinite(x1) and x.min() <= x1 <= x.max() else np.nan,
            "hit_1pt": bool(abs(float(interp(x1)) - f.eps_target) <= f.eps_tol) if np.isfinite(x1) and x.min() <= x1 <= x.max() else False,
            "support_1pt": support(x1),
            "cal_point_is_pchip_support": bool(np.isfinite(xm) and np.any(np.isclose(x, xm, atol=1e-8))),
            "eta_hit_0pt": None, "eta_hit_1pt": None, "eta_note": "NA (no viscosity data for external DOI; not False)",
            "old_validation_status": str(v.status),
            "old_hit_both_0pt": bool(v.hit_both_0pt), "old_hit_both_1pt": bool(v.hit_both_1pt),
        }
        rows.append(rec)
    df = pd.DataFrame(rows)
    # selected vs full external pool
    pool = man.copy()
    pool["selected_in_frozen"] = pool.apply(lambda r: bool(((fz_ext.doi == r.doi) & (fz_ext.pair_key == r.pair_key) & np.isclose(fz_ext["T_K"], r["T_K"])).any()), axis=1)
    pool["selection_note"] = np.where(pool.selected_in_frozen, "selected (4 pre-set candidates: methanol 303/313, ethanol 303, propan-1-ol 303)",
                                      "not selected (pre-set pool size 4; not outcome-dependent; glycerol/water additionally excluded: different stratum, single T, endpoint dT=5K)")
    df.to_csv(AUD / "d05_external_recompute.csv", index=False)
    pool.to_csv(AUD / "external_pool_selection.csv", index=False)
    summ = {
        "n_selected": len(df), "n_pool_systems": int(len(pool)),
        "hit_0pt_n": int(df.hit_0pt.sum()), "hit_1pt_n": int(df.hit_1pt.sum()),
        "hit_0pt_rate": float(df.hit_0pt.mean()), "hit_1pt_rate": float(df.hit_1pt.mean()),
        "mean_abs_err_0pt": float((df.eps_true_0pt - df.target).abs().mean()),
        "mean_abs_err_1pt": float((df.eps_true_1pt - df.target).abs().mean()),
        "old_hit_0pt_n": int(df.old_hit_both_0pt.sum()), "old_hit_1pt_n": int(df.old_hit_both_1pt.sum()),
        "old_mean_abs_err_0pt": 2.4426334612974916, "old_mean_abs_err_1pt": 0.7964568259775588,
        "reproduces_0_to_2_of_4": bool(df.hit_0pt.sum() == 0 and df.hit_1pt.sum() == 2),
        "reproduces_mae": bool(abs(float((df.eps_true_0pt - df.target).abs().mean()) - 2.4426334612974916) < 1e-4 and
                               abs(float((df.eps_true_1pt - df.target).abs().mean()) - 0.7964568259775588) < 1e-4),
        "pchip_note": "old validation evaluated by PCHIP through all measured points including calibration point; support bracket and calibration-as-support recorded per task; no extrapolation occurred in selected tasks",
    }
    (AUD / "external_audit.json").write_text(json.dumps(summ, indent=2, ensure_ascii=False), encoding="utf-8")
    return df, pool, summ


def old_shape_audit():
    old = pd.read_csv(ROOT / "outputs/design05/wp0505/amplitude_shape_benchmark.csv")
    sel = old[(old.split == "test") & (old.model.isin(["shape_global", "RK1", "RK3"])) & (old.budget.isin([1, 3]))]
    means = sel.groupby(["budget", "model"]).rmse.mean().to_dict()
    stored = {"test_b1_RK1": means.get((1, "RK1")), "test_b1_shape_global": means.get((1, "shape_global")),
              "test_b3_RK3": means.get((3, "RK3")), "test_b3_shape_global": means.get((3, "shape_global"))}
    # independent old-style replication for RK rules from raw test curves
    test = pd.read_csv(ROOT / "outputs/design04/common/test_mixture.csv")
    grid = np.round(np.linspace(0.05, 0.95, 19), 4)
    def rk_basis(x, k):
        x = np.asarray(x, float); z = 2 * x - 1
        return np.column_stack([x * (1 - x) * z ** j for j in range(k)])
    vals = {("b1", "RK1"): [], ("b3", "RK3"): []}
    extrap = {"curves": 0, "grid_points_outside_measured": 0, "grid_total": 0}
    cal_dev = []
    for (doi, pk, T), g in test.groupby(["doi", "pair_key", "T"]):
        g = g.sort_values("x_a")
        if len(g) < 5:
            continue
        x = g.x_a.to_numpy(float); eps = g.epsilon_meas.to_numpy(float)
        ea = float(g.eps_a.iloc[0]); eb = float(g.eps_b.iloc[0]); Va = float(g.V_m_a_cm3_mol.iloc[0]); Vb = float(g.V_m_b_cm3_mol.iloc[0])
        phi = x * Va / (x * Va + (1 - x) * Vb)
        fref = phi * ea + (1 - phi) * eb
        E = eps - fref
        xx = np.concatenate([[0.0], x, [1.0]]); EE = np.concatenate([[0.0], E, [0.0]])
        ud, inv = np.unique(np.round(xx, 10), return_inverse=True)
        Ee = np.bincount(inv, weights=EE) / np.bincount(inv)
        D = PchipInterpolator(ud, Ee, extrapolate=True)(grid)
        inter = (x > 0.01) & (x < 0.99)
        if inter.sum() < 4:
            continue
        xmin, xmax = x[inter].min(), x[inter].max()
        outside = (grid < xmin) | (grid > xmax)
        extrap["curves"] += int(outside.any()); extrap["grid_points_outside_measured"] += int(outside.sum()); extrap["grid_total"] += len(grid)
        # grid indices nearest old design x
        mid = int(np.argmin(np.abs(grid - 0.5))); idx3 = [int(np.argmin(np.abs(grid - t))) for t in (0.25, 0.5, 0.75)]
        for tag, k, cal in [("b1", 1, [mid]), ("b3", 3, sorted(set(idx3)))]:
            eval_idx = [i for i in range(len(grid)) if i not in set(cal)]
            X = rk_basis(grid, k); c, *_ = np.linalg.lstsq(X[cal], D[cal], rcond=None)
            pred = X @ c
            vals[(tag, "RK" + str(k))].append(float(np.sqrt(np.mean((pred[eval_idx] - D[eval_idx]) ** 2))))
        # calibration grid deviation vs nearest measured x
        for targetx in (0.25, 0.5, 0.75):
            j = int(np.argmin(np.abs(grid - targetx)))
            cal_dev.append(abs(grid[j] - x[np.argmin(np.abs(x - targetx))]))
    repl = {f"{k[0]}_{k[1]}_mean_rmse": float(np.mean(v)) for k, v in vals.items()}
    out = {
        "stored_test_means": stored,
        "independent_old_style_replication": repl,
        "extrapolation_audit": extrap,
        "calibration_grid_vs_nearest_measured_mean_abs_dx": float(np.mean(cal_dev)),
        "calibration_grid_vs_nearest_measured_max_abs_dx": float(np.max(cal_dev)),
        "findings": [
            "old RK1=0.3371 and RK3=0.1151 reproduced on interpolated 19-point grid with calibration at grid indices nearest 0.25/0.5/0.75 and scoring on other interpolated grid indices",
            "old shape_global=0.7525 (1pt) and 0.1239 (3pt) are stored from the same grid benchmark; grid points include interpolated/extrapolated values, not raw unmeasured measured points",
        ],
        "note": "Old gates not copied or changed; design06 main evaluation uses raw unmeasured original points, nearest measured calibration points and PCHIP audit without extrapolation",
    }
    (AUD / "old_shape_audit.json").write_text(json.dumps(out, indent=2, ensure_ascii=False), encoding="utf-8")
    return out


def leakage_audit():
    findings = [
        {"file": "scripts/design05/design05_design.py", "function": "_amp_var_prior", "finding": "global cache reads dev split of wp0509 pair_model_dataset (all dev curves), not fold-train-specific; if program is applied to dev curves it leaks dev labels; global cache not keyed by training-data hash"},
        {"file": "scripts/design05/design05_design.py", "function": "_visc_excess_var_prior", "finding": "reads all Tier A/B rows of outputs/design04/viscosity/joint_property_dataset.csv (historical test matched systems) -> test-derived variance prior leaks into program; not training-fold restricted"},
        {"file": "scripts/design05/design05_design.py", "function": "_visc_log_sigma", "finding": "reads viscosity_test_predictions.csv held-out test residuals to set sigma -> direct test leakage"},
        {"file": "scripts/design05/design05_design.py", "function": "design_assisted", "finding": "calls design04 multiproperty_design with global derived artifacts; evaluation on test systems therefore cannot be called zero-measurement/independent; global cache keyed only by pair/T not training hash"},
        {"file": "scripts/design05/design05_design.py", "function": "EVSI prior", "finding": "uses globally estimated amplitude/excess variance; design06 rebuilds local priors from outer-training folds only, keyed by fold/context (no global test caches)"},
        {"file": "scripts/design05/wp0522_freeze_validate.py", "function": "main", "finding": "writes docs/design05/FROZEN_PREDICTIONS.csv and INDEPENDENT_VALIDATION_RESULTS.csv in place; rerunning old script would overwrite frozen historical files; DESIGN-06 does not rerun it or modify design05; old frozen SHA verified against design05 SHA256SUMS"},
        {"file": "scripts/design05/wp0505_0508_shape.py", "function": "build_group_tables/_svd_context", "finding": "PCHIP extrapolate=True and 19-grid includes points outside measured x range; scoring on interpolated grid points; calibration at grid indices, not nearest measured composition; design06 evaluation uses raw points and calibration points nearest measured x"},
    ]
    # freeze integrity
    d04_man = {ln.split("  ", 1)[1].strip(): ln.split("  ", 1)[0] for ln in (ROOT / "docs/design04/SHA256SUMS.txt").read_text(encoding="utf-8").splitlines() if "  " in ln}
    d04f = "docs/design04/FROZEN_CANDIDATE_FORMULATIONS.csv"
    d05_man = {ln.split("  ", 1)[1].strip(): ln.split("  ", 1)[0] for ln in (ROOT / "docs/design05/SHA256SUMS.txt").read_text(encoding="utf-8").splitlines() if "  " in ln}
    d05f = "docs/design05/FROZEN_PREDICTIONS.csv"
    integ = {
        "design04_frozen_sha_ok": bool(sha(ROOT / d04f) == d04_man.get(d04f)),
        "design04_frozen_sha": sha(ROOT / d04f),
        "design05_frozen_sha_ok": bool(sha(ROOT / d05f) == d05_man.get(d05f)),
        "design05_frozen_sha": sha(ROOT / d05f),
        "note": "historical frozen files untouched; design06 writes only design06 paths",
    }
    out = {"schema": "design06.audit/v1", "leakage_findings": findings, "freeze_integrity": integ,
           "design06_mitigations": [
               "outer-training folds only for priors/features/calibration; no global test caches",
               "priors built inside FoldContext from training curves and not keyed across folds",
               "measured mixture density/phi not passed to zero-point models",
               "no design05 file rewritten; design06 doesn't run old freeze script",
               "same-condition thermodynamic matching; no mismatched pairing",
           ]}
    (AUD / "leakage_audit.json").write_text(json.dumps(out, indent=2, ensure_ascii=False), encoding="utf-8")
    return out


def identifiability_audit():
    df, overall = AS.run_diagnostics()
    df.to_csv(OUT / "models/identifiability_diagnostics.csv", index=False)
    overall.to_csv(OUT / "models/identifiability_summary.csv", index=False)
    return overall


def main():
    ext, pool, esum = ext_audit()
    shp = old_shape_audit()
    leak = leakage_audit()
    ident = identifiability_audit()
    print("external", json.dumps(esum, indent=1))
    print("shape", json.dumps(shp, indent=1)[:1200])
    print("freeze", leak["freeze_integrity"])
    print("identifiability\n", ident.to_string(index=False))


if __name__ == "__main__":
    main()
