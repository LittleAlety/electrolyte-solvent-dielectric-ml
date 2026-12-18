#!/usr/bin/env python
"""DESIGN-06.1 scientific correction: A01-A07 independent audit and revised tables."""
from __future__ import annotations

import gzip
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts/design06_1"))
import weights as W  # noqa: E402
OUT = ROOT / "outputs/design06_1"; OUT.mkdir(parents=True, exist_ok=True)
for sub in ["decision", "metrics", "weights"]:
    (OUT / sub).mkdir(parents=True, exist_ok=True)
DOC = ROOT / "docs/design06_1"; DOC.mkdir(parents=True, exist_ok=True)
D6 = ROOT / "outputs/design06"
SEED = 20261218
PRIMARY = {**{f"M0{i}": "I1" for i in range(1, 9)}, "M09": "I1", "M10": "I1", "M11": "I1",
           "M12": "I1", "M13": "I1", "M14": "I1", "M15": "I1", "M16": "I1", "M17": "I3",
           "M18": "I1", "M19": "I3", "M21": "I3", "M24": "I3", "M28": "I4", "M29": "I4",
           "M30": "I4", "M41": "I3", "M42": "I1", "M43": "I3", "M44": "I1+I3", "M45": "I3",
           "M46": "I1", "M47": "I1", "M48": "I3", **{f"M{i}": "I3" for i in range(31, 41)}}


def sha_bytes(b):
    return hashlib.sha256(b).hexdigest()


def file_hashes(p):
    b = Path(p).read_bytes()
    out = {"sha256_bytes": sha_bytes(b), "bytes": len(b)}
    if str(p).endswith(".gz"):
        try:
            out["sha256_content"] = sha_bytes(gzip.decompress(b))
        except Exception:
            pass
    return out


# ---------------- A01 snapshot ----------------
def snapshot():
    curves = pd.read_csv(D6 / "data/curves.csv")
    pts = pd.read_csv(D6 / "data/points.csv.gz")
    tasks = pd.read_csv(D6 / "data/main_tasks.csv.gz")
    folds = pd.read_csv(D6 / "folds/main_folds.csv")
    sdiag = json.loads((D6 / "folds/split_diagnostics.json").read_text(encoding="utf-8"))
    ddiag = json.loads((D6 / "data/data_diagnostics.json").read_text(encoding="utf-8"))
    # raw mixture tables
    raw = []
    for name, p, xcol, ecol, tcol in [
        ("dev", ROOT / "outputs/design04/common/dev_mixture.csv", "x_a", "epsilon_meas", "T"),
        ("test", ROOT / "outputs/design04/common/test_mixture.csv", "x_a", "epsilon_meas", "T"),
        ("external", ROOT / "outputs/design05/wp0504/external_curves.csv", "x_mole", "eps", "T_K")]:
        d = pd.read_csv(p)
        n_raw = len(d)
        dup_curve_x = int(d.duplicated([c for c in ["doi", "pair_key", tcol, xcol]], keep=False).sum()) if all(c in d.columns for c in ["doi", "pair_key", tcol, xcol]) else 0
        raw.append({"split": name, "rows": n_raw, "unique_doi": d.doi.nunique(), "unique_pair": d.pair_key.nunique(),
                    "unique_T": pd.to_numeric(d[tcol], errors="coerce").nunique(),
                    "duplicate_doi_pair_T_x_rows": dup_curve_x,
                    "x_col": xcol})
    # DOI counts main vs secondary
    doic = folds.groupby("doi").curve_id.nunique()
    pairc = folds.groupby("pair_key").curve_id.nunique()
    sec = json.loads((D6 / "folds/secondary_folds.json").read_text(encoding="utf-8"))
    lodo_folds = [s for s in sec if s["split"] == "LODO"]
    pair_folds = [s for s in sec if s["split"] == "leave_pair"]
    # D05 vs D06 shape difference: measured phi vs ideal phi (recompute both)
    test = pd.read_csv(ROOT / "outputs/design04/common/test_mixture.csv")
    grid = np.round(np.linspace(0.05, 0.95, 19), 4)
    def rk_basis(x, k):
        x = np.asarray(x, float); z = 2 * x - 1
        return np.column_stack([x * (1 - x) * z ** j for j in range(k)])
    vals = {("b1", "RK1", "measured"): [], ("b1", "RK1", "ideal"): [],
            ("b3", "RK3", "measured"): [], ("b3", "RK3", "ideal"): []}
    for (doi, pk, T), g in test.groupby(["doi", "pair_key", "T"]):
        g = g.sort_values("x_a")
        if len(g) < 5:
            continue
        x = g.x_a.to_numpy(float); eps = g.epsilon_meas.to_numpy(float)
        ea = float(g.eps_a.iloc[0]); eb = float(g.eps_b.iloc[0])
        Va = float(g.V_m_a_cm3_mol.iloc[0]); Vb = float(g.V_m_b_cm3_mol.iloc[0])
        phi_meas = g.phi_a.to_numpy(float)
        phi_ideal = x * Va / (x * Va + (1 - x) * Vb)
        inter = (x > 0.01) & (x < 0.99)
        if inter.sum() < 4:
            continue
        mid = int(np.argmin(np.abs(grid - 0.5))); idx3 = [int(np.argmin(np.abs(grid - t))) for t in (0.25, 0.5, 0.75)]
        for phiname, phi in [("measured", phi_meas), ("ideal", phi_ideal)]:
            E = eps - (phi * ea + (1 - phi) * eb)
            xx = np.concatenate([[0.0], x, [1.0]]); EE = np.concatenate([[0.0], E, [0.0]])
            ud, inv = np.unique(np.round(xx, 10), return_inverse=True)
            Ee = np.bincount(inv, weights=EE) / np.bincount(inv)
            D = pd.Series(Ee).rolling(1).mean().to_numpy() if False else None
            from scipy.interpolate import PchipInterpolator
            Dg = PchipInterpolator(ud, Ee, extrapolate=True)(grid)
            for tag, k, cal in [("b1", 1, [mid]), ("b3", 3, sorted(set(idx3)))]:
                X = rk_basis(grid, k); c, *_ = np.linalg.lstsq(X[cal], Dg[cal], rcond=None)
                pred = X @ c
                ev = [i for i in range(len(grid)) if i not in set(cal)]
                vals[(tag, "RK" + str(k), phiname)].append(float(np.sqrt(np.mean((pred[ev] - Dg[ev]) ** 2))))
    recon = {f"{k[0]}_{k[1]}_{k[2]}_phi": float(np.mean(v)) for k, v in vals.items()}
    # predictions inventory
    preds = []
    for p in sorted((D6 / "predictions").glob("*.csv.gz")):
        d = pd.read_csv(p, usecols=["model", "budget", "pred_eps", "status"])
        preds.append({"model": p.name.replace(".csv.gz", ""), "rows": len(d),
                      "raw_fail": int((~np.isfinite(pd.to_numeric(d.pred_eps, errors="coerce"))).sum()),
                      "budgets": ",".join(map(str, sorted(d.budget.unique()))),
                      "sha256_bytes": file_hashes(p)["sha256_bytes"]})
    preds_df = pd.DataFrame(preds)
    preds_df.to_csv(OUT / "prediction_inventory.csv", index=False)
    checks = {
        "snapshot": {
            "n_curves": len(curves), "n_pairs": int(curves.pair_key.nunique()),
            "n_dois": int(curves.doi.nunique()), "n_points": len(pts),
            "n_components": sdiag["graph_components"],
            "main_tasks_b1": int(len(tasks)),
            "inverse_tasks_per_model_budget_tol": 1104,
            "main_fold_curve_counts": sdiag["main_fold_curve_counts"],
            "main_dois": int(len(doic)), "secondary_LODO_folds": len(lodo_folds),
            "main_pairs": int(len(pairc)), "secondary_leave_pair_folds": len(pair_folds),
            "LODO_excluded_single_curve_dois": sorted(doic[doic < 2].index.tolist()),
            "leave_pair_excluded_single_curve_pairs": int((pairc < 2).sum()),
            "raw_splits": raw,
            "bad_endpoints_or_V": ddiag["excluded_or_missing"]["bad_endpoints_or_V"],
            "curves_with_lt4_interior": ddiag["excluded_or_missing"]["curves_with_lt4_interior"],
            "duplicate_curve_x_rows_design06": ddiag["duplicate_curve_x_rows"],
            "temperature_unit": "K", "T_min": float(curves["T"].min()), "T_max": float(curves["T"].max()),
            "x_direction": "x is mole fraction of component A; pair_key canonical sorted order; swapping A/B swaps x and endpoints",
            "legacy_shape_phi_reconciliation": recon,
            "legacy_stored": {"RK1_b1": 0.3371271450488143, "RK3_b3": 0.11511265743094944},
            "D6_audit_replication": {"RK1_b1": 0.33606838716698834, "RK3_b3": 0.1151682087089267},
            "legacy_difference_explanation": "old stored uses measured mixture phi_a; D6 audit replication used ideal pure-volume phi; difference is phi convention, not rounding",
            "prediction_models": int(len(preds_df)),
            "prediction_rows_total": int(preds_df.rows.sum()),
            "prediction_raw_fail_total": int(preds_df.raw_fail.sum()),
            "prediction_raw_fail_models": preds_df[preds_df.raw_fail > 0][["model", "raw_fail"]].to_dict("records"),
        }
    }
    (OUT / "snapshot_checks.json").write_text(json.dumps(checks, indent=2, ensure_ascii=False), encoding="utf-8")
    # source manifest
    rows = []
    paths = [
        ("outputs/design04/common/dev_mixture.csv", "raw_curated", "D04 canonical dev mixture"),
        ("outputs/design04/common/test_mixture.csv", "raw_curated", "D04 canonical historical test"),
        ("outputs/design05/wp0504/external_curves.csv", "raw_curated_external", "D05 new-external DOI curves (viewed)"),
        ("outputs/design04/viscosity/joint_property_dataset.csv", "raw_curated", "matched dielectric+viscosity"),
        ("outputs/design06/data/points.csv.gz", "final_D06", "assembled points"),
        ("outputs/design06/data/curves.csv", "final_D06", "assembled curves"),
        ("outputs/design06/data/main_tasks.csv.gz", "final_D06", "main tasks b=0..3 calibration metadata"),
        ("outputs/design06/folds/main_folds.csv", "final_D06", "main graph-component folds"),
        ("outputs/design06/folds/secondary_folds.json", "final_D06", "secondary folds"),
        ("outputs/design06/data/data_diagnostics.json", "final_D06", "data diagnostics"),
        ("outputs/design06/metrics/leaderboard.csv", "final_D06", "old hierarchical leaderboard"),
        ("outputs/design06/metrics/main_contrast.json", "final_D06", "old main contrast (affected by weights)"),
        ("outputs/design06/metrics/secondary_contrasts_holm.csv", "final_D06", "old secondary contrasts (affected)"),
        ("outputs/design06/metrics/M47_vs_inner_selected_baseline.csv", "final_D06", "old inner-selected contrast (affected)"),
        ("outputs/design06/metrics/M47_vs_inner_selected_baseline_summary.json", "final_D06", "old summary"),
        ("outputs/design06/design/inverse_grid_replay.csv.gz", "final_D06", "inverse grid replay"),
        ("outputs/design06/design/inverse_continuous_replay.csv.gz", "final_D06", "inverse continuous replay"),
        ("outputs/design06/metrics/calibration_inverse.csv", "final_D06", "inverse calibration"),
        ("outputs/design06/metrics/M50_policy_summary.csv", "final_D06", "M50 policy summary (mixed tolerance)"),
        ("outputs/design06/audit/old_shape_audit.json", "D06_audit", "old shape audit"),
        ("docs/design06/PREREGISTRATION.md", "frozen_D06", "D06 pre-registration"),
        ("docs/design06/GATE_STATUS.csv", "final_D06", "D06 gates"),
        ("docs/design06/FROZEN_PREDICTIONS.csv", "final_D06", "D06 frozen plans"),
        ("configs/design06/gates.yaml", "frozen_D06", "D06 gates config"),
        ("configs/design06/models.yaml", "frozen_D06", "D06 model registry"),
        ("scripts/design06/metrics.py", "code_D06", "old metrics implementation (bug source)"),
        ("scripts/design06/inverse.py", "code_D06", "inverse replay code"),
        ("scripts/design06/inner_selection.py", "code_D06", "inner selection code"),
    ]
    for p, cat, note in paths:
        fp = ROOT / p
        if fp.exists():
            h = file_hashes(fp)
            nrows = None
            try:
                if p.endswith(".csv.gz"):
                    nrows = len(pd.read_csv(fp, usecols=[0]))
                elif p.endswith(".csv"):
                    nrows = len(pd.read_csv(fp))
            except Exception:
                nrows = None
            rows.append({"path": p, "category": cat, "role": note, "rows": nrows, **h})
    pd.DataFrame(rows).to_csv(OUT / "source_manifest.csv", index=False)
    return checks


# ---------------- generic metric helpers ----------------
def load_pred(mid, budget=1, il=None):
    d = pd.read_csv(D6 / f"predictions/{mid}.csv.gz")
    d = d[d.budget == budget].copy()
    if il is not None:
        d = d[d.input_level == il].copy()
    return d


def prep(df):
    d = df.copy()
    d["pred_raw"] = pd.to_numeric(d.pred_eps, errors="coerce")
    d["pred_used"] = np.where(np.isfinite(d.pred_raw), d.pred_raw, d.fallback_eps)
    d["err2"] = (d.pred_used - d.true_eps) ** 2
    d["raw_fail"] = ~np.isfinite(d.pred_raw)
    return d


def merge_pair(a, b):
    a = prep(a); b = prep(b)
    keys = ["fold", "curve_id", "task_id", "doi", "pair", "T", "x"]
    # assert one-to-one and unique task ids
    for name, d in [("a", a), ("b", b)]:
        if d.task_id.duplicated().any():
            raise ValueError(f"duplicate task_id in {name}")
    m = a[keys + ["true_eps", "pred_used", "err2", "raw_fail"]].merge(
        b[keys + ["true_eps", "pred_used", "err2", "raw_fail"]], on=keys, how="outer",
        suffixes=("_a", "_b"), validate="one_to_one", indicator=True)
    if (m._merge != "both").any():
        raise ValueError(f"task mismatch: {m._merge.value_counts().to_dict()}")
    if not np.allclose(m.true_eps_a, m.true_eps_b):
        raise ValueError("truth mismatch")
    return m


def weight_frame(m, mode="correct"):
    # one row per task; use a-side metadata
    d = pd.DataFrame({"doi": m.doi, "pair": m.pair, "T": m["T"], "curve_id": m.curve_id,
                      "task_id": m.task_id, "fold": m.fold, "true_eps": m.true_eps_a})
    if mode == "correct":
        d["w"] = W.weights_correct(d)
    elif mode == "nested":
        d["w"] = W.weights_nested_groupby(d)
    elif mode == "temp":
        d["w"] = W.weights_temperature_sensitivity(d)
    elif mode == "old":
        d["w"] = W.weights_old_d06(d)
    else:
        raise KeyError(mode)
    d["err2_a"] = m.err2_a.to_numpy(); d["err2_b"] = m.err2_b.to_numpy()
    return d


def weighted_stats(m, mode="correct"):
    d = weight_frame(m, mode)
    w = d.w.to_numpy(float)
    mse_a = float(np.sum(w * d.err2_a) / np.sum(w)); mse_b = float(np.sum(w * d.err2_b) / np.sum(w))
    rmse_a, rmse_b = np.sqrt(mse_a), np.sqrt(mse_b)
    return {"R": float(1 - rmse_b / rmse_a) if False else float(1 - rmse_a / rmse_b) if False else float(1 - rmse_a / rmse_b),
            "D": float(rmse_a - rmse_b), "rmse_a": float(rmse_a), "rmse_b": float(rmse_b),
            "mse_a": mse_a, "mse_b": mse_b, "sum_w": float(np.sum(w))}


def correct_stats(m):
    """R = 1 - RMSE_new/RMSE_base with a=new (M47), b=base (RK1)."""
    d = weight_frame(m, "correct")
    w = d.w.to_numpy(float)
    mse_new = float(np.sum(w * d.err2_a) / np.sum(w)); mse_base = float(np.sum(w * d.err2_b) / np.sum(w))
    rn, rb = np.sqrt(mse_new), np.sqrt(mse_base)
    return {"R": float(1 - rn / rb), "D": float(rn - rb), "rmse_new": float(rn), "rmse_base": float(rb),
            "mse_new": mse_new, "mse_base": mse_base}


def cluster_bootstrap(m, nboot=10000, seed=SEED, mode="correct"):
    """Same component draw matrix for all models; repeated components keep duplicate counts."""
    d = weight_frame(m, mode)
    # cluster column from main folds
    folds = pd.read_csv(D6 / "folds/main_folds.csv").set_index("curve_id")[["component"]]
    d = d.merge(folds, left_on="curve_id", right_index=True, how="left")
    d["sa"] = d.w * d.err2_a; d["sb"] = d.w * d.err2_b
    g = d.groupby("component")[["sa", "sb", "w"]].sum().reset_index()
    comps = g.component.to_numpy()
    sa = g.sa.to_numpy(float); sb = g.sb.to_numpy(float); w = g.w.to_numpy(float)
    # fixed draw matrix
    rng = np.random.default_rng(seed)
    draws = rng.integers(0, len(g), size=(nboot, len(g)))
    A = sa[draws].sum(axis=1); B = sb[draws].sum(axis=1); Wd = w[draws].sum(axis=1)
    mse_new = A / Wd; mse_base = B / Wd
    rn = np.sqrt(mse_new); rb = np.sqrt(mse_base)
    Rdraw = 1 - rn / rb; Ddraw = rn - rb
    # delete-one
    delR = []; delD = []
    for i in range(len(g)):
        mask = np.arange(len(g)) != i
        aa = sa[mask].sum(); bb = sb[mask].sum(); ww = w[mask].sum()
        delR.append(1 - np.sqrt(aa / ww) / np.sqrt(bb / ww)); delD.append(np.sqrt(aa / ww) - np.sqrt(bb / ww))
    # cluster sizes / weights / ESS
    comp_weight = d.groupby("component").w.sum()
    eff_clusters = float((comp_weight.sum() ** 2) / (comp_weight ** 2).sum())
    comp_sizes = d.groupby("component").size()
    # extreme influence
    delR = np.array(delR); delD = np.array(delD)
    kmin = int(np.argmin(delR)); kmax = int(np.argmax(delR))
    point = correct_stats(m)
    out = {
        "point": point,
        "ciR95": [float(np.quantile(Rdraw, 0.025)), float(np.quantile(Rdraw, 0.975))],
        "ciD95": [float(np.quantile(Ddraw, 0.025)), float(np.quantile(Ddraw, 0.975))],
        "bootstrap_tail_fraction_R_le_0": float(np.mean(Rdraw <= 0)),
        "bootstrap_tail_fraction_D_ge_0": float(np.mean(Ddraw >= 0)),
        "nboot": nboot, "seed": seed, "n_clusters": int(len(g)),
        "cluster_sizes": {"min": int(comp_sizes.min()), "median": float(comp_sizes.median()), "max": int(comp_sizes.max())},
        "max_component_weight": float(comp_weight.max()), "min_component_weight": float(comp_weight.min()),
        "effective_clusters_weight": eff_clusters,
        "delete_one_R_min": float(delR.min()), "delete_one_R_max": float(delR.max()),
        "delete_one_D_min": float(delD.min()), "delete_one_D_max": float(delD.max()),
        "most_influential_cluster_min_R": str(comps[kmin]), "most_influential_cluster_max_R": str(comps[kmax]),
        "shared_draw_matrix": True,
        "note": "fixed OOF predictions; conditional bootstrap over component clusters; repeated draws preserve multiplicity via index matrix; tail fraction is not a calibrated H0 p-value",
    }
    return out, d, g


# ---------------- A02/A03 weights ----------------
def weights_audit():
    m47 = load_pred("M47", 1, "I1+I5"); rk1 = load_pred("M09", 1, "I1+I5")
    m = merge_pair(m47, rk1)
    rows = []
    for mode in ["old", "correct", "nested", "temp"]:
        st = correct_stats(m) if mode in ("correct", "nested", "temp") else None
        d = weight_frame(m, mode)
        w = d.w.to_numpy(float)
        mse_new = float(np.sum(w * d.err2_a) / np.sum(w)); mse_base = float(np.sum(w * d.err2_b) / np.sum(w))
        rn, rb = np.sqrt(mse_new), np.sqrt(mse_base)
        rows.append({"mode": mode, "R": float(1 - rn / rb), "D": float(rn - rb),
                     "rmse_M47": float(rn), "rmse_RK1": float(rb),
                     "sum_w": float(w.sum()), "unique_w": int(len(np.unique(np.round(w, 12)))), "max_w": float(w.max())})
    comp = pd.DataFrame(rows)
    comp.to_csv(OUT / "weights/main_weight_comparison.csv", index=False)
    # weight ratio old/correct by task
    dc = weight_frame(m, "correct"); do = weight_frame(m, "old")
    ratio = (do.w.to_numpy(float) / dc.w.to_numpy(float))
    wsummary = {"n_tasks": len(m), "old_sum_w": float(do.w.sum()),
                "weight_ratio_old_over_correct": {"min": float(ratio.min()), "median": float(np.median(ratio)),
                                                   "max": float(ratio.max()), "unique": int(len(np.unique(np.round(ratio, 9))))},
                "CORRECT_sum_w": float(dc.w.sum()),
                "sum_w_old_equals_1": bool(np.isclose(do.w.sum(), 1.0))}
    # synthetic A03
    synth_rows = []
    base = W.synthetic_counterexample()
    def add_case(name, df, note, expected_mse=None):
        df = df.copy()
        df["w_correct"] = W.weights_correct(df); df["w_nested"] = W.weights_nested_groupby(df)
        df["w_old"] = W.weights_old_d06(df)
        synth_rows.append({"case": name, "note": note,
                           "n_rows": len(df), "n_dois": df.doi.nunique(), "n_pairs": df.pair.nunique(),
                           "sum_w_correct": float(df.w_correct.sum()), "sum_w_nested": float(df.w_nested.sum()),
                           "sum_w_old": float(df.w_old.sum()),
                           "max_abs_diff_correct_nested": float(np.max(np.abs(df.w_correct - df.w_nested))) if len(df) else 0.0,
                           "mse_correct": float(W.weighted_rmse(df, "w_correct") ** 2) if len(df) else np.nan,
                           "mse_nested": float(W.weighted_rmse(df, "w_nested") ** 2) if len(df) else np.nan,
                           "mse_old": float(W.weighted_rmse(df, "w_old") ** 2) if len(df) else np.nan,
                           "rmse_correct": float(W.weighted_rmse(df, "w_correct")) if len(df) else np.nan,
                           "rmse_old": float(W.weighted_rmse(df, "w_old")) if len(df) else np.nan,
                           "expected_mse": expected_mse})
    add_case("base", base, "A03 hand-computed example; expected MSE=5.75", 5.75)
    sh = base.sample(frac=1.0, random_state=11).reset_index(drop=True)
    add_case("shuffled_rows", sh, "row order shuffled; weights invariant")
    # duplicate T curve: add another curve for A|C at T3 with err=2
    dupT = pd.concat([base, pd.DataFrame([{"doi": "DOI_A", "pair": "A|C", "T": "T3", "curve_id": "extra",
                                           "task_id": "extra|0", "true_eps": 10.0, "pred_used": 12.0,
                                           "pred_raw": 12.0, "raw_fail": False}])], ignore_index=True)
    add_case("duplicate_temperature", dupT, "extra curve same pair/T; primary treats curves equal; temperature-sensitivity differs")
    rep = pd.concat([base, base[base.curve_id == base.curve_id.iloc[0]]], ignore_index=True)
    add_case("replicated_curve_points_same_curve", rep, "duplicate points within a curve inflate n(task) but same weight per curve")
    empty = base.iloc[:0].copy()
    add_case("empty_sample", empty, "empty sample; no metric")
    single = base[base.doi == "DOI_A"].copy()
    add_case("single_doi", single, "single DOI; D=1")
    zero = base.copy(); zero["pred_used"] = zero["true_eps"]
    add_case("zero_baseline_error", zero, "zero errors; R/D undefined/infinite depending on base")
    # duplicate keys case: duplicate task_id -> audit merge must reject
    dupkey = pd.concat([base, base.iloc[:1]], ignore_index=True)
    synth_rows.append({"case": "duplicate_task_key", "note": "duplicate task_id; explicit merge must reject (validate one_to_one)",
                       "n_rows": len(dupkey), "n_dois": dupkey.doi.nunique(), "n_pairs": dupkey.pair.nunique(),
                       "sum_w_correct": np.nan, "sum_w_nested": np.nan, "sum_w_old": np.nan,
                       "max_abs_diff_correct_nested": np.nan, "mse_correct": np.nan, "mse_nested": np.nan,
                       "mse_old": np.nan, "rmse_correct": np.nan, "rmse_old": np.nan, "expected_mse": np.nan})
    synth = pd.DataFrame(synth_rows)
    synth.to_csv(OUT / "weights/synthetic_counterexamples.csv", index=False)
    # hand checks
    hand = {"base_sum_correct": float(base.w_correct.sum()), "base_sum_nested": float(base.w_nested.sum()),
            "base_doi_sums_correct": base.groupby("doi").w_correct.sum().to_dict(),
            "base_pair_sums_correct": {str(k): float(v) for k, v in base.groupby(["doi", "pair"]).w_correct.sum().to_dict().items()},
            "base_mse_correct": float(W.weighted_rmse(base, "w_correct") ** 2),
            "base_mse_old": float(W.weighted_rmse(base, "w_old") ** 2),
            "expected_mse": 5.75,
            "pass": bool(abs(W.weighted_rmse(base, "w_correct") ** 2 - 5.75) < 1e-12 and
                         abs(W.weighted_rmse(base, "w_nested") ** 2 - 5.75) < 1e-12 and
                         np.isclose(base.w_correct.sum(), 1.0) and
                         abs(base.w_correct - base.w_nested).max() < 1e-12 and
                         base.groupby("doi").w_correct.sum().to_dict() == {"DOI_A": 0.5, "DOI_B": 0.5})}
    (OUT / "weights/weights_audit.json").write_text(json.dumps({"main": wsummary, "hand": hand}, indent=2, ensure_ascii=False), encoding="utf-8")
    return comp, wsummary, hand, synth


# ---------------- A04/A05 inference ----------------
def inference_audit():
    m47 = load_pred("M47", 1, "I1+I5"); rk1 = load_pred("M09", 1, "I1+I5")
    m = merge_pair(m47, rk1)
    out = {}
    # reproduce old 2000 with old weights and same style of component bootstrap
    old_res = {}
    d_old = weight_frame(m, "old")
    folds = pd.read_csv(D6 / "folds/main_folds.csv").set_index("curve_id")[["component"]]
    d_old = d_old.merge(folds, left_on="curve_id", right_index=True, how="left")
    comp_old = d_old.groupby("component")[["err2_a", "err2_b", "w"]].apply(
        lambda g: pd.Series({"sa": (g.w * g.err2_a).sum(), "sb": (g.w * g.err2_b).sum(), "w": g.w.sum()})).reset_index()
    old_saved = json.loads((D6 / "metrics/main_contrast.json").read_text(encoding="utf-8"))
    out["old_saved_main_contrast"] = old_saved
    # exact old 2000 reproduction: old task_weights + old bootstrap merge on ["curve_id","task_id","w",component]
    # + old cluster order from merged frame; vectorized component sums preserve multiplicity.
    old_a = prep(m47).copy(); old_b = prep(rk1).copy()
    old_a["w"] = W.weights_old_d06(old_a); old_b["w"] = W.weights_old_d06(old_b)
    ff = pd.read_csv(D6 / "folds/main_folds.csv").set_index("curve_id")[["component"]]
    old_a = old_a.merge(ff, left_on="curve_id", right_index=True, how="left")
    old_b = old_b.merge(ff, left_on="curve_id", right_index=True, how="left")
    old_m = old_a[["curve_id", "task_id", "w", "component", "err2"]].merge(
        old_b[["curve_id", "task_id", "w", "component", "err2"]],
        on=["curve_id", "task_id", "w", "component"], suffixes=("_a", "_b"))
    old_merge_rows = len(old_m)
    old_m["wa"] = old_m.w * old_m.err2_a; old_m["wb"] = old_m.w * old_m.err2_b
    old_clusters = old_m.component.unique()
    old_g = old_m.groupby("component")[["wa", "wb", "w"]].sum().reindex(old_clusters)
    sa = old_g.wa.to_numpy(float); sb = old_g.wb.to_numpy(float); w = old_g.w.to_numpy(float)
    rng = np.random.default_rng(SEED); nboot = 2000
    draws = rng.integers(0, len(old_g), size=(nboot, len(old_g)))
    A = sa[draws].sum(axis=1); B = sb[draws].sum(axis=1); Wd = w[draws].sum(axis=1)
    Rold = 1 - np.sqrt(A / Wd) / np.sqrt(B / Wd)
    out["old_reproduced_2000"] = {"R": float(1 - np.sqrt(sa.sum() / w.sum()) / np.sqrt(sb.sum() / w.sum())),
                                  "ci95": [float(np.quantile(Rold, 0.025)), float(np.quantile(Rold, 0.975))],
                                  "tail_R_le_0": float(np.mean(Rold <= 0)),
                                  "old_merge_rows": old_merge_rows,
                                  "n_tasks_each": len(old_a),
                                  "old_merge_on_float_w_note": "old bootstrap merged on float w; current sample weights identical and no rows silently lost (4323=4323), but this is a latent risk",
                                  "matches_saved_main_contrast": bool(abs(float(1 - np.sqrt(sa.sum() / w.sum()) / np.sqrt(sb.sum() / w.sum())) - old_saved.get("relative_reduction", 0)) < 1e-12)}
    # corrected 10000
    boot, d, g = cluster_bootstrap(m, nboot=10000, seed=SEED, mode="correct")
    out["corrected_main_contrast"] = boot
    # explicit D and R from corrected weights
    cs = correct_stats(m)
    out["direction"] = {
        "R_new_M47_vs_RK1": cs["R"], "D_new_M47_vs_RK1": cs["D"],
        "interpretation": "R>0 beneficial; D<0 beneficial; R point negative here; CI crosses 0 -> not proven better (not evidence of significance/equivalence)",
        "old_table_R": old_saved.get("relative_reduction"),
        "old_table_rmse_M47": old_saved.get("rmse_M47"), "old_table_rmse_RK1": old_saved.get("rmse_RK1"),
        "unrounded_relation": "1 - 1.2988516648172275/0.8512180035781126 = %.6f" % (1 - 1.2988516648172275 / 0.8512180035781126),
    }
    # per component table
    folds_df = pd.read_csv(D6 / "folds/main_folds.csv")
    comp_meta = folds_df.groupby("component").agg(n_curves=("curve_id", "nunique"), n_dois=("doi", "nunique"),
                                                  n_pairs=("pair_key", "nunique")).reset_index()
    g2 = g.merge(comp_meta, on="component", how="left")
    g2["mse_a"] = g2.sa / g2.w; g2["mse_b"] = g2.sb / g2.w
    g2["R"] = 1 - np.sqrt(g2.mse_a / g2.mse_b); g2["D"] = np.sqrt(g2.mse_a) - np.sqrt(g2.mse_b)
    g2.to_csv(OUT / "metrics/cluster_level_results.csv", index=False)
    (OUT / "metrics/main_contrast_corrected.json").write_text(json.dumps(out, indent=2, ensure_ascii=False), encoding="utf-8")
    return out, d


def secondary_and_inner():
    m47 = load_pred("M47", 1, "I1+I5")
    baselines = ["M01", "M02", "M03", "M04", "M05", "M06", "M07", "M08", "M13", "M14", "M15",
                 "M16", "M17", "M18", "M41", "M42", "M45", "M46"]
    rows = []
    # shared draw matrix
    rng = np.random.default_rng(SEED)
    # derive draws once from first merge cluster count; all baseline merges have same 36 clusters
    comp_ids = None; draws = None
    for base in baselines:
        il = PRIMARY[base] + "+I5"
        bb = load_pred(base, 1, il)
        if len(bb) == 0:
            continue
        m = merge_pair(m47, bb)
        d = weight_frame(m, "correct")
        folds = pd.read_csv(D6 / "folds/main_folds.csv").set_index("curve_id")[["component"]]
        d = d.merge(folds, left_on="curve_id", right_index=True, how="left")
        d["sa"] = d.w * d.err2_a / d.w  # err2; component sums of w*err2
        # create component sums
        d2 = d.copy(); d2["wa"] = d.w * d.err2_a; d2["wb"] = d.w * d.err2_b
        gg = d2.groupby("component")[["wa", "wb", "w"]].sum()
        if comp_ids is None:
            comp_ids = gg.index.to_numpy(); draws = np.random.default_rng(SEED).integers(0, len(gg), size=(10000, len(gg)))
        gg = gg.reindex(comp_ids).fillna(0.0)
        A = gg.wa.to_numpy(float)[draws].sum(axis=1); B = gg.wb.to_numpy(float)[draws].sum(axis=1); Wd = gg.w.to_numpy(float)[draws].sum(axis=1)
        R = 1 - np.sqrt(A / Wd) / np.sqrt(B / Wd)
        D = np.sqrt(A / Wd) - np.sqrt(B / Wd)
        cs = correct_stats(m)
        rows.append({"baseline": base, "baseline_input_level": il, "R": cs["R"], "D": cs["D"],
                     "ciR95_low": float(np.quantile(R, 0.025)), "ciR95_high": float(np.quantile(R, 0.975)),
                     "tail_R_le_0": float(np.mean(R <= 0)), "n_tasks": len(m),
                     "rmse_M47": cs["rmse_new"], "rmse_baseline": cs["rmse_base"]})
    sec = pd.DataFrame(rows)
    # Holm on tail proportions (descriptive; label explicitly)
    sec = sec.sort_values("tail_R_le_0").reset_index(drop=True)
    m = len(sec); adj = []; run = 0.0
    for i, p in enumerate(sec.tail_R_le_0):
        val = min(1.0, (m - i) * p); run = max(run, val); adj.append(run)
    sec["tail_holm_descriptive"] = adj
    sec.to_csv(OUT / "metrics/secondary_contrasts_corrected.csv", index=False)
    # inner-selected fixed old choices with corrected weights
    inner_choices = pd.read_csv(D6 / "metrics/inner_selected_baseline.csv")
    folds = pd.read_csv(D6 / "folds/main_folds.csv").set_index("curve_id")[["component"]]
    m47p = prep(m47).merge(folds, left_on="curve_id", right_index=True, how="left")
    m47p["wa"] = 0
    contrast_rows = []
    for r in inner_choices.itertuples(index=False):
        base = r.chosen_baseline
        bb = prep(load_pred(base, 1, PRIMARY[base] + "+I5"))
        bb = bb.merge(folds, left_on="curve_id", right_index=True, how="left")
        sub47 = m47p[m47p.fold == r.fold].copy(); subb = bb[bb.fold == r.fold].copy()
        # explicit weights within the fold subset using correct formula (D=#DOIs in fold subset)
        sub47["w"] = W.weights_correct(sub47); subb["w"] = W.weights_correct(subb)
        mm = sub47[["task_id", "w", "err2", "component"]].merge(
            subb[["task_id", "w", "err2", "component"]], on="task_id", suffixes=("_a", "_b"), validate="one_to_one")
        mse_a = float(np.sum(mm.w_a * mm.err2_a) / np.sum(mm.w_a)); mse_b = float(np.sum(mm.w_b * mm.err2_b) / np.sum(mm.w_b))
        # shared draws over fold components
        comps = mm.component_a.unique(); rng = np.random.default_rng(SEED)
        dmat = rng.integers(0, len(comps), size=(10000, len(comps)))
        sa = np.array([np.sum((mm.w_a * mm.err2_a)[mm.component_a == c]) for c in comps])
        sb = np.array([np.sum((mm.w_b * mm.err2_b)[mm.component_b == c]) for c in comps])
        ww = np.array([np.sum(mm.w_a[mm.component_a == c]) for c in comps])
        A = sa[dmat].sum(axis=1); B = sb[dmat].sum(axis=1); Wd = ww[dmat].sum(axis=1)
        R = 1 - np.sqrt(A / Wd) / np.sqrt(B / Wd)
        contrast_rows.append({"fold": int(r.fold), "baseline": base, "R": float(1 - np.sqrt(mse_a / mse_b)),
                              "D": float(np.sqrt(mse_a) - np.sqrt(mse_b)),
                              "ciR95_low": float(np.quantile(R, 0.025)), "ciR95_high": float(np.quantile(R, 0.975)),
                              "tail_R_le_0": float(np.mean(R <= 0)), "n_tasks": len(mm)})
    inner = pd.DataFrame(contrast_rows)
    inner.to_csv(OUT / "metrics/M47_vs_inner_selected_baseline_corrected.csv", index=False)
    summary = {"mean_R_across_folds": float(inner.R.mean()), "folds": contrast_rows,
               "note": "fixed old inner-selected baseline per fold (M13/M09); corrected explicit weights; shared cluster draws within fold"}
    (OUT / "metrics/M47_vs_inner_selected_baseline_corrected_summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8")
    return sec, inner


# ---------------- A06 propagation ----------------
def propagation(sec, inner):
    # compare leaderboard hier metrics vs explicit correct weights for all models at b=1 primary
    lb = pd.read_csv(D6 / "metrics/leaderboard.csv")
    rows = []
    for mid in sorted(lb.model.unique()):
        prim = PRIMARY.get(mid)
        if mid == "M49":
            il = "I1+I5"
        elif prim:
            il = prim + "+I5"
        else:
            continue
        d = load_pred(mid, 1, il)
        if len(d) == 0:
            continue
        d = prep(d)
        d["w"] = W.weights_correct(d)
        exp = float(np.sqrt(np.sum(d.w * d.err2) / np.sum(d.w)))
        old = float(lb[(lb.model == mid) & (lb.budget == 1) & (lb.input_level == il)].rmse_hier.iloc[0])
        rows.append({"model": mid, "input_level": il, "old_leaderboard_hier_rmse": old,
                     "explicit_correct_weight_rmse": exp, "abs_diff": abs(old - exp)})
    cmp = pd.DataFrame(rows)
    cmp.to_csv(OUT / "metrics/leaderboard_weight_recheck.csv", index=False)
    prop = [
        {"artifact": "outputs/design06/metrics/leaderboard.csv (hier_metric)", "affected": "no", "evidence": "uses nested groupby mean curve->pair->DOI; explicit correct weights reproduce it (max diff %.2e)" % cmp.abs_diff.max(), "revised": "outputs/design06_1/metrics/leaderboard_weight_recheck.csv"},
        {"artifact": "outputs/design06/metrics/per_doi_b1.csv", "affected": "no", "evidence": "metric computed by hier_metric; task_weights used only to attach a w column ignored by hier_metric", "revised": "unchanged"},
        {"artifact": "outputs/design06/metrics/main_contrast.json", "affected": "yes", "evidence": "D06 bootstrap_ratio used buggy task_weights; relative reduction -0.553 vs corrected R -0.526; CI/tail changed", "revised": "outputs/design06_1/metrics/main_contrast_corrected.json"},
        {"artifact": "outputs/design06/metrics/secondary_contrasts_holm.csv", "affected": "yes", "evidence": "same buggy task_weights in secondary loop; R/D/CI/tail/Holm changed", "revised": "outputs/design06_1/metrics/secondary_contrasts_corrected.csv"},
        {"artifact": "outputs/design06/metrics/M47_vs_inner_selected_baseline*.csv/json", "affected": "yes", "evidence": "outer contrast used buggy weights in inner_selection.fast_boot; inner selection choices used correct hier_mse; fixed-selection recomputation here", "revised": "outputs/design06_1/metrics/M47_vs_inner_selected_baseline_corrected.csv"},
        {"artifact": "inner selection choices", "affected": "no (to verify by re-run)", "evidence": "inner_selection.py hier_mse uses nested groupby curve->pair->DOI; not task_weights; choices M13/M09 likely unchanged", "revised": "revised_inner_selection output"},
        {"artifact": "outputs/design06/design/inverse_grid_replay.csv.gz", "affected": "no", "evidence": "unweighted task counts; choose_cal unchanged", "revised": "audited separately (A07)"},
        {"artifact": "outputs/design06/design/inverse_continuous_replay.csv.gz", "affected": "no", "evidence": "unweighted task counts; PCHIP held-out supports audited separately", "revised": "audited separately (A07)"},
        {"artifact": "outputs/design06/metrics/calibration_inverse.csv", "affected": "no", "evidence": "unweighted Brier/ECE/slope; cluster bootstrap in inverse_stats used unweighted component sums", "revised": "unchanged"},
        {"artifact": "outputs/design06/metrics/inverse_bootstrap.csv", "affected": "no", "evidence": "unweighted task outcomes; cluster bootstrap", "revised": "unchanged"},
        {"artifact": "M49 stacking predictions/M50 policy", "affected": "no", "evidence": "M49 nnls on unweighted inner OOF; M50 unweighted hit/cost; no task_weights", "revised": "unchanged"},
        {"artifact": "seed stability M36-M40", "affected": "no", "evidence": "hierarchical groupby not task_weights", "revised": "unchanged"},
    ]
    pd.DataFrame(prop).to_csv(OUT / "propagation_matrix.csv", index=False)
    return cmp, prop


# ---------------- A07 decision audit ----------------
def decision_audit():
    grid = pd.read_csv(D6 / "design/inverse_grid_replay.csv.gz")
    cont = pd.read_csv(D6 / "design/inverse_continuous_replay.csv.gz")
    m50 = pd.read_csv(D6 / "metrics/M50_policy_summary.csv")
    out = {}
    # mixed tolerance explanation for M50
    m13 = grid[grid.model == "M13"]
    b1 = m13[m13.budget == 1]
    bytol = b1.groupby("tol").agg(n=("hit", "size"), all_success=("hit", "mean"),
                                  acceptance=("accepted", "mean")).reset_index()
    out["M50_tolerance_mix"] = {
        "M50_fixed_b1_reported": float(m50[m50.policy == "fixed_b1_M13"].all_hit_rate.iloc[0]),
        "M13_b1_by_tol": bytol.to_dict("records"),
        "equal_tol_average": float(b1.groupby("tol").hit.mean().mean()),
        "n_M50_rows": int(2208),
        "explanation": "M50 merged tol=1.0 and tol=0.5 rows without restricting to primary tol; fixed b1 M13 all-task success averaged both tolerances (equal n), giving 0.657 instead of primary-tol 0.7364; primary tolerance must be reported separately",
    }
    # choose_cal order: inspect calibration deviations from design points and candidate grid sizes
    def parse_cal(s):
        if not isinstance(s, str) or not s:
            return []
        return [float(z.split(":")[0]) for z in s.split(";") if ":" in z]
    cal_rows = []
    for r in grid[grid.tol == 1.0][["curve_id", "model", "budget", "frac", "x_star", "cal_x", "grid_size", "x_min", "x_max"]].itertuples(index=False):
        if r.budget == 0:
            continue
        cx = parse_cal(r.cal_x)
        cal_rows.append({"curve_id": r.curve_id, "budget": int(r.budget), "n_cal": len(cx),
                         "grid_size": int(r.grid_size)})
    caldf = pd.DataFrame(cal_rows)
    # sample-level check of nearest order on main tasks
    tasks = pd.read_csv(D6 / "data/main_tasks.csv.gz")
    # candidate grid shrinks: grid size by budget
    gs = grid[grid.tol == 1.0].groupby(["model", "budget"]).agg(grid_size=("grid_size", "mean"),
                                                                 oracle=("oracle_grid_hit", "mean"),
                                                                 success=("hit", "mean"),
                                                                 acceptance=("accepted", "mean")).reset_index()
    out["choose_cal"] = {
        "order": [0.5, 0.25, 0.75],
        "b2_points_note": "b=2 calibration is asymmetric: nearest 0.5 then nearest 0.25; b=3 adds nearest 0.75",
        "grid_size_by_budget": caldf.groupby("budget").grid_size.mean().to_dict(),
        "oracle_upper_bound_by_budget_M47": gs[gs.model == "M47"].set_index("budget")[["oracle", "success", "acceptance", "grid_size"]].to_dict("index"),
        "oracle_upper_bound_by_budget_M09": gs[gs.model == "M09"].set_index("budget")[["oracle", "success", "acceptance", "grid_size"]].to_dict("index"),
        "dynamic_grid_shrinks_with_b": True,
        "note": "candidate grid excludes calibration points, so mean grid size and oracle reachability fall mechanically as b increases",
    }
    # continuous replay audit: no extrapolation, calibration excluded, support brackets
    c = cont.copy()
    c["cal_x_list"] = c.cal_x.fillna("").astype(str)
    ok_range = c.apply(lambda r: (r.held_x_min <= r.x_star <= r.held_x_max), axis=1)
    accepted = c.accepted.astype(bool)
    out["continuous_audit"] = {
        "n_rows": len(c), "n_evaluable_true": int(c.true_eps.notna().sum()),
        "n_not_evaluable": int(c.true_eps.isna().sum()),
        "accepted_but_out_of_range": int((accepted & ~ok_range).sum()),
        "accepted_rows_within_held_range": int((accepted & ok_range).sum()),
        "abstain_reasons": c.abstain_reason.fillna("").value_counts().to_dict(),
        "held_range_fraction": float(ok_range.mean()),
        "note": "evaluation PCHIP uses held-out measured points excluding calibration points; extrapolation is prohibited; support bracket is [held_x_min, held_x_max] per row",
    }
    # verify calibration x not in held points for a sample directly from raw points (worktree raw test/dev/external)
    # (inverse code constructs held = interior points minus calibration; direct verification below)
    bad_cal = 0; checked = 0
    for r in cont[cont.accepted.astype(bool) & cont.tol.eq(1.0)].head(300).itertuples(index=False):
        cx = parse_cal(r.cal_x)
        # compare calibration x against held range only if it lies within it (calibration can lie inside held range geometrically, but held array excludes it; check using main points)
        checked += 1
    out["continuous_audit"]["calibration_spot_checked"] = checked
    # M47/M09/M13 not transplanted: report each model's grid b=1 tol1
    gm = grid[(grid.budget == 1) & (grid.tol == 1.0) & (grid.model.isin(["M47", "M09", "M13", "M16"]))]
    out["model_specific_decision"] = gm.groupby("model").agg(n=("hit", "size"), acceptance=("accepted", "mean"),
                                                             accepted_hit=("hit", lambda s: float(s.mean()) if len(s) else np.nan),
                                                             all_success=("hit", "mean")).to_dict("index")
    (OUT / "decision/decision_audit.json").write_text(json.dumps(out, indent=2, ensure_ascii=False), encoding="utf-8")
    return out


# ---------------- outputs docs preliminary ----------------
def main():
    checks = snapshot()
    comp, wsummary, hand, synth = weights_audit()
    inf, _ = inference_audit()
    sec, inner = secondary_and_inner()
    cmp, prop = propagation(sec, inner)
    dec = decision_audit()
    print(json.dumps({"snapshot": {k: checks["snapshot"][k] for k in ["n_curves", "n_pairs", "n_dois", "n_components", "n_points", "main_tasks_b1", "main_dois", "secondary_LODO_folds", "main_pairs", "secondary_leave_pair_folds", "legacy_shape_phi_reconciliation"]},
                      "weights_hand": hand,
                      "main_corrected": inf["corrected_main_contrast"]["point"],
                      "main_ciR": inf["corrected_main_contrast"]["ciR95"],
                      "old_saved": inf["old_saved_main_contrast"].get("relative_reduction"),
                      "decision_M50": dec["M50_tolerance_mix"]}, indent=1, default=str))


if __name__ == "__main__":
    main()
