#!/usr/bin/env python
"""DESIGN-07 audit: equivalence checks, H701 common-grid/forced sensitivity, blind status."""
from __future__ import annotations

import datetime as dt
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts/design07"))
sys.path.insert(0, str(ROOT / "scripts/design06_1"))
import core as C  # noqa: E402
import weights as W  # noqa: E402

OUT = ROOT / "outputs/design07"; D6 = ROOT / "outputs/design06"; D61 = ROOT / "outputs/design06_1"
SEED = C.SEED


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def boot_paired(m, col_a, col_b, nboot=10000, seed=SEED):
    """m has component and binary columns col_a,col_b; return diff/CI."""
    d = m.copy(); d["d"] = d[col_a].astype(float) - d[col_b].astype(float)
    g = d.groupby("component")["d"].sum().reset_index()
    rng = np.random.default_rng(seed); draws = rng.integers(0, len(g), size=(nboot, len(g)))
    diff = g.d.to_numpy(float)[draws].sum(axis=1) / len(d)
    return {"point_pp": float(d.d.mean() * 100), "ci95_pp": [float(np.quantile(diff, 0.025) * 100), float(np.quantile(diff, 0.975) * 100)],
            "n_tasks": len(d), "n_clusters": int(len(g))}


def main():
    curves, pts, folds = C.load()
    sel = pd.read_csv(OUT / "decision/selection_log.csv")
    sel42 = sel[sel.config == "R42"].set_index("fold").selected_lambda.to_dict()
    # ---- equivalence lambda=1 vs M09 forward ----
    fb = pd.read_csv(OUT / "predictions/forward_boxcox.csv.gz")
    r19 = fb[np.isclose(fb.lam, 1.0)][["task_id", "curve_id", "fold", "pred_eps", "true_eps", "valid_inverse"]]
    m09 = pd.read_csv(D6 / "predictions/M09.csv.gz")
    m09 = m09[(m09.budget == 1) & (m09.input_level == "I1+I5")][["task_id", "pred_eps", "true_eps"]]
    mm = r19.merge(m09, on="task_id", suffixes=("_R19", "_M09"), validate="one_to_one")
    eq_f = {"n_tasks": len(mm), "max_abs_diff_pred": float(np.nanmax(np.abs(mm.pred_eps_R19 - mm.pred_eps_M09))),
            "allclose_1e-8": bool(np.allclose(mm.pred_eps_R19, mm.pred_eps_M09, atol=1e-8, equal_nan=True)),
            "note": "lambda=1 Box-Cox equals D06 M09 volume-linear + x(1-x)A0 under same phi and calibration; if not, M09 must be added to candidate set"}
    # ---- equivalence lambda=1 vs M09 inverse common-rule outcomes ----
    box = pd.read_csv(OUT / "decision/inverse_boxcox.csv.gz")
    r19inv = box[(np.isclose(box.lam, 1.0)) & (box.budget == 1) & (box.tol == 1.0) & (box.grid == "dynamic")]
    m09inv = pd.read_csv(OUT / "decision/inverse_M09_commonrule.csv.gz")
    m09inv = m09inv[(m09inv.budget == 1) & (m09inv.tol == 1.0) & (m09inv.grid == "dynamic")]
    mi = r19inv[["curve_id", "frac", "x_star", "margin", "accepted", "hit", "truth_hit"]].merge(
        m09inv[["curve_id", "frac", "x_star", "margin", "accepted", "hit", "truth_hit"]], on=["curve_id", "frac"], suffixes=("_R19", "_M09"), validate="one_to_one")
    eq_i = {"n_tasks": len(mi), "hit_agreement": float((mi.hit_R19 == mi.hit_M09).mean()),
            "x_star_max_abs_diff": float(np.nanmax(np.abs(mi.x_star_R19 - mi.x_star_M09))),
            "margin_max_abs_diff": float(np.nanmax(np.abs(mi.margin_R19 - mi.margin_M09))),
            "note": "lambda=1 inverse outcomes match M09 common-rule outcomes"}
    # ---- H701 common-grid sensitivity ----
    parts = []
    for k in range(5):
        lam = sel42[k]
        g = box[(box.fold == k) & (box.budget == 1) & (box.tol == 1.0) & (box.grid == "common") & (np.isclose(box.lam, lam))]
        parts.append(g)
    r42c = pd.concat(parts, ignore_index=True)
    cgrid = pd.read_csv(D61 / "decision/common_grid_replay.csv.gz")
    m09c = cgrid[(cgrid.model == "M09") & (cgrid.budget == 1) & (cgrid.tol == 1.0)].copy()
    m09c = m09c.merge(curves[["curve_id", "eps_a", "eps_b", "fold", "family_str"]], on="curve_id", how="left", suffixes=("", "_c"))
    m09c["target"] = m09c.eps_b + m09c.frac * (m09c.eps_a - m09c.eps_b)
    m09c["accepted"] = m09c.margin <= 1.0
    m09c["truth_hit"] = (m09c.true_eps - m09c.target).abs() <= 1.0
    m09c["oracle"] = m09c["oracle_common_hit"]
    m09c["hit"] = m09c.accepted & m09c.truth_hit
    mc = r42c[["curve_id", "fold", "frac", "hit", "accepted", "truth_hit", "oracle"]].merge(
        m09c[["curve_id", "fold", "frac", "hit", "accepted", "truth_hit", "oracle"]], on=["curve_id", "fold", "frac"], suffixes=("_42", "_m09"), validate="one_to_one")
    mc = mc.merge(folds.set_index("curve_id")[["component"]], left_on="curve_id", right_index=True, how="left")
    hc = boot_paired(mc, "hit_42", "hit_m09")
    hc.update({"r42_all_success": float(mc.hit_42.mean()), "m09_all_success": float(mc.hit_m09.mean()),
               "r42_accepted_hit": float(mc[mc.accepted_42].hit_42.mean()) if mc.accepted_42.any() else np.nan,
               "m09_accepted_hit": float(mc[mc.accepted_m09].hit_m09.mean()) if mc.accepted_m09.any() else np.nan,
               "r42_acceptance": float(mc.accepted_42.mean()), "m09_acceptance": float(mc.accepted_m09.mean()),
               "oracle": float(mc.oracle_42.mean()), "n_tasks": len(mc),
               "note": "common unmeasured grid excludes union of design calibration points (nearest 0.5/0.25/0.75); same grid for all budgets; D07 primary is dynamic grid; this is sensitivity"})
    (OUT / "metrics/h701_common_grid.json").write_text(json.dumps(hc, indent=2, ensure_ascii=False), encoding="utf-8")
    # ---- forced recommendation (no abstention) isolation ----
    # use truth_hit at chosen x* for R42 selected vs M09 (all tasks)
    fr = r42c[["curve_id", "fold", "frac", "truth_hit"]].merge(
        m09c[["curve_id", "fold", "frac", "truth_hit"]], on=["curve_id", "fold", "frac"], suffixes=("_42", "_m09"), validate="one_to_one")
    # dynamic forced recommendation too
    r42d = pd.read_csv(OUT / "decision/inverse_R42.csv.gz")
    r42d = r42d[(r42d.budget == 1) & (r42d.tol == 1.0) & (r42d.grid == "dynamic")]
    m09d = pd.read_csv(OUT / "decision/inverse_M09_commonrule.csv.gz")
    m09d = m09d[(m09d.budget == 1) & (m09d.tol == 1.0) & (m09d.grid == "dynamic")]
    frd = r42d[["curve_id", "fold", "frac", "truth_hit"]].merge(
        m09d[["curve_id", "fold", "frac", "truth_hit"]], on=["curve_id", "fold", "frac"], suffixes=("_42", "_m09"), validate="one_to_one")
    frd = frd.merge(folds.set_index("curve_id")[["component"]], left_on="curve_id", right_index=True, how="left")
    forced = boot_paired(frd, "truth_hit_42", "truth_hit_m09")
    forced.update({"r42_forced_success": float(frd.truth_hit_42.mean()), "m09_forced_success": float(frd.truth_hit_m09.mean()),
                   "note": "recommend x* for every task with no abstention; truth hit at x*; isolates abstention from representation contribution"})
    (OUT / "metrics/forced_recommendation.json").write_text(json.dumps(forced, indent=2, ensure_ascii=False), encoding="utf-8")
    # ---- D06.1 cluster/model context for decisions ----
    d61 = json.loads((D61 / "metrics/main_contrast_corrected.json").read_text(encoding="utf-8"))
    audit = {"schema": "design07.audit/v1", "equivalence_forward": eq_f, "equivalence_inverse": eq_i,
             "h701_common_grid": hc, "forced_recommendation": forced,
             "d06_1_main_contrast": {"R": d61["corrected_main_contrast"]["point"]["R"], "ciR95": d61["corrected_main_contrast"]["ciR95"]}}
    (OUT / "metrics/audit_equivalence.json").write_text(json.dumps(audit, indent=2, ensure_ascii=False), encoding="utf-8")
    # ---- blind status ----
    fr = json.loads((OUT / "prereg_freeze.json").read_text(encoding="utf-8"))
    bad = [f["path"] for f in fr["files"] if not (ROOT / f["path"]).exists() or sha(ROOT / f["path"]) != f["sha256"]]
    # no untouched DOI: all 37 D01-D06 DOIs seen; local XML archive viewed in D05
    blind = {"schema": "design07.blind/v1", "utc": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
             "prereg_manifest_ok": len(bad) == 0, "manifest_mismatch": bad,
             "new_untouched_doi_count": 0, "status": "NOT_TESTED",
             "reason": "D01-D06 data (37 DOIs including D05 external) are already viewed; no new untouched DOI data source is available in this batch; no prospective experiment; seen labels not renamed blind",
             "note": "no unblinding performed; --stage all does not access blind labels"}
    (OUT / "blind/BLIND_STATUS.json").write_text(json.dumps(blind, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps({"eq_f": eq_f, "eq_i": eq_i, "common": hc, "forced": forced, "blind": blind}, indent=1, default=str)[:2000])


if __name__ == "__main__":
    main()
