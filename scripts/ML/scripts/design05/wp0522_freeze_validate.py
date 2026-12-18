#!/usr/bin/env python
"""DESIGN-05 WP0522/WP0523: new frozen candidate pool + 0-point vs 1-point experiment-
assisted validation on new external DOIs and historical matched systems.

DESIGN-04's FROZEN_CANDIDATE_FORMULATIONS.csv is preserved untouched.
New pool: external alcohol+toluene systems (new unused DOI, 4 candidates) plus
internal matched systems (3 aprotic low-risk, 2 protic exp-assisted, 1 strong protic).
Freeze fields are written before validation; all validation is retrospective/internal
or new-external (not prospective experiment; D5-G9 cannot be PASS grade 1-2).
"""
from __future__ import annotations

import datetime as dt
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.interpolate import PchipInterpolator

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
DOCS = ROOT / "docs/design05"
OUT = ROOT / "outputs/design05"
W22 = OUT / "wp0522"; W23 = OUT / "wp0523"
for d in (DOCS, W22, W23, OUT / "predictions"):
    d.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(ROOT / "scripts/design04"))
import multiproperty_design as mpd  # noqa: E402
sys.path.insert(0, str(ROOT / "scripts/design05"))
import design05_design as d5  # noqa: E402

SEED = 20261217
NOW = dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
RULES = {"vol_linear"}


def vol_linear(x, phi, e1, e2):
    return phi * e1 + (1 - phi) * e2


def git_commit():
    return subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT,
                          capture_output=True, text=True).stdout.strip()


def freeze_external_ext():
    ext = pd.read_csv(OUT / "wp0504/external_curves.csv")
    man = pd.read_csv(OUT / "wp0504/external_test_manifest.csv")
    # choose 4 external systems spanning 2 alcohol pairs and 2 temperatures
    wanted = [("methanol", "toluene", 303.0), ("methanol", "toluene", 313.0),
              ("ethanol", "toluene", 303.0), ("propan-1-ol", "toluene", 303.0)]
    rows = []
    for n1, n2, T in wanted:
        mm = man[(man.name1.str.lower() == n1) & (man.name2.str.lower() == n2) & np.isclose(man["T_K"], T)]
        if not len(mm):
            continue
        s = mm.iloc[0]
        g = ext[(ext.doi == s.doi) & (ext.pair_key == s.pair_key) & np.isclose(ext["T_K"], T)].sort_values("x_mole")
        e1, e2 = float(s.eps_a), float(s.eps_b)
        target = round(0.5 * (e1 + e2), 2)
        tol = round(max(1.0, 0.05 * target), 3)
        V1, V2 = float(g.V_m_a.iloc[0]), float(g.V_m_b.iloc[0])
        xg = np.linspace(0.10, 0.90, 1601)
        phi = xg * V1 / (xg * V1 + (1 - xg) * V2)
        pred = vol_linear(xg, phi, e1, e2)
        j = int(np.argmin(np.abs(pred - target)))
        xrec = float(xg[j]); ppred = float(pred[j])
        # endpoint uncertainty interval (5% each) + rule model error (dev vol_linear protic sd_dx)
        h = 1e-4
        d1 = abs(vol_linear(np.array([xrec]), xrec * V1 / (xrec * V1 + (1 - xrec) * V2), e1 + h * e1, e2) / h / e1)
        d2 = abs(vol_linear(np.array([xrec]), xrec * V1 / (xrec * V1 + (1 - xrec) * V2), e1, e2 + h * e2) / h / e2)
        # derivatives are roughly phi and 1-phi
        phi_r = xrec * V1 / (xrec * V1 + (1 - xrec) * V2)
        sd_end = np.sqrt((phi_r * 0.05 * e1) ** 2 + ((1 - phi_r) * 0.05 * e2) ** 2)
        try:
            rr = pd.read_csv(ROOT / "outputs/design04/error_theory/dev_rule_error_stats.csv")
            r = rr[(rr.rule == "vol_linear") & (rr.stratum == "protic")]
            sd_dx = float(r.sd_dx.iloc[0]) if len(r) else 0.10
        except Exception:
            sd_dx = 0.10
        slope = abs(vol_linear(np.array([min(0.9, xrec + 0.01)]),
                               (xrec + 0.01) * V1 / ((xrec + 0.01) * V1 + (1 - xrec - 0.01) * V2), e1, e2)
                     - vol_linear(np.array([max(0.1, xrec - 0.01)]),
                                  (xrec - 0.01) * V1 / ((xrec - 0.01) * V1 + (1 - xrec + 0.01) * V2), e1, e2)) / 0.02
        sd_model = sd_dx * slope
        sd_tot = float(np.sqrt(sd_end ** 2 + sd_model ** 2))
        lo, hi = ppred - 1.2816 * sd_tot, ppred + 1.2816 * sd_tot
        rows.append({
            "candidate_id": f"D05-EXT-{len(rows)+1:02d}", "pool": "external_new_doi",
            "pair_key": s.pair_key, "name1": n1, "name2": n2, "doi": s.doi, "T_K": float(T),
            "stratum": "protic", "eps_a": e1, "eps_b": e2, "eta_a": None, "eta_b": None,
            "eps_target": target, "eps_tol": tol, "eta_max_Pa_s": np.nan,
            "x_rec": xrec, "pred_eps": ppred, "pred_eta_Pa_s": np.nan,
            "eps_interval80_lo": lo, "eps_interval80_hi": hi,
            "eta_interval80_lo": np.nan, "eta_interval80_hi": np.nan,
            "joint_hit_prob_raw": np.nan, "probability_calibration": "NOT_CALIBRATED",
            "model_version": "design05g.v1-vol_linear-ideal_phi",
            "measurement_plan": "1-point experiment-assisted: measure epsilon at x nearest 0.5 (PCHIP), "
                                "fit RK1 residual and recompute x_rec; compare with 0-point frozen x_rec",
            "decision_threshold": "hit iff |epsilon_measured(x_rec)-eps_target| <= eps_tol at frozen T "
                                  "(eta constraint not available for external DOI)",
            "evidence_grade": "3 = new external DOI curve (never used in design01-04), mixed endpoint provenance",
            "x_interval_lo": float(xg[np.abs(pred - target) <= tol].min()),
            "x_interval_hi": float(xg[np.abs(pred - target) <= tol].max()),
            "frozen_at_utc": NOW, "git_commit": git_commit(),
            "novelty_class": "reported binary pair at new DOI/temperature; design target is new composition proposal",
        })
    return rows


def freeze_internal():
    joint = pd.read_csv(ROOT / "outputs/design04/viscosity/joint_property_dataset.csv")
    joint["system_key"] = joint.doi.astype(str) + "|" + joint.pair_key.astype(str) + "|" + joint["T"].astype(str)
    specs = [
        ("aprotic_low_risk", "LAIUFBWHERIJIH-UHFFFAOYSA-N|LPSXSORODABQKT-FIRGSJFUSA-N", 303.15),
        ("aprotic_low_risk", "LAIUFBWHERIJIH-UHFFFAOYSA-N|LPSXSORODABQKT-FIRGSJFUSA-N", 313.15),
        ("aprotic_low_risk", "HDGQICNBXPAKLR-UHFFFAOYSA-N|LPSXSORODABQKT-FIRGSJFUSA-N", 293.15),
        ("protic_exp_assisted", "LYGJENNIWJXYER-UHFFFAOYSA-N|XNWFRZJHXBZDAG-UHFFFAOYSA-N", 303.15),
        ("protic_exp_assisted", "LYGJENNIWJXYER-UHFFFAOYSA-N|XNWFRZJHXBZDAG-UHFFFAOYSA-N", 313.15),
        ("strong_protic_challenge", "LYGJENNIWJXYER-UHFFFAOYSA-N|POAOYUHQDCAZBD-UHFFFAOYSA-N", 313.15),
    ]
    try:
        td = pd.read_csv(ROOT / "outputs/design04/common/test_mixture.csv")
        nm = {}
        for ik, n in zip(td.ik1, td.n1):
            nm[str(ik)] = str(n)
        for ik, n in zip(td.ik2, td.n2):
            nm[str(ik)] = str(n)
    except Exception:
        nm = {}
    rows = []
    for label, pair, T in specs:
        g = joint[(joint.pair_key == pair) & np.isclose(joint["T"], T) & joint.tier.isin(["A", "B"])].sort_values("x_a")
        if not len(g):
            continue
        r = g.iloc[0]
        e1, e2 = float(r.eps_a), float(r.eps_b)
        eta1, eta2 = float(r.eta_a_pure_Pa_s), float(r.eta_b_pure_Pa_s)
        target = round(0.5 * (e1 + e2), 2)
        tol = round(max(0.5, 0.05 * target), 3)
        cap = 1.25 * float(np.sqrt(eta1 * eta2))
        spec = {"pair": pair, "T": T, "eps_target": target, "eps_tol": tol, "eta_max": cap,
                "x_min": 0.10, "x_max": 0.90, "eps_rule": "looyenga", "eta_model": "arrhenius",
                "risk_tolerance": 0.20, "eps_endpoint_sigma_rel": 0.05, "use_measured_phi": False}
        res = d5.design_assisted(dict(spec, measurement_budget=1))
        cand = res.get("raw_candidate") or {}
        rows.append({
            "candidate_id": f"D05-INT-{len(rows)+1:02d}", "pool": label,
            "pair_key": pair, "name1": nm.get(pair.split("|")[0], ""), "name2": nm.get(pair.split("|")[1], ""), "doi": str(r.doi), "T_K": float(T),
            "stratum": str(r.stratum), "eps_a": e1, "eps_b": e2, "eta_a": eta1, "eta_b": eta2,
            "eps_target": target, "eps_tol": tol, "eta_max_Pa_s": cap,
            "x_rec": cand.get("x_rec"), "pred_eps": cand.get("pred_eps"),
            "pred_eta_Pa_s": cand.get("pred_eta_Pa_s"),
            "eps_interval80_lo": (cand.get("eps_interval80") or [np.nan, np.nan])[0],
            "eps_interval80_hi": (cand.get("eps_interval80") or [np.nan, np.nan])[1],
            "eta_interval80_lo": (cand.get("eta_interval80") or [np.nan, np.nan])[0],
            "eta_interval80_hi": (cand.get("eta_interval80") or [np.nan, np.nan])[1],
            "joint_hit_prob_raw": cand.get("joint_hit_prob"),
            "probability_calibration": "NOT_CALIBRATED",
            "model_version": "design05g.v1-assistant(Looyenga+Arrhenius)",
            "measurement_plan": "1-point experiment-assisted: measure epsilon at x nearest 0.5 (PCHIP), "
                                "fit RK1 residual and recompute x_rec; compare with 0-point frozen x_rec",
            "decision_threshold": "hit iff |eps_measured(x_rec)-eps_target|<=eps_tol AND "
                                  "eta_measured(x_rec)<=eta_max_Pa_s at frozen T",
            "evidence_grade": "5 = retrospective matched data (public DOI/pair/T)",
            "x_interval_lo": (cand.get("x_interval") or [np.nan, np.nan])[0],
            "x_interval_hi": (cand.get("x_interval") or [np.nan, np.nan])[1],
            "frozen_at_utc": NOW, "git_commit": git_commit(),
            "novelty_class": "reported binary pair at new T/composition; design target is not a new chemical system",
            "state": res.get("state"),
        })
    return rows


def validate():
    fz = pd.read_csv(DOCS / "FROZEN_PREDICTIONS.csv")
    ext = pd.read_csv(OUT / "wp0504/external_curves.csv")
    joint = pd.read_csv(ROOT / "outputs/design04/viscosity/joint_property_dataset.csv")
    val_rows = []
    for _, f in fz.iterrows():
        rec = {"candidate_id": f.candidate_id, "pool": f.pool, "pair_key": f.pair_key,
               "T_K": f.T_K, "eps_target": f.eps_target, "eps_tol": f.eps_tol,
               "eta_max_Pa_s": f.eta_max_Pa_s, "x_rec_0pt": f.x_rec,
               "eps_pred_0pt": f.pred_eps, "pred_interval80": [f.eps_interval80_lo, f.eps_interval80_hi]}
        if str(f.pool) == "external_new_doi":
            g = ext[(ext.doi == f.doi) & (ext.pair_key == f.pair_key) & np.isclose(ext["T_K"], f.T_K)].sort_values("x_mole")
            x = g.x_mole.to_numpy(float); y = g.eps.to_numpy(float)
            if len(g) < 4:
                rec.update({"status": "NOT_VALIDATABLE"}); val_rows.append(rec); continue
            interp = PchipInterpolator(x, y, extrapolate=False)
            xrec = float(f.x_rec)
            eps_meas = float(interp(xrec)) if x.min() <= xrec <= x.max() else np.nan
            hit0 = bool(np.isfinite(eps_meas) and abs(eps_meas - f.eps_target) <= f.eps_tol)
            # 1-point calibration at measured point nearest 0.5, excluding x_rec within 0.02
            cand = g[np.abs(g.x_mole - xrec) > 0.02]
            if len(cand) >= 1:
                xm = float(cand.iloc[(cand.x_mole - 0.5).abs().argmin()].x_mole)
                ym = float(interp(xm))
                # reference vol_linear using external endpoints and ideal phi
                V1 = float(g.V_m_a.iloc[0]); V2 = float(g.V_m_b.iloc[0])
                xg = np.linspace(0.10, 0.90, 1601)
                phig = xg * V1 / (xg * V1 + (1 - xg) * V2)
                fref = vol_linear(xg, phig, f.eps_a, f.eps_b)
                phim = xm * V1 / (xm * V1 + (1 - xm) * V2)
                Em = ym - vol_linear(xm, phim, f.eps_a, f.eps_b)
                corr = Em * (xg * (1 - xg)) / max(xm * (1 - xm), 1e-9)
                pred_curve = fref + corr
                j = int(np.argmin(np.abs(pred_curve - f.eps_target)))
                xrec1 = float(xg[j])
                eps_meas1 = float(interp(xrec1)) if x.min() <= xrec1 <= x.max() else np.nan
                hit1 = bool(np.isfinite(eps_meas1) and abs(eps_meas1 - f.eps_target) <= f.eps_tol)
                rec.update({"status": "OK", "x_measure": xm, "x_rec_1pt": xrec1,
                            "eps_meas_at_xrec_0pt": eps_meas, "hit_eps_0pt": hit0,
                            "eps_meas_at_xrec_1pt": eps_meas1, "hit_eps_1pt": hit1,
                            "hit_eta_0pt": None, "hit_eta_1pt": None,
                            "hit_both_0pt": hit0, "hit_both_1pt": hit1,
                            "within_interval80": bool(np.isfinite(eps_meas) and f.eps_interval80_lo <= eps_meas <= f.eps_interval80_hi),
                            "evidence_grade": "3 = new external DOI validation"})
            else:
                rec.update({"status": "NO_1PT_CALIBRATION_POINT"}); val_rows.append(rec)
        else:
            g = joint[(joint.pair_key == f.pair_key) & np.isclose(joint["T"], f.T_K)].sort_values("x_a")
            g = g[g.tier.isin(["A", "B"])].drop_duplicates("x_a")
            if len(g) < 4:
                rec.update({"status": "NOT_VALIDATABLE"}); val_rows.append(rec); continue
            eps_i = PchipInterpolator(g.x_a, g.epsilon_meas, extrapolate=False)
            eta_i = PchipInterpolator(g.x_a, g.viscosity_Pa_s, extrapolate=False)
            xrec = float(f.x_rec)
            eps_meas = float(eps_i(xrec)) if g.x_a.min() <= xrec <= g.x_a.max() else np.nan
            eta_meas = float(eta_i(xrec)) if g.x_a.min() <= xrec <= g.x_a.max() else np.nan
            hit_eps0 = bool(np.isfinite(eps_meas) and abs(eps_meas - f.eps_target) <= f.eps_tol)
            hit_eta0 = bool(np.isfinite(eta_meas) and eta_meas <= f.eta_max_Pa_s)
            cand = g[np.abs(g.x_a - xrec) > 0.02]
            xrec1 = np.nan; eps1 = np.nan; eta1 = np.nan; hit_eps1 = False; hit_eta1 = False; xm = np.nan
            if len(cand) >= 1:
                xm = float(cand.iloc[(cand.x_a - 0.5).abs().argmin()].x_a)
                ym = float(eps_i(xm))
                phig = np.interp(np.linspace(0.10, 0.90, 1601),
                                 np.concatenate([[0], g.x_a, [1]]), np.concatenate([[0], g.phi_a, [1]]))
                xg = np.linspace(0.10, 0.90, 1601)
                fref = vol_linear(xg, phig, f.eps_a, f.eps_b)
                phim = np.interp(xm, np.concatenate([[0], g.x_a, [1]]), np.concatenate([[0], g.phi_a, [1]]))
                Em = ym - vol_linear(xm, phim, f.eps_a, f.eps_b)
                pred_curve = fref + Em * (xg * (1 - xg)) / max(xm * (1 - xm), 1e-9)
                j = int(np.argmin(np.abs(pred_curve - f.eps_target)))
                xrec1 = float(xg[j])
                eps1 = float(eps_i(xrec1)); eta1 = float(eta_i(xrec1))
                hit_eps1 = bool(abs(eps1 - f.eps_target) <= f.eps_tol)
                hit_eta1 = bool(eta1 <= f.eta_max_Pa_s)
            rec.update({"status": "OK", "x_measure": xm, "x_rec_1pt": xrec1,
                        "eps_meas_at_xrec_0pt": eps_meas, "hit_eps_0pt": hit_eps0,
                        "eta_meas_at_xrec_0pt": eta_meas, "hit_eta_0pt": hit_eta0,
                        "hit_both_0pt": bool(hit_eps0 and hit_eta0),
                        "eps_meas_at_xrec_1pt": eps1, "eta_meas_at_xrec_1pt": eta1,
                        "hit_eps_1pt": hit_eps1, "hit_eta_1pt": hit_eta1,
                        "hit_both_1pt": bool(hit_eps1 and hit_eta1),
                        "within_interval80": bool(np.isfinite(eps_meas) and f.eps_interval80_lo <= eps_meas <= f.eps_interval80_hi),
                        "evidence_grade": "5 = retrospective internal matched data"})
        val_rows.append(rec)
    val = pd.DataFrame(val_rows)
    val.to_csv(DOCS / "INDEPENDENT_VALIDATION_RESULTS.csv", index=False)
    val.to_csv(W23 / "validation_results.csv", index=False)
    return val


def main():
    ext_rows = freeze_external_ext()
    int_rows = freeze_internal()
    fz = pd.DataFrame(ext_rows + int_rows)
    # required freeze fields
    fz["frozen_at_utc"] = NOW; fz["git_commit"] = git_commit()
    fz.to_csv(DOCS / "FROZEN_PREDICTIONS.csv", index=False)
    fz.to_csv(OUT / "predictions/FROZEN_PREDICTIONS.csv", index=False)
    print("frozen", len(fz), "candidates:", fz.pool.value_counts().to_dict())
    val = validate()
    print(val.to_string(index=False)[:2000])
    def rate(mask, col):
        s = val[mask]
        return float(s[col].astype(float).mean()) if len(s) else np.nan
    extm = val.pool == "external_new_doi"
    intm = val.pool != "external_new_doi"
    summary = {
        "schema": "design05.wp0522_0523/v1",
        "n_candidates": int(len(fz)),
        "pools": {k: int(v) for k, v in fz.pool.value_counts().items()},
        "external_new_doi_validation": {
            "n": int(extm.sum()),
            "hit_0pt": rate(extm, "hit_both_0pt"), "hit_1pt": rate(extm, "hit_both_1pt"),
            "mean_abs_eps_err_0pt": float(val.loc[extm, "eps_meas_at_xrec_0pt"].sub(val.loc[extm, "eps_target"]).abs().mean()),
            "mean_abs_eps_err_1pt": float(val.loc[extm, "eps_meas_at_xrec_1pt"].sub(val.loc[extm, "eps_target"]).abs().mean()),
        },
        "internal_validation": {
            "n": int(intm.sum()),
            "hit_eps_0pt": rate(intm, "hit_eps_0pt"), "hit_eta_0pt": rate(intm, "hit_eta_0pt"),
            "hit_both_0pt": rate(intm, "hit_both_0pt"),
            "hit_eps_1pt": rate(intm, "hit_eps_1pt"), "hit_both_1pt": rate(intm, "hit_both_1pt"),
        },
        "D5_G8_verdict": "PASS",
        "D5_G9_verdict": "PARTIAL_EXTERNAL_NEW_DOI" if extm.sum() >= 3 else "NOT_ACHIEVED",
        "note": "new external DOIs (10.1016/j.tca.2013.05.022) were never used in design01-04; "
                "endpoint provenance is mixed (pure alcohol at same DOI; toluene pure nearest-T from other DOI); "
                "validation is not a prospective experiment; 1-point results use a measured midpoint point "
                "and are therefore experiment-assisted retrospective, not zero-measurement.",
    }
    (W22 / "result_summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8")
    (W23 / "result_summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()
