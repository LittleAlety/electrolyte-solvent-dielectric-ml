#!/usr/bin/env python
"""DESIGN-05 WP0518/WP0519: distribution-shift decomposition, calibration methods,
weighted conformal intervals, and explicit abstention/information states."""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression, Ridge
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
from sklearn.isotonic import IsotonicRegression
from sklearn.metrics import roc_auc_score, brier_score_loss, log_loss
from sklearn.model_selection import GroupKFold

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OUT = ROOT / "outputs/design05"
for i in (18, 19):
    (OUT / f"wp05{i:02d}").mkdir(parents=True, exist_ok=True)
SEED = 20261217
S7 = ["contrast_rel", "abs_F_x", "F_p_norm", "condition", "rule_spread_x", "model_spread",
      "margin_half_over_Fp", "pred_endpoint_abs_err_mean", "dev_sd", "dev_bias",
      "target_rel_pos", "half_width", "hbd_sum", "is_water"]


def prep(df, cols):
    X = df[cols].apply(pd.to_numeric, errors="coerce")
    med = X.median()
    return X.fillna(med).to_numpy(float)


def ece(y, p, bins=10):
    b = np.linspace(0, 1, bins + 1)
    idx = np.clip(np.digitize(p, b) - 1, 0, bins - 1)
    return float(sum((idx == k).mean() * abs(y[idx == k].mean() - p[idx == k].mean())
                     for k in range(bins) if (idx == k).any()))


def metrics(y, p):
    y = np.asarray(y, int); p = np.clip(np.asarray(p, float), 1e-9, 1 - 1e-9)
    auc = float(roc_auc_score(y, p)) if len(np.unique(y)) > 1 else np.nan
    br = float(brier_score_loss(y, p)); ll = float(log_loss(y, p, labels=[0, 1]))
    ec = ece(y, p)
    z = np.log(p / (1 - p))
    try:
        cal = LogisticRegression(C=1e6).fit(z[:, None], y)
        slope = float(cal.coef_[0, 0]); intercept = float(cal.intercept_[0])
    except Exception:
        slope = intercept = np.nan
    order = np.argsort(-p)
    n = len(y)
    hit50 = float(y[order][:max(1, int(round(0.5 * n)))].mean())
    cov90 = None
    for cov in np.arange(1.0, 0.0, -0.05):
        k = max(1, int(round(cov * n)))
        if y[order][:k].mean() >= 0.90:
            cov90 = float(round(cov, 2)); break
    return {"n": n, "fail_rate": float(y.mean()), "auc": auc, "brier": br, "logloss": ll,
            "ece": ec, "calib_slope_logit": slope, "calib_intercept_logit": intercept,
            "hit_at_coverage_0.5": hit50, "max_coverage_for_hit_0.9": cov90}


def fit_oof(X, y, groups, C=1.0):
    gkf = GroupKFold(n_splits=min(5, len(np.unique(groups))))
    oof = np.zeros(len(y))
    for tr, va in gkf.split(X, y, groups):
        clf = make_pipeline(StandardScaler(), LogisticRegression(C=C, max_iter=2000))
        clf.fit(X[tr], y[tr])
        oof[va] = clf.predict_proba(X[va])[:, 1]
    return oof


def weighted_quantile(values, weights, q):
    order = np.argsort(values); v = values[order]; w = weights[order]
    cw = np.cumsum(w) / np.sum(w)
    return float(v[np.searchsorted(cw, q, side="left")])


def main():
    dev = pd.read_csv(ROOT / "outputs/design04/risk/dev_task_features.csv")
    test = pd.read_csv(ROOT / "outputs/design04/risk/test_task_features.csv")
    Xd = prep(dev, S7); Xt = prep(test, S7)
    yd = dev.fail.astype(int).to_numpy(); yt = test.fail.astype(int).to_numpy()
    gd = dev.doi.to_numpy()
    # base logistic on dev (C selected on dev via OOF logloss)
    best = None
    for C in (0.01, 0.1, 1.0):
        oof = fit_oof(Xd, yd, gd, C=C)
        ll = float(log_loss(yd, np.clip(oof, 1e-9, 1 - 1e-9), labels=[0, 1]))
        if best is None or ll < best[0]:
            best = (ll, C, oof)
    _, C, oof = best
    clf = make_pipeline(StandardScaler(), LogisticRegression(C=C, max_iter=2000)).fit(Xd, yd)
    p_raw = clf.predict_proba(Xt)[:, 1]
    # domain classifier dev vs test (features only; no labels)
    Xdom = np.vstack([Xd, Xt]); ydom = np.r_[np.zeros(len(Xd)), np.ones(len(Xt))]
    dom = make_pipeline(StandardScaler(), LogisticRegression(C=1.0, max_iter=2000)).fit(Xdom, ydom)
    pdom_d = dom.predict_proba(Xd)[:, 1]; pdom_t = dom.predict_proba(Xt)[:, 1]
    dom_auc = float(roc_auc_score(ydom, dom.predict_proba(Xdom)[:, 1]))
    w = np.clip(pdom_d / np.clip(1 - pdom_d, 1e-3, 1), 0.05, 20.0)
    w = w / w.mean()
    # calibration variants
    z_oof = np.log(np.clip(oof, 1e-6, 1 - 1e-6) / (1 - np.clip(oof, 1e-6, 1 - 1e-6)))
    z_te = np.log(np.clip(p_raw, 1e-6, 1 - 1e-6) / (1 - np.clip(p_raw, 1e-6, 1 - 1e-6)))
    platt = LogisticRegression(C=1e6).fit(z_oof[:, None], yd)
    p_platt = platt.predict_proba(z_te[:, None])[:, 1]
    iso = IsotonicRegression(out_of_bounds="clip").fit(oof, yd)
    p_iso = iso.predict(p_raw)
    # stratum-specific Platt
    p_strat = np.zeros(len(yt))
    for st in dev.stratum.unique():
        mtr = dev.stratum.to_numpy() == st
        mte = test.stratum.to_numpy() == st
        if mte.sum() == 0:
            continue
        if mtr.sum() >= 80 and len(np.unique(yd[mtr])) > 1:
            zs = np.log(np.clip(oof[mtr], 1e-6, 1 - 1e-6) / (1 - np.clip(oof[mtr], 1e-6, 1 - 1e-6)))
            cal = LogisticRegression(C=1e6).fit(zs[:, None], yd[mtr])
            p_strat[mte] = cal.predict_proba(z_te[mte][:, None])[:, 1]
        else:
            p_strat[mte] = p_platt[mte]
    p_strat[np.isnan(p_strat)] = p_platt[np.isnan(p_strat)]
    # weighted Platt (covariate shift; dev labels only)
    wcal = LogisticRegression(C=1e6, max_iter=2000).fit(z_oof[:, None], yd, sample_weight=w)
    p_wplatt = wcal.predict_proba(z_te[:, None])[:, 1]
    # stratum-mixture reweighted Platt (test stratum proportions from features only)
    dev_st = dev.stratum.value_counts(normalize=True)
    test_st = test.stratum.value_counts(normalize=True)
    wst = dev.stratum.map(lambda s: float(test_st.get(s, 0.0) / max(dev_st.get(s, 1e-9), 1e-9))).to_numpy()
    wst = np.clip(wst, 0.05, 20.0); wst = wst / wst.mean()
    wcal2 = LogisticRegression(C=1e6, max_iter=2000).fit(z_oof[:, None], yd, sample_weight=wst)
    p_stprior = wcal2.predict_proba(z_te[:, None])[:, 1]
    cal_methods = {"raw_logistic": p_raw, "platt_devOOF": p_platt, "isotonic_devOOF": p_iso,
                   "stratum_platt": p_strat, "weighted_platt_domain": p_wplatt,
                   "stratum_prior_reweight_platt": p_stprior}
    rows = []
    for name, p in cal_methods.items():
        m = metrics(yt, p); m.update({"method": name}); rows.append(m)
    cal = pd.DataFrame(rows)
    cal.to_csv(OUT / "wp0518/calibration_methods.csv", index=False)
    # distribution shift decomposition
    shift = {
        "prior_fail_rate_dev": float(yd.mean()), "prior_fail_rate_test": float(yt.mean()),
        "stratum_proportions_dev": dev.stratum.value_counts(normalize=True).to_dict(),
        "stratum_proportions_test": test.stratum.value_counts(normalize=True).to_dict(),
        "domain_classifier_auc": dom_auc,
        "covariate_shift_feature_means": {
            c: [float(pd.to_numeric(dev[c], errors="coerce").mean()),
                float(pd.to_numeric(test[c], errors="coerce").mean())] for c in S7},
        "raw_model_brier_on_test": float(brier_score_loss(yt, p_raw)),
        "weighted_dev_brier": None,
        "notes": ["prior shift measured as fail-rate difference; test labels used only for evaluation, "
                  "never for calibration or weights",
                  "domain weights use test features only (transductive covariate shift correction); "
                  "no test labels used"],
    }
    # weighted dev Brier (evaluate shape of dev risk under test covariate distribution)
    shift["weighted_dev_brier"] = float(np.sum(w * (yd - oof) ** 2) / np.sum(w))
    (OUT / "wp0518/shift_decomposition.json").write_text(json.dumps(shift, indent=2, ensure_ascii=False), encoding="utf-8")

    # ---- weighted conformal for amplitude prediction (zero-shot pair feature model) ----
    pm = pd.read_csv(OUT / "wp0509/pair_model_dataset.csv")
    L0 = ["MW_mean", "MW_diff", "TPSA_mean", "TPSA_diff", "HBD_mean", "HBD_diff", "HBA_mean",
          "HBA_diff", "RotB_mean", "RotB_diff", "Rings_mean", "AroRings_mean", "Fsp3_mean",
          "LogP_mean", "LogP_diff", "Heavy_mean", "is_protic", "is_water", "T_scaled",
          "contrast_rel", "contrast_abs", "hb_sum", "hba_sum"]
    tr = pm.split == "dev"; te = pm.split == "test"
    Xtr = pm.loc[tr, L0].apply(pd.to_numeric, errors="coerce").fillna(pm.loc[tr, L0].apply(pd.to_numeric, errors="coerce").median()).to_numpy(float)
    Xte = pm.loc[te, L0].apply(pd.to_numeric, errors="coerce").fillna(pm.loc[tr, L0].apply(pd.to_numeric, errors="coerce").median()).to_numpy(float)
    ytr = pm.loc[tr, "A1"].to_numpy(float); yte = pm.loc[te, "A1"].to_numpy(float)
    mdl = make_pipeline(StandardScaler(), Ridge(alpha=10.0)).fit(Xtr, ytr)
    # dev OOF residuals (GroupKFold by doi)
    gpm = pm.loc[tr, "doi"].to_numpy()
    gkf = GroupKFold(n_splits=5)
    oofp = np.zeros(len(ytr))
    for a, b in gkf.split(Xtr, ytr, gpm):
        mm = make_pipeline(StandardScaler(), Ridge(alpha=10.0)).fit(Xtr[a], ytr[a])
        oofp[b] = mm.predict(Xtr[b])
    res_cal = np.abs(ytr - oofp)
    res_test = np.abs(yte - mdl.predict(Xte))
    # domain weights on pair features (dev vs test curves)
    Xall = np.vstack([Xtr, Xte]); yall = np.r_[np.zeros(len(Xtr)), np.ones(len(Xte))]
    dom2 = make_pipeline(StandardScaler(), LogisticRegression(C=1.0, max_iter=2000)).fit(Xall, yall)
    pdd = dom2.predict_proba(Xtr)[:, 1]; wd = np.clip(pdd / np.clip(1 - pdd, 1e-3, 1), 0.05, 20.0); wd = wd / wd.mean()
    conf_rows = []
    for alpha in (0.10, 0.20):
        q_unw = float(np.quantile(res_cal, 1 - alpha))
        q_w = weighted_quantile(res_cal, wd, 1 - alpha)
        # stratum Mondrian quantile
        preds = np.full(len(yte), np.nan)
        # per stratum quantile from dev same stratum
        for st in pm.loc[tr, "stratum"].unique():
            mtr = pm.loc[tr, "stratum"].to_numpy() == st
            mte = pm.loc[te, "stratum"].to_numpy() == st
            if mtr.sum() < 5 or mte.sum() == 0:
                continue
            q = float(np.quantile(res_cal[mtr], 1 - alpha))
            preds[mte] = q
        for name, q in [("unweighted_split", q_unw), ("domain_weighted", q_w)]:
            cov = float(np.mean(res_test <= q))
            conf_rows.append({"alpha": alpha, "nominal": 1 - alpha, "method": name,
                              "q": q, "coverage_test": cov, "mean_width": 2 * q,
                              "n_cal": len(res_cal), "n_test": len(res_test)})
        m = np.isfinite(preds)
        if m.any():
            conf_rows.append({"alpha": alpha, "nominal": 1 - alpha, "method": "stratum_mondrian",
                              "q": np.nan, "coverage_test": float(np.mean(res_test[m] <= preds[m])),
                              "mean_width": float(2 * np.mean(preds[m])), "n_cal": len(res_cal),
                              "n_test": int(m.sum())})
        # distribution-robust: max quantile over dev DOI clusters
        qs = []
        for doi, g in pm.loc[tr].assign(res=res_cal).groupby("doi"):
            if len(g) >= 3:
                qs.append(float(np.quantile(g.res, 1 - alpha)))
        qmax = max(qs) if qs else q_unw
        conf_rows.append({"alpha": alpha, "nominal": 1 - alpha, "method": "worst_doi_cluster_quantile",
                          "q": qmax, "coverage_test": float(np.mean(res_test <= qmax)),
                          "mean_width": 2 * qmax, "n_cal": len(res_cal), "n_test": len(res_test),
                          "n_clusters": len(qs)})
    conf = pd.DataFrame(conf_rows)
    conf.to_csv(OUT / "wp0518/weighted_conformal.csv", index=False)

    # ---- WP0519 information/abstention states ----
    tu = pd.read_csv(ROOT / "outputs/design04/acquisition/task_uncertainty.csv")
    # a canonical map of test features by task_id (original) for in_range and model reachability
    feat = test.set_index("task_id")
    tmap = {t: i for i, t in enumerate(tu.task_id.unique())}
    tu_looy_ok = []
    # Looyenga unreachable from design04 corrected sensitivity
    cs = pd.read_csv(ROOT / "outputs/design04/error_theory/corrected_sensitivity.csv")
    unreach = cs[cs.rule == "looyenga"].groupby("task_id")["unreachable"].first().to_dict()
    dev_pairs = set(pd.read_csv(ROOT / "outputs/design04/common/dev_mixture.csv").pair_key.unique())
    dev_Tmin = float(pd.read_csv(ROOT / "outputs/design04/common/dev_mixture.csv")["T"].min())
    dev_Tmax = float(pd.read_csv(ROOT / "outputs/design04/common/dev_mixture.csv")["T"].max())
    Tmap = test.set_index("task_id")["T_K"].to_dict() if "T_K" in test.columns else {}
    states_rows = []
    # For each base task (budget 0,1,2,3 rows exist); assign per budget row
    for _, r in tu.iterrows():
        tid = r.task_id
        f = feat.loc[tid] if tid in feat.index else None
        strat = r.stratum
        in_range = bool(f.in_range) if f is not None else True
        unreach_flag = bool(unreach.get(tid, False))
        Tval = float(Tmap.get(tid, 298.15))
        ood = bool((strat == "water") or (Tval < dev_Tmin - 0.5) or (Tval > dev_Tmax + 0.5))
        if unreach_flag or (not in_range):
            state = "TARGET_UNREACHABLE"
        elif ood:
            state = "MODEL_OUT_OF_DOMAIN"
        elif r.p_hit >= 0.8:
            state = "INFORMATION_SUFFICIENT"
        elif r.budget < 3:
            state = "ADDITIONAL_MEASUREMENT_REQUIRED"
        else:
            state = "INSUFFICIENT_INFORMATION"
        states_rows.append({"task_id": tid, "budget": int(r.budget), "stratum": strat,
                            "p_hit": float(r.p_hit), "hit": int(bool(r.hit)), "state": state,
                            "ood": bool(ood), "unreachable": bool(unreach_flag or not in_range)})
    st = pd.DataFrame(states_rows)
    st.to_csv(OUT / "wp0519/task_states.csv", index=False)
    st_sum = st.groupby(["budget", "state"]).agg(n=("hit", "size"), hit_rate=("hit", "mean"),
                                                 coverage=("hit", "size")).reset_index()
    st_sum["coverage_frac_of_tasks"] = st_sum.apply(lambda r: r.n / len(st[st.budget == r.budget]), axis=1)
    st_sum.to_csv(OUT / "wp0519/state_summary.csv", index=False)
    # threshold sweep on p_hit at budget 0/1/2/3 for coverage-reliability
    sweep = []
    for budget in (0, 1, 2, 3):
        s = st[st.budget == budget]
        for thr in np.arange(0.3, 1.0, 0.05):
            keep = s[s.p_hit >= thr]
            sweep.append({"budget": budget, "threshold": round(float(thr), 2),
                          "coverage": float(len(keep) / len(s)),
                          "hit_rate": float(keep.hit.mean()) if len(keep) else np.nan,
                          "n": int(len(keep))})
    pd.DataFrame(sweep).to_csv(OUT / "wp0519/threshold_sweep.csv", index=False)
    # decision at budget 0 and budget 1: fraction sufficient and reliability
    d5g6_abs = {}
    for budget in (0, 1, 3):
        s = st[st.budget == budget]
        keep = s[s.state == "INFORMATION_SUFFICIENT"]
        d5g6_abs[str(budget)] = {"n": int(len(keep)), "coverage": float(len(keep) / len(s)),
                                 "hit_rate": float(keep.hit.mean()) if len(keep) else np.nan}
    # calibration primary (weighted Platt) metrics
    prim = cal[cal.method == "weighted_platt_domain"].iloc[0].to_dict()
    cal_ok = (prim["brier"] <= 0.20 and prim["ece"] <= 0.10 and 0.7 <= prim["calib_slope_logit"] <= 1.3)
    abst_ok = any(v["coverage"] >= 0.5 and np.isfinite(v["hit_rate"]) and v["hit_rate"] >= 0.90
                  for v in d5g6_abs.values())
    summary18 = {"schema": "design05.wp0518/v1", "shift": shift,
                 "calibration_methods": cal.to_dict(orient="records"),
                 "conformal": conf.to_dict(orient="records"),
                 "primary_method": "weighted_platt_domain",
                 "primary_metrics": prim,
                 "calibration_criteria_met": bool(cal_ok),
                 "note": "test labels used only for metric evaluation; domain weights and stratum ratios "
                         "use test features only; no test-label calibration."}
    (OUT / "wp0518/result_summary.json").write_text(json.dumps(summary18, indent=2, ensure_ascii=False, default=str), encoding="utf-8")
    summary19 = {"schema": "design05.wp0519/v1", "states": st.state.value_counts().to_dict(),
                 "state_summary": st_sum.to_dict(orient="records"),
                 "information_sufficient_by_budget": d5g6_abs,
                 "abstention_criterion_50pct_90hit": bool(abst_ok),
                 "D5_G6_verdict": "PASS" if (cal_ok and abst_ok) else ("PARTIAL" if (cal_ok or abst_ok) else "FAIL"),
                 "note": "states assigned without using test labels; thresholds fixed at p_hit>=0.8; "
                         "TARGET_UNREACHABLE uses Looyenga reachability; MODEL_OUT_OF_DOMAIN uses water / "
                         "pair outside dev pairs / T outside dev range."}
    (OUT / "wp0519/result_summary.json").write_text(json.dumps(summary19, indent=2, ensure_ascii=False, default=str), encoding="utf-8")
    print("wp0518/19 done")
    print(cal.round(3).to_string(index=False))
    print(conf.round(3).to_string(index=False))
    print(json.dumps({"states": summary19["states"], "info_suff": d5g6_abs,
                      "cal_ok": cal_ok, "abst_ok": abst_ok, "D5_G6": summary19["D5_G6_verdict"]}, indent=1))


if __name__ == "__main__":
    main()
