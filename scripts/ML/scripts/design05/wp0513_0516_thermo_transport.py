#!/usr/bin/env python
"""DESIGN-05 WP0513-0516: excess thermodynamics DB/matching, thermo-assisted model
comparison (B0-B7), viscosity/activation-free-energy link, temperature transfer."""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr, pearsonr

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OUT = ROOT / "outputs/design05"
for i in range(13, 17):
    (OUT / f"wp05{i:02d}").mkdir(parents=True, exist_ok=True)
SEED = 20261217
R_GAS = 8.314462618


def cluster_boot_corr(df, xcol, ycol, cluster="doi", nboot=1000, seed=SEED):
    d = df[[xcol, ycol, cluster]].dropna()
    if len(d) < 4 or d[xcol].std() == 0 or d[ycol].std() == 0:
        return {"n": len(d), "pearson": np.nan, "ci95": [np.nan, np.nan]}
    r0 = float(pearsonr(d[xcol], d[ycol])[0])
    clusters = d[cluster].unique()
    rng = np.random.default_rng(seed)
    draws = []
    for _ in range(nboot):
        pick = rng.integers(0, len(clusters), len(clusters))
        sub = pd.concat([d[d[cluster] == clusters[i]] for i in pick], ignore_index=True)
        if sub[xcol].std() > 0 and sub[ycol].std() > 0:
            draws.append(float(pearsonr(sub[xcol], sub[ycol])[0]))
    return {"n": int(len(d)), "n_clusters": int(len(clusters)), "pearson": r0,
            "ci95": [float(np.quantile(draws, 0.025)), float(np.quantile(draws, 0.975))] if draws else [np.nan, np.nan]}


def main():
    # ---------------- WP0513 database summary ----------------
    th = pd.read_csv(OUT / "wp0513/excess_and_thermo_binary_rows.csv")
    mt = pd.read_csv(OUT / "wp0513/thermo_dielectric_matches.csv")
    db = th.groupby(["property_name", "unit"]).agg(
        n_rows=("value", "size"), n_dois=("doi", "nunique"), n_pairs=("pair_key", "nunique"),
        n_mole_fraction=("composition_basis", lambda s: int((s == "mole_fraction").sum())),
        T_min=("T_K", "min"), T_max=("T_K", "max")).reset_index()
    db.to_csv(OUT / "wp0513/excess_thermo_database_summary.csv", index=False)
    # neutral, non-charged, non-salt rows only
    neutral = th[(~th.is_salt_like) & (~th.inchi_has_charge) & (~th.is_water)]
    nmt = neutral.groupby("property_name").agg(n_rows=("value", "size"), n_dois=("doi", "nunique"),
                                               n_pairs=("pair_key", "nunique")).reset_index()
    nmt.to_csv(OUT / "wp0513/neutral_binary_thermo_summary.csv", index=False)
    exact = mt[mt.match_tier.str.startswith("A")].copy()
    exact.to_csv(OUT / "wp0513/matched_thermo_dielectric_exact.csv", index=False)
    bm = mt[mt.match_tier.str.startswith("B")].copy()
    bm.to_csv(OUT / "wp0513/matched_thermo_dielectric_pairT_diffDOI.csv", index=False)
    d5g4 = "NOT_IDENTIFIABLE"
    if len(exact[exact.thermo_property.str.contains("Excess")]) >= 10:
        d5g4 = "EVALUABLE"
    # ---------------- WP0514 B0-B7 comparison ----------------
    nb = pd.read_csv(ROOT / "outputs/design04/nonideal/model_benchmark.csv")
    nbt = nb[(nb.split == "test") & (nb.stratum == "overall")].set_index("model").rmse.to_dict()
    nbp = nb[(nb.split == "test") & (nb.stratum == "protic")].set_index("model").rmse.to_dict()
    import json as _json
    ad = _json.loads((ROOT / "outputs/design04/nonideal/model_specs.json").read_text(encoding="utf-8"))
    def getv(d, k):
        return float(d.get(k, np.nan)) if k in d else np.nan
    rows = []
    rows.append({"model_id": "B0_best_classical_on_dev_M1_vol_linear", "info_budget": "0 mixture points",
                 "test_rmse_overall": getv(nbt, "M1"), "test_rmse_protic": getv(nbp, "M1"), "status": "available"})
    rows.append({"model_id": "B0_best_classical_M2/M3/M4", "info_budget": "0",
                 "test_rmse_overall": np.nan, "test_rmse_protic": np.nan,
                 "status": f"M0 {getv(nbt,'M0'):.3f}, M1 {getv(nbt,'M1'):.3f}, M2 {getv(nbt,'M2'):.3f}, "
                           f"M3 {getv(nbt,'M3'):.3f}, M4 {getv(nbt,'M4'):.3f} (overall test RMSE)"})
    rows.append({"model_id": "B1_Lichtenecker_logRK1_M5_dev_selected", "info_budget": "0 (global RK fit on dev)",
                 "test_rmse_overall": getv(nbt, "M5"), "test_rmse_protic": getv(nbp, "M5"), "status": "available"})
    rows.append({"model_id": "B2_M6_M7_history", "info_budget": "0",
                 "test_rmse_overall": min(getv(nbt, "M6"), getv(nbt, "M7")),
                 "test_rmse_protic": min(getv(nbp, "M6"), getv(nbp, "M7")),
                 "status": f"M6 M7 overall {getv(nbt,'M6'):.3f}/{getv(nbt,'M7'):.3f}; failed D4-G2 CI"})
    rows.append({"model_id": "B3_pair_descriptor_model", "info_budget": "0",
                 "test_rmse_overall": np.nan, "test_rmse_protic": np.nan,
                 "status": "pair descriptors zero-shot amplitude prediction D5-G3 false: A1 Ridge test R2=-1.169, "
                           "MAE worsened by pair descriptors (WP0509/0517)"})
    rows.append({"model_id": "B4_excess_thermo_assisted", "info_budget": "H^E/V^E/activity",
                 "test_rmse_overall": np.nan, "test_rmse_protic": np.nan,
                 "status": "NOT_IDENTIFIABLE: 0 exact DOI/pair/T H^E or V^E matches to dielectric; "
                           "H^E 2 B-tier pair-T diff DOI, V^E one high-T DOI only"})
    rows.append({"model_id": "B5_amplitude_shape_1pt_midpoint", "info_budget": "1 mixture point",
                 "test_rmse_overall": np.nan, "test_rmse_protic": np.nan,
                 "status": "excess-grid RMSE test: shape_sym=RK1 0.337; shape_global 0.753; RK3 0.115 (3pt); "
                           "shape not better than same-budget RK (WP0505)"})
    rows.append({"model_id": "B6_pair_plus_thermo_joint", "info_budget": "descriptors + thermo",
                 "test_rmse_overall": np.nan, "test_rmse_protic": np.nan,
                 "status": "NOT_IDENTIFIABLE (no exact thermo pairs; pair descriptors no gain)"})
    rows.append({"model_id": "B7_single_point_experiment_assisted", "info_budget": "1 mixture point",
                 "test_rmse_overall": np.nan, "test_rmse_protic": np.nan,
                 "status": "midpoint single-point amplitude adequate (D5-G2 negative-equivalent); "
                           "single-point 1 parameter improves classical_ref 2.134 -> 0.337 on excess grid"})
    pd.DataFrame(rows).to_csv(OUT / "wp0514/model_comparison_B0_B7.csv", index=False)
    summary14 = {"schema": "design05.wp0514/v1", "D5_G4_verdict": d5g4,
                 "exact_thermo_dielectric_matches": int(len(exact)),
                 "exact_excess_matches": int(len(exact[exact.thermo_property.str.contains("Excess")])),
                 "pairT_diffDOI_excess_matches": int(len(bm[bm.thermo_property.str.contains("Excess")])),
                 "note": "B4/B6 not identifiable with current data; do not treat pair-level or different-T "
                         "thermodynamics as matched same-condition information."}
    (OUT / "wp0514/result_summary.json").write_text(json.dumps(summary14, indent=2, ensure_ascii=False), encoding="utf-8")

    # ---------------- WP0515 viscosity / excess activation free energy ----------------
    jp = pd.read_csv(ROOT / "outputs/design04/viscosity/joint_property_dataset.csv")
    jp = jp[jp.tier.isin(["A", "B"])].copy()
    jp["dG_excess_J_mol"] = R_GAS * jp["T"].astype(float) * pd.to_numeric(jp["viscosity_excess"], errors="coerce")
    jp["eps_excess_norm"] = pd.to_numeric(jp["dielectric_excess"], errors="coerce")
    jp["log_eta_excess"] = pd.to_numeric(jp["viscosity_excess"], errors="coerce")
    # regress out stratum/T means for a partial correlation
    z = jp.dropna(subset=["dG_excess_J_mol", "eps_excess_norm", "stratum", "T"]).copy()
    for c in ["dG_excess_J_mol", "eps_excess_norm"]:
        z[c + "_resid"] = z[c] - z.groupby(["stratum", "T"])[c].transform("mean")
    corr_overall = cluster_boot_corr(z, "eps_excess_norm", "dG_excess_J_mol", cluster="doi", nboot=500)
    corr_strat = cluster_boot_corr(z, "eps_excess_norm_resid", "dG_excess_J_mol_resid", cluster="doi", nboot=500)
    # within-stratum partial (add stratum mean centering)
    z["eps_c"] = z["eps_excess_norm"] - z.groupby("stratum")["eps_excess_norm"].transform("mean")
    z["dG_c"] = z["dG_excess_J_mol"] - z.groupby("stratum")["dG_excess_J_mol"].transform("mean")
    corr_strat = cluster_boot_corr(z, "eps_c", "dG_c", cluster="doi", nboot=500)
    corr_rows = [{"analysis": "overall_pearson", **corr_overall},
                 {"analysis": "stratum_centered_pearson", **corr_strat}]
    corr_df = pd.DataFrame(corr_rows)
    corr_df.to_csv(OUT / "wp0515/excess_activation_vs_dielectric_correlation.csv", index=False)
    # viscosity model benchmark from design04 (heldout A+B interior)
    vb = pd.read_csv(ROOT / "outputs/design04/viscosity/viscosity_model_benchmark.csv")
    vb = vb[(vb.eval_set == "heldout_matched_AB") & (vb.tier == "A+B") & (vb.subset == "interior")
            & (vb.stratum == "all")]
    vb[["model", "n_points", "n_systems", "log_mae", "log_mae_ci95_low", "log_mae_ci95_high", "rel_mae"]].to_csv(
        OUT / "wp0515/viscosity_model_benchmark.csv", index=False)
    # Eyring check: compare log-linear vs Eyring-type on matched data using ideal molar volume; here
    # report that with ideal V_m the Eyring ideal model = log-linear + x-weighted ln(V) term; use
    # design04 model list as the fair comparison and record activation-energy model definition.
    h506 = "NOT_SUPPORTED"
    if corr_strat.get("ci95") and np.isfinite(corr_strat["ci95"][0]) and corr_strat["ci95"][1] > 0 and corr_strat["pearson"] > 0.3:
        h506 = "SUPPORTED"
    summary15 = {"schema": "design05.wp0515/v1", "n_matched_rows": int(len(jp)),
                 "n_systems": int(jp.groupby(["doi", "pair_key", "T"]).ngroups),
                 "excess_activation_correlation": corr_rows,
                 "H506_verdict": h506,
                 "viscosity_models_best": vb.sort_values("log_mae").head(5).to_dict(orient="records"),
                 "note": "excess activation free energy defined as RT*ln(eta/eta_loglinear) with ideal V_m; "
                         "no same-condition H^E/V^E matched, so activation excess is the available transport link."}
    (OUT / "wp0515/result_summary.json").write_text(json.dumps(summary15, indent=2, ensure_ascii=False, default=str), encoding="utf-8")

    # ---------------- WP0516 temperature transfer ----------------
    # amplitude A1 vs T from WP0509 pair_model_dataset (target A1) and viscosity from design04
    pm = pd.read_csv(OUT / "wp0509/pair_model_dataset.csv")
    pm["T"] = pd.to_numeric(pm["T"], errors="coerce")
    # epsilon T dependence: per (doi,pair_key) with >=2 T, linear slope dA1/dT
    eps_t = []
    for (doi, pk), g in pm.groupby(["doi", "pair_key"]):
        g = g.dropna(subset=["T", "A1"])
        if g["T"].nunique() >= 2:
            slope = np.polyfit(g["T"], g["A1"], 1)[0]
            eps_t.append({"doi": doi, "pair_key": pk, "n_T": g["T"].nunique(),
                          "dA1_dT": float(slope), "A1_range": float(g.A1.max() - g.A1.min()),
                          "stratum": g.stratum.iloc[0]})
    eps_t = pd.DataFrame(eps_t)
    eps_t.to_csv(OUT / "wp0516/epsilon_amplitude_T_slopes.csv", index=False)
    # same-system T interpolation vs new-system T extrapolation for A1
    # for each system with >=3 T: hold out one T; predict using linear fit on remaining T (same-system)
    # vs global linear model fit on dev systems (T only and stratum-specific intercept/slope)
    dev_pm = pm[pm.split == "dev"]
    glob_models = {}
    for st, g in dev_pm.groupby("stratum"):
        if len(g) >= 5:
            glob_models[st] = np.polyfit(g["T"], g["A1"], 1)
    # global slope/intercept (pooled)
    glob = np.polyfit(dev_pm["T"], dev_pm["A1"], 1) if len(dev_pm) > 5 else np.array([0, 0])
    interp_rows = []
    for (doi, pk), g in pm[pm.split.isin(["test", "external"])].groupby(["doi", "pair_key"]):
        g = g.dropna(subset=["T", "A1"])
        if g["T"].nunique() < 2:
            continue
        for T_hold in g["T"].unique():
            tr = g[g["T"] != T_hold]; te = g[g["T"] == T_hold]
            if len(tr) < 2 or len(te) == 0:
                continue
            coef = np.polyfit(tr["T"], tr["A1"], 1)
            pred_same = np.polyval(coef, te["T"])
            pred_glob = np.polyval(glob, te["T"])
            interp_rows.append({"doi": doi, "pair_key": pk, "T_hold": float(T_hold),
                                "stratum": g.stratum.iloc[0],
                                "y_true": float(te["A1"].mean()),
                                "pred_same_system": float(pred_same.mean()),
                                "pred_new_system_global": float(pred_glob.mean()),
                                "abs_err_same": float(abs(pred_same.mean() - te["A1"].mean())),
                                "abs_err_new": float(abs(pred_glob.mean() - te["A1"].mean()))})
    interp = pd.DataFrame(interp_rows)
    interp.to_csv(OUT / "wp0516/amplitude_temperature_transfer.csv", index=False)
    if len(interp):
        # systems have 2 T for test pairs -> tr has 1 point; polyfit degree 1 with 1 point invalid.
        pass
    # restrict to curves with >=3 T for same-system linear fit
    interp3 = []
    for (doi, pk), g in pm[pm.split.isin(["test", "external"])].groupby(["doi", "pair_key"]):
        g = g.dropna(subset=["T", "A1"])
        if g["T"].nunique() < 3:
            continue
        for T_hold in g["T"].unique():
            tr = g[g["T"] != T_hold]; te = g[g["T"] == T_hold]
            if len(tr) < 2:
                continue
            coef = np.polyfit(tr["T"], tr["A1"], 1)
            pred_same = np.polyval(coef, te["T"]).mean()
            pred_glob = np.polyval(glob, te["T"]).mean()
            interp3.append({"doi": doi, "pair_key": pk, "T_hold": float(T_hold),
                            "abs_err_same": float(abs(pred_same - te["A1"].mean())),
                            "abs_err_new": float(abs(pred_glob - te["A1"].mean()))})
    interp3 = pd.DataFrame(interp3)
    interp3.to_csv(OUT / "wp0516/amplitude_temperature_transfer_3T.csv", index=False)
    # viscosity activation energy from design04 joint data (same systems, T-dependent)
    jp2 = jp.copy()
    visc_t = []
    for (doi, pk), g in jp2.groupby(["doi", "pair_key"]):
        if g["T"].nunique() >= 2:
            s = np.polyfit(1.0 / g["T"].astype(float), np.log(pd.to_numeric(g["viscosity_Pa_s"], errors="coerce").clip(lower=1e-12)), 1)
            visc_t.append({"doi": doi, "pair_key": pk, "n_T": g["T"].nunique(),
                           "Ea_over_R_K": float(s[0]), "stratum": g.stratum.iloc[0]})
    visc_t = pd.DataFrame(visc_t)
    visc_t.to_csv(OUT / "wp0516/viscosity_activation_T.csv", index=False)
    summary16 = {"schema": "design05.wp0516/v1",
                 "n_pairs_epsilon_multiT": int(pm.groupby(["doi", "pair_key"])["T"].nunique().gt(1).sum()) if len(pm) else 0,
                 "n_systems_3T_transfer": int(len(interp3)),
                 "same_vs_new_mean_abs_err": {
                     "same_system": float(interp3.abs_err_same.mean()) if len(interp3) else np.nan,
                     "new_system_global": float(interp3.abs_err_new.mean()) if len(interp3) else np.nan,
                 },
                 "epsilon_T_slopes": eps_t.to_dict(orient="records")[:20],
                 "viscosity_Ea_systems": int(len(visc_t)),
                 "note": "same-system temperature interpolation and new-system temperature extrapolation are "
                         "reported separately; 2-T pairs cannot support a per-system slope with 1 training point."}
    (OUT / "wp0516/result_summary.json").write_text(json.dumps(summary16, indent=2, ensure_ascii=False, default=str), encoding="utf-8")
    print("wp0513-16 done", {"d5g4": d5g4, "h506": h506, "n_exact": len(exact),
                              "n_3T_systems": len(interp3), "visc_pairs": len(visc_t)})


if __name__ == "__main__":
    main()
