#!/usr/bin/env python
"""DESIGN-05 WP0509 + WP0517: cheap pairwise physical descriptors and cross-scale
information-level ablation for mixture excess response.

Features are generated without using any target-mixture measurement.  Dev systems are
used for fitting; historical test and new external systems are confirmations only.
Levels L0 structure, L1 static electronic, L2 polarization, L3 legal L4 pair
interaction, L5 excess thermodynamics (not identifiable), L6 single measurement.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.interpolate import PchipInterpolator
from sklearn.linear_model import Ridge
from sklearn.ensemble import RandomForestRegressor
from sklearn.preprocessing import StandardScaler
from rdkit import Chem
from rdkit.Chem import Descriptors, rdMolDescriptors, Crippen

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OUT = ROOT / "outputs/design05"
W9 = OUT / "wp0509"; W17 = OUT / "wp0517"
W9.mkdir(parents=True, exist_ok=True); W17.mkdir(parents=True, exist_ok=True)
HG = ROOT / "data/design04/repoA_handoff"
SEED = 20261217
GRID = np.round(np.linspace(0.05, 0.95, 19), 4)


def load_union():
    u = pd.read_csv(HG / "cross_repo_identity_union.csv")
    c = pd.read_csv(HG / "core239_microphysics.csv").set_index("inchikey")
    w = pd.read_csv(HG / "w21_246_microphysics.csv").set_index("inchikey")
    return u, c, w


def mol_features(ik, smi_map, c239, w21):
    smi = smi_map.get(ik)
    out = {"ik": ik, "has_smiles": bool(isinstance(smi, str) and len(smi) > 0)}
    m = Chem.MolFromSmiles(smi) if out["has_smiles"] else None
    if m is not None:
        out.update({
            "MW": Descriptors.MolWt(m), "TPSA": rdMolDescriptors.CalcTPSA(m),
            "HBD": rdMolDescriptors.CalcNumHBD(m), "HBA": rdMolDescriptors.CalcNumHBA(m),
            "RotB": rdMolDescriptors.CalcNumRotatableBonds(m),
            "Rings": rdMolDescriptors.CalcNumRings(m),
            "AroRings": rdMolDescriptors.CalcNumAromaticRings(m),
            "Fsp3": rdMolDescriptors.CalcFractionCSP3(m), "LogP": Crippen.MolLogP(m),
            "Heavy": m.GetNumHeavyAtoms(),
        })
        try:
            from rdkit.Chem import AllChem
            mh = Chem.AddHs(m)
            AllChem.ComputeGasteigerCharges(mh)
            q = np.array([float(a.GetProp("_GasteigerCharge")) for a in mh.GetAtoms()
                          if a.GetAtomicNum() > 1 and abs(float(a.GetProp("_GasteigerCharge"))) < 10], float)
            out.update({"q_absmax": float(np.max(np.abs(q))) if len(q) else np.nan,
                        "q_rms": float(np.sqrt(np.mean(q ** 2))) if len(q) else np.nan,
                        "q_possum": float(np.sum(q[q > 0])) if len(q) else np.nan,
                        "q_negsum": float(np.sum(q[q < 0])) if len(q) else np.nan})
        except Exception:
            pass
    for c in ["gfn2_dipole_D", "gfn2_polarizability_au", "gfn2_homo_ev", "gfn2_lumo_ev",
              "gfn2_gap_ev", "orca_sp_dipole_D", "orca_sp_polarizability_au", "orca_sp_gap_ev"]:
        out[c] = np.nan
    if ik in c239.index:
        r = c239.loc[ik]
        for c in ["gfn2_dipole_D", "gfn2_polarizability_au", "gfn2_homo_ev", "gfn2_lumo_ev",
                  "gfn2_gap_ev", "orca_sp_dipole_D", "orca_sp_polarizability_au", "orca_sp_gap_ev"]:
            if c in c239.columns:
                out[c] = r.get(c, np.nan)
    for c in ["gfn2_D_orb_gas_ev", "gfn2_D_IP_gas_ev", "gfn2_environment_amp_free_ev"]:
        out[c] = np.nan
    if ik in w21.index:
        r = w21.loc[ik]
        for c in ["gfn2_D_orb_gas_ev", "gfn2_D_IP_gas_ev", "gfn2_environment_amp_free_ev"]:
            if c in w21.columns:
                out[c] = r.get(c, np.nan)
    return out


def build_pair_table():
    dev = pd.read_csv(OUT / "common/dev_mixture.csv") if False else pd.read_csv(ROOT / "outputs/design04/common/dev_mixture.csv")
    test = pd.read_csv(ROOT / "outputs/design04/common/test_mixture.csv")
    ext = pd.read_csv(OUT / "wp0504/external_curves.csv")
    u, c239, w21 = load_union()
    smi = dict(zip(u.inchikey, u.canonical_smiles))
    for d in (dev, test):
        for ikc, sc in [("ik_a", "smiles_a"), ("ik_b", "smiles_b")]:
            if sc in d.columns:
                for k, s in zip(d[ikc], d[sc]):
                    if isinstance(s, str):
                        smi.setdefault(k, s)
    # molecule table for all iks in pairs
    pairs = {}
    for d in (dev, test):
        d = d.copy()
        d["pair_key"] = d.ik_a + "|" + d.ik_b
        for pk in d.pair_key.unique():
            pairs[pk] = tuple(pk.split("|"))
    for pk in ext.pair_key.unique():
        pairs[pk] = tuple(pk.split("|"))
    molf = {}
    for ik in sorted({ik for pair in pairs.values() for ik in pair}):
        molf[ik] = mol_features(ik, smi, c239, w21)
    mol = pd.DataFrame(molf.values())
    rows = []
    for pk, (a, b) in pairs.items():
        ma = molf.get(a, {}); mb = molf.get(b, {})
        r = {"pair_key": pk, "ik_a": a, "ik_b": b}
        for c in ["MW", "TPSA", "HBD", "HBA", "RotB", "Rings", "AroRings", "Fsp3", "LogP",
                  "Heavy", "q_absmax", "q_rms", "q_possum", "q_negsum",
                  "gfn2_dipole_D", "gfn2_polarizability_au", "gfn2_homo_ev", "gfn2_lumo_ev",
                  "gfn2_gap_ev", "orca_sp_dipole_D", "orca_sp_polarizability_au", "orca_sp_gap_ev",
                  "gfn2_D_orb_gas_ev", "gfn2_D_IP_gas_ev", "gfn2_environment_amp_free_ev"]:
            xa = ma.get(c, np.nan); xb = mb.get(c, np.nan)
            r[c + "_mean"] = float(np.nanmean([xa, xb])) if np.isfinite([xa, xb]).any() else np.nan
            r[c + "_diff"] = float(abs(xa - xb)) if np.isfinite(xa) and np.isfinite(xb) else np.nan
        # explicitly pairwise interaction descriptors (L4)
        r["hb_complement"] = float((np.nan_to_num(ma.get("HBD")) * np.nan_to_num(mb.get("HBA"))
                                    + np.nan_to_num(mb.get("HBD")) * np.nan_to_num(ma.get("HBA"))))
        r["hb_sum"] = float(np.nan_to_num(ma.get("HBD")) + np.nan_to_num(mb.get("HBD")))
        r["hba_sum"] = float(np.nan_to_num(ma.get("HBA")) + np.nan_to_num(mb.get("HBA")))
        r["dipole_product"] = float(np.nan_to_num(ma.get("gfn2_dipole_D")) * np.nan_to_num(mb.get("gfn2_dipole_D")))
        r["polarizability_product"] = float(np.nan_to_num(ma.get("gfn2_polarizability_au")) * np.nan_to_num(mb.get("gfn2_polarizability_au")))
        r["size_ratio"] = float(max(np.nan_to_num(ma.get("MW")), 1e-9) / max(np.nan_to_num(mb.get("MW")), 1e-9))
        r["logp_diff"] = float(abs(np.nan_to_num(ma.get("LogP")) - np.nan_to_num(mb.get("LogP"))))
        r["charge_polarity_diff"] = float(abs(np.nan_to_num(ma.get("q_absmax")) - np.nan_to_num(mb.get("q_absmax"))))
        r["has_dipole"] = int(np.isfinite(ma.get("gfn2_dipole_D")) and np.isfinite(mb.get("gfn2_dipole_D")))
        r["has_polarizability"] = int(np.isfinite(ma.get("gfn2_polarizability_au")) and np.isfinite(mb.get("gfn2_polarizability_au")))
        r["has_li"] = int(np.isfinite(ma.get("gfn2_D_orb_gas_ev")) and np.isfinite(mb.get("gfn2_D_orb_gas_ev")))
        rows.append(r)
    pt = pd.DataFrame(rows)
    pt.to_csv(W9 / "pair_descriptors.csv", index=False)
    return pt, dev, test, ext


def curve_targets():
    """Recompute curve excess on GRID and dev SVD shape basis; return per-curve targets."""
    frames = []
    for name, path in [("dev", ROOT / "outputs/design04/common/dev_mixture.csv"),
                       ("test", ROOT / "outputs/design04/common/test_mixture.csv")]:
        d = pd.read_csv(path); d["split"] = name
        d = d.rename(columns={"epsilon_meas": "eps"})
        d["T"] = d["T"].astype(float)
        frames.append(d)
    ext = pd.read_csv(OUT / "wp0504/external_curves.csv").rename(
        columns={"x_mole": "x_a", "phi_ideal": "phi_a", "T_K": "T"})
    ext["split"] = "external"
    allc = pd.concat([f[["split", "doi", "pair_key", "T", "stratum", "x_a", "phi_a", "eps",
                         "eps_a", "eps_b"]] for f in frames + [ext]], ignore_index=True)
    curves = []
    for (split, doi, pk, T), g in allc.groupby(["split", "doi", "pair_key", "T"]):
        g = g.sort_values("x_a").drop_duplicates("x_a")
        if len(g) < 5:
            continue
        e1 = float(g.eps_a.iloc[0]); e2 = float(g.eps_b.iloc[0])
        x = g.x_a.to_numpy(float); eps = g.eps.to_numpy(float); phi = g.phi_a.to_numpy(float)
        if not (np.isfinite(e1) and np.isfinite(e2) and np.isfinite(phi).all()):
            continue
        fref = phi * e1 + (1 - phi) * e2  # vol_linear, selected on dev in WP0505
        E = eps - fref
        xx = np.concatenate([[0.0], x, [1.0]]); EE = np.concatenate([[0.0], E, [0.0]])
        ud, inv = np.unique(np.round(xx, 10), return_inverse=True)
        Ee = np.bincount(inv, weights=EE) / np.bincount(inv)
        try:
            Eg = PchipInterpolator(ud, Ee, extrapolate=True)(GRID)
        except Exception:
            continue
        curves.append({"split": split, "doi": doi, "pair_key": pk, "T": float(T),
                       "stratum": str(g.stratum.iloc[0]), "Egrid": Eg,
                       "eps_a": e1, "eps_b": e2, "n_points": len(g)})
    return curves


def model_eval(df, feature_cols, target, model_name, train_mask, test_mask):
    Xtr = df.loc[train_mask, feature_cols].apply(pd.to_numeric, errors="coerce")
    Xte = df.loc[test_mask, feature_cols].apply(pd.to_numeric, errors="coerce")
    med = Xtr.median(); med = med.fillna(0.0)
    miss_tr = Xtr.isna().astype(int); miss_te = Xte.isna().astype(int)
    Xtr = Xtr.fillna(med).to_numpy(float); Xte = Xte.fillna(med).to_numpy(float)
    if feature_cols is not None:
        add = [c for c in Xtr.shape[1] * [0]] if False else []
    ytr = df.loc[train_mask, target].to_numpy(float); yte = df.loc[test_mask, target].to_numpy(float)
    oktr = np.isfinite(ytr); okte = np.isfinite(yte)
    if model_name == "ridge":
        mdl = Ridge(alpha=10.0)
    else:
        mdl = RandomForestRegressor(n_estimators=300, min_samples_leaf=3, random_state=SEED, n_jobs=-1)
    mdl.fit(Xtr[oktr], ytr[oktr])
    pred = mdl.predict(Xte)
    err = np.abs(pred - yte)
    sse = np.sum((pred[okte] - yte[okte]) ** 2); sst = np.sum((yte[okte] - yte[okte].mean()) ** 2)
    return pred, float(np.mean(err[okte])), float(1 - sse / max(sst, 1e-12))


def bootstrap_mae_delta(df, cols_a, cols_b, target, split="test", model="ridge", nboot=1000, seed=SEED):
    tr = df.split == "dev"; te = df.split == split
    pa, ma, _ = model_eval(df, cols_a, target, model, tr, te)
    pb, mb, _ = model_eval(df, cols_b, target, model, tr, te)
    y = df.loc[te, target].to_numpy(float)
    doi = df.loc[te, "doi"].to_numpy()
    d_abs = np.abs(pa - y) - np.abs(pb - y)
    clusters = np.unique(doi)
    vals = {c: d_abs[doi == c] for c in clusters}
    rng = np.random.default_rng(seed)
    draws = []
    for _ in range(nboot):
        pick = rng.integers(0, len(clusters), len(clusters))
        draws.append(np.mean(np.concatenate([vals[clusters[i]] for i in pick])))
    return {"mae_a": ma, "mae_b": mb, "delta_mae_a_minus_b": float(np.mean(d_abs)),
            "ci95": [float(np.quantile(draws, 0.025)), float(np.quantile(draws, 0.975))],
            "n_clusters": int(len(clusters)), "n": int(len(y))}


def main():
    pt, dev, test, ext = build_pair_table()
    curves = curve_targets()
    # dev shape basis
    Ddev = np.array([c["Egrid"] for c in curves if c["split"] == "dev"])
    _, s, Vt = np.linalg.svd(Ddev, full_matrices=False)
    modes = Vt[:3]
    rows = []
    for c in curves:
        Eg = c["Egrid"]
        row = {k: c[k] for k in ["split", "doi", "pair_key", "T", "stratum", "eps_a", "eps_b"]}
        row["A1"] = float(Eg @ modes[0])
        row["A2"] = float(Eg @ modes[1])
        row["A3"] = float(Eg @ modes[2])
        row["contrast_rel"] = float(abs(np.log(c["eps_a"] / c["eps_b"])))
        row["contrast_abs"] = abs(c["eps_a"] - c["eps_b"])
        rows.append(row)
    df = pd.DataFrame(rows).merge(pt.drop(columns=["ik_a", "ik_b"]), on="pair_key", how="left")
    df["is_protic"] = (df.stratum == "protic").astype(int)
    df["is_water"] = (df.stratum == "water").astype(int)
    df["T_scaled"] = (df["T"] - 298.15) / 10.0
    df.to_csv(W9 / "pair_model_dataset.csv", index=False)
    # feature sets
    L0 = ["MW_mean", "MW_diff", "TPSA_mean", "TPSA_diff", "HBD_mean", "HBD_diff", "HBA_mean",
          "HBA_diff", "RotB_mean", "RotB_diff", "Rings_mean", "AroRings_mean", "Fsp3_mean",
          "LogP_mean", "LogP_diff", "Heavy_mean", "is_protic", "is_water", "T_scaled",
          "contrast_rel", "contrast_abs", "hb_sum", "hba_sum"]
    L0_mol = ["MW_mean", "MW_diff", "TPSA_mean", "TPSA_diff", "HBD_mean", "HBD_diff", "HBA_mean",
              "HBA_diff", "RotB_mean", "RotB_diff", "Rings_mean", "AroRings_mean", "Fsp3_mean",
              "LogP_mean", "LogP_diff", "Heavy_mean", "is_protic", "is_water", "T_scaled"]
    L2 = ["gfn2_dipole_D_mean", "gfn2_dipole_D_diff", "gfn2_polarizability_au_mean",
          "gfn2_polarizability_au_diff", "gfn2_gap_ev_mean", "gfn2_gap_ev_diff",
          "orca_sp_dipole_D_mean", "orca_sp_polarizability_au_mean", "orca_sp_gap_ev_mean"]
    L3 = ["gfn2_D_orb_gas_ev_mean", "gfn2_D_IP_gas_ev_mean", "gfn2_environment_amp_free_ev_mean"]
    L4 = ["hb_complement", "dipole_product", "polarizability_product", "size_ratio",
          "logp_diff", "charge_polarity_diff", "q_absmax_mean", "q_absmax_diff",
          "q_rms_mean", "q_rms_diff", "q_possum_mean", "q_negsum_mean"]
    levels = {
        "L0_structure": L0,
        "L1_static_electronic": L0 + L2,
        "L2_polarization": L0 + L2,
        "L3_coordination": L0 + L2 + L3,
        "L4_pair_interactions": L0 + L2 + L3 + L4,
    }
    # NOTE L1/L2 split not meaningful with the current descriptor availability; define explicitly
    levels = {
        "L0_structure": L0,
        "L1_static_electronic": L0 + ["gfn2_gap_ev_mean", "gfn2_gap_ev_diff",
                                       "orca_sp_gap_ev_mean", "gfn2_dipole_D_mean", "gfn2_dipole_D_diff",
                                       "orca_sp_dipole_D_mean"],
        "L2_polarization": L0 + ["gfn2_gap_ev_mean", "gfn2_gap_ev_diff", "orca_sp_gap_ev_mean",
                                 "gfn2_dipole_D_mean", "gfn2_dipole_D_diff", "orca_sp_dipole_D_mean",
                                 "gfn2_polarizability_au_mean", "gfn2_polarizability_au_diff",
                                 "orca_sp_polarizability_au_mean"],
        "L3_coordination": L0 + ["gfn2_gap_ev_mean", "gfn2_gap_ev_diff", "gfn2_dipole_D_mean",
                                 "gfn2_dipole_D_diff", "gfn2_polarizability_au_mean",
                                 "gfn2_polarizability_au_diff", "gfn2_D_orb_gas_ev_mean",
                                 "gfn2_D_IP_gas_ev_mean", "gfn2_environment_amp_free_ev_mean"],
        "L4_pair_interactions": L0 + ["gfn2_dipole_D_mean", "gfn2_dipole_D_diff",
                                      "gfn2_polarizability_au_mean", "gfn2_polarizability_au_diff",
                                      "gfn2_gap_ev_mean", "gfn2_gap_ev_diff"] + L4,
    }
    bench = []
    for tgt in ["A1", "A2", "A3"]:
        for lev, cols in levels.items():
            for mdl in ["ridge", "rf"]:
                for split in ["test", "external"]:
                    tr = df.split == "dev"; te = df.split == split
                    if te.sum() < 3:
                        continue
                    _, mae, r2 = model_eval(df, cols, tgt, mdl, tr, te)
                    bench.append({"target": tgt, "level": lev, "model": mdl, "split": split,
                                  "n_train": int(tr.sum()), "n_test": int(te.sum()),
                                  "mae": mae, "r2": r2})
    bench = pd.DataFrame(bench)
    bench.to_csv(W17 / "cross_scale_mixture_benchmark.csv", index=False)
    # contrasts L4 vs L0, L2 vs L0, L3 vs L2 (test, ridge, A1)
    cont_rows = []
    for tgt in ["A1", "A2", "A3"]:
        for mdl in ["ridge", "rf"]:
            for split in ["test", "external"]:
                if (df.split == split).sum() < 3:
                    continue
                for a, b in [("L4_pair_interactions", "L0_structure"),
                             ("L2_polarization", "L0_structure"),
                             ("L3_coordination", "L2_polarization"),
                             ("L1_static_electronic", "L0_structure")]:
                    res = bootstrap_mae_delta(df, levels[a], levels[b], tgt, split=split, model=mdl, nboot=500)
                    res.update({"target": tgt, "model": mdl, "split": split, "level_a": a, "level_b": b})
                    cont_rows.append(res)
    cont = pd.DataFrame(cont_rows)
    cont.to_csv(W17 / "cross_scale_contrasts.csv", index=False)
    # zero-shot amplitude prediction quality (L0/L4) and single-measurement benchmark reference
    L6_rows = []
    for split in ["test", "external"]:
        sub = df[df.split == split]
        if not len(sub):
            continue
        # single measurement at 0.5 from WP0507: use A1_hat = Egrid(mid)/s1(mid); we don't have Egrid here; proxy:
        L6_rows.append({"split": split, "n_systems": int(len(sub))})
    # summary
    def best(lev, tgt="A1", mdl="ridge", split="test"):
        r = bench[(bench.level == lev) & (bench.target == tgt) & (bench.model == mdl) & (bench.split == split)]
        return r.iloc[0].to_dict() if len(r) else None
    d5g3_hit = False
    c_l4_l0 = cont[(cont.level_a == "L4_pair_interactions") & (cont.level_b == "L0_structure")
                   & (cont.target == "A1") & (cont.model == "ridge") & (cont.split == "test")]
    if len(c_l4_l0):
        row = c_l4_l0.iloc[0]
        d5g3_hit = bool(row["delta_mae_a_minus_b"] < 0 and row["ci95"][1] < 0 and
                        abs(row["delta_mae_a_minus_b"]) / max(row["mae_b"], 1e-12) >= 0.10)
    summary = {
        "schema": "design05.wp0509_0517/v1",
        "n_curves": {k: int(v) for k, v in df.groupby("split").size().items()},
        "feature_coverage": {
            "has_dipole": int(df.has_dipole.sum()) if "has_dipole" in df else None,
            "has_polarizability": int(df.has_polarizability.sum()) if "has_polarizability" in df else None,
            "has_li": int(df.has_li.sum()) if "has_li" in df else None,
            "n_total": int(len(df)),
        },
        "levels": list(levels.keys()),
        "L5_thermo": "NOT_IDENTIFIABLE: no same DOI/pair/T H^E/V^E matched to dielectric (WP0513)",
        "L7_liquid_simulation": "BLOCKED: no validated polarizable MD (WP0521)",
        "L6_single_measurement": "evaluated in WP0507: midpoint single point adequate; shape-optimal not better",
        "D5_G3_pair_descriptor_gain": bool(d5g3_hit),
        "primary_contrast_L4_vs_L0_A1_ridge_test": c_l4_l0.iloc[0].to_dict() if len(c_l4_l0) else None,
        "best_A1_ridge_test": {lev: best(lev) for lev in levels},
        "note": "L0-L4 are information-level feature sets evaluated on the same systems/folds with limited "
                "descriptor coverage (GFN2/ORCA/core239: dipole/polarizability missing for many pairs); "
                "all target mixture information is held out; L1/L2 split is operational, not fundamental.",
    }
    (W9 / "result_summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8")
    (W17 / "result_summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(summary, indent=1, default=str)[:1800])


if __name__ == "__main__":
    main()
