#!/usr/bin/env python
"""Cross-repo P-track using the committed A 1A contract package (release 23149a3, manifest 6fde87c3...):
pure epsilon/viscosity transfer and D05 mixture pair transfer under legal-Li masking, fixed folds/tuning."""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.linear_model import Ridge

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts/cross_repo_v1")); sys.path.insert(0, str(ROOT / "scripts/design04")); sys.path.insert(0, str(ROOT / "scripts/design01"))
import mlfix  # noqa: E402
from contract import OUT, validate_package, sha256_file  # noqa: E402

A_EXPORT = Path(r"E:\Claude Code\电解液溶剂-HB\电解液溶剂HB-Code-cross-repo-1a\outputs\cross_repo_v1\export")
MET = OUT / "metrics"; MET.mkdir(parents=True, exist_ok=True)


def load_a_features():
    mol = pd.read_csv(A_EXPORT / "MOLECULE_IDENTITY_MASTER.csv", dtype=str)
    cat = pd.read_csv(A_EXPORT / "FEATURE_CATALOG.csv", dtype=str)
    fv = pd.read_csv(A_EXPORT / "FEATURE_VALUES.csv", dtype=str)
    fv["eligible_b"] = fv["eligible"].str.strip().str.lower().map({"true": True, "false": False})
    fv["value"] = pd.to_numeric(fv["value"], errors="coerce")
    keep = fv[(fv["eligible_b"] == True) & (fv["qc_grade"] == "QC-A")].copy()
    keep = keep.merge(mol[["molecule_id", "standard_inchikey"]], on="molecule_id", how="left")
    keep = keep.dropna(subset=["standard_inchikey", "value", "feature_id"])
    piv = keep.pivot_table(index="standard_inchikey", columns="feature_id", values="value", aggfunc="mean")
    cat["requires_li_b"] = cat["requires_li"].astype(str).str.lower().eq("true")
    cat["requires_ensemble_b"] = cat["requires_ensemble"].astype(str).str.lower().eq("true")
    cat["uses_target_b"] = cat["uses_target"].astype(str).str.lower().eq("true")
    fams = {
        "core": cat[cat.feature_id.str.startswith("core.")].feature_id.tolist(),
        "w21_neutral": cat[cat.feature_id.str.startswith("w21.") & (~cat.requires_li_b) & (~cat.requires_ensemble_b)].feature_id.tolist(),
        "w21_li": cat[cat.requires_li_b].feature_id.tolist(),
        "ens": cat[cat.feature_id.str.startswith("ens.") | cat.requires_ensemble_b].feature_id.tolist(),
        "a23": cat[cat.feature_id.str.startswith("a23.")].feature_id.tolist(),
    }
    return piv, cat, fams, keep


def boot_delta(y, pa, pb, groups, nboot=10000, seed=20261217):
    y = np.asarray(y, float); pa = np.asarray(pa, float); pb = np.asarray(pb, float)
    uniq, codes = np.unique(groups, return_inverse=True); G = len(uniq)
    ea = np.bincount(codes, weights=np.abs(pa - y), minlength=G); eb = np.bincount(codes, weights=np.abs(pb - y), minlength=G)
    n = np.bincount(codes, minlength=G).astype(float)
    rng = np.random.default_rng(seed); idx = rng.integers(0, G, size=(nboot, G)); nn = n[idx].sum(axis=1)
    ma = ea[idx].sum(axis=1) / nn; mb = eb[idx].sum(axis=1) / nn
    return {"mae_a": float(np.mean(np.abs(pa - y))), "mae_b": float(np.mean(np.abs(pb - y))),
            "delta_mae": float(np.mean(np.abs(pa - y)) - np.mean(np.abs(pb - y))),
            "ci95": [float(np.percentile(ma - mb, 2.5)), float(np.percentile(ma - mb, 97.5))],
            "n_clusters": int(G), "n": int(len(y))}


def pure_transfer():
    base, el_old, el_new, vl = mlfix.load_legacy_union()
    fm = mlfix.fold_map(base, el_old, vl)
    piv, cat, fams, keep = load_a_features()
    rows = []; cov_rows = []
    transfer_specs = {
        "B0_structure": [],
        "B0_A_core": fams["core"],
        "B0_A_w21neutral": fams["core"] + fams["w21_neutral"],
        "B0_A_legalLi": fams["core"] + fams["w21_neutral"] + fams["w21_li"],
        "A_only_legal": fams["core"] + fams["w21_neutral"] + fams["w21_li"],
    }
    for tgt in ["eps", "eta"]:
        u = mlfix.build_variant(base, el_old, el_new, vl, tgt, 1, 1, 1, 1 if tgt == "eps" else 0, fm)
        # attach A features
        add = piv.reindex(u.inchikey).reset_index(drop=True)
        add.columns = [f"A::{c}" for c in add.columns]
        u = pd.concat([u.reset_index(drop=True), add], axis=1)
        # legal Li mask: any feature catalog requires_li or ens? mask Li only for li_eligible !=1
        li_cols = [f"A::{c}" for c in fams["w21_li"] if f"A::{c}" in u.columns]
        for c in li_cols:
            u.loc[u["li_eligible"] != 1, c] = np.nan
        lab = mlfix.TARGET_COLS[tgt]
        for regime in ["primary_common_complete_case", "coverage_aware_all_neutral"]:
            if regime == "primary_common_complete_case":
                ev = u[(u.identity_class == "neutral") & (u.A6_available == 1) & u[lab].notna()].copy()
            else:
                ev = u[(u.identity_class == "neutral") & u[lab].notna()].copy()
            ev["_fold"] = ev["_fold"].fillna(0).astype(int)
            y = ev[lab].to_numpy(float); groups = ev.scaffold_group.to_numpy(); folds = ev._fold.to_numpy()
            # coverage of A features
            for fam, fl in fams.items():
                cols = [f"A::{c}" for c in fl if f"A::{c}" in ev.columns]
                if cols:
                    cov_rows.append({"target": tgt, "regime": regime, "family": fam, "n": len(ev),
                                     "n_features": len(cols), "n_molecules_with_any": int(ev[cols].notna().any(axis=1).sum()),
                                     "mean_nonmissing_features": float(ev[cols].notna().sum(axis=1).mean())})
            preds = {}
            for name, cols in transfer_specs.items():
                if name == "B0_structure":
                    cols_use = mlfix.L.A0_COLS
                elif name == "A_only_legal":
                    cols_use = [f"A::{c}" for c in cols if f"A::{c}" in ev.columns]
                else:
                    cols_use = mlfix.L.A0_COLS + [f"A::{c}" for c in cols if f"A::{c}" in ev.columns]
                cols_use = list(dict.fromkeys([c for c in cols_use if c in ev.columns]))
                X, ind = mlfix.L.build_design(ev, cols_use)
                oof, _ = mlfix.oof_fixed(X, y, groups, folds, cols_use, ind, tgt, seed=mlfix.L.stable_int(mlfix.SEED, tgt, "A_package", name), models=("Ridge",))
                preds[name] = oof["Ridge"]
                rows.append({"target": tgt, "regime": regime, "feature_set": name, "n": int(len(ev)), "n_features": len(cols_use),
                             "n_groups": int(len(np.unique(groups))), "mae": float(np.mean(np.abs(preds[name] - y))),
                             "rmse": float(np.sqrt(np.mean((preds[name] - y) ** 2)))})
            # A0 baseline bootstrap comparisons
            for name in list(transfer_specs):
                if name == "B0_structure":
                    continue
                b = boot_delta(y, preds[name], preds["B0_structure"], groups)
                b.update({"target": tgt, "regime": regime, "feature_set": name,
                          "relative_gain_pct": float(100 * (b["mae_b"] - b["mae_a"]) / b["mae_b"]),
                          "feature_set_list": ";".join(transfer_specs[name][:40])})
                rows.append({"target": tgt, "regime": regime, "feature_set": name + "_vs_B0", "n": b["n"], "n_features": np.nan,
                             "n_groups": b["n_clusters"], "mae": b["mae_a"], "rmse": np.nan,
                             "delta_mae": b["delta_mae"], "ci95_low": b["ci95"][0], "ci95_high": b["ci95"][1],
                             "relative_gain_pct": b["relative_gain_pct"]})
    pd.DataFrame(rows).to_csv(MET / "a_package_transfer_pure.csv", index=False)
    pd.DataFrame(cov_rows).to_csv(MET / "a_package_feature_coverage.csv", index=False)
    return rows, cov_rows, {k: len(v) for k, v in fams.items()}


def mixture_transfer():
    pt = pd.read_csv(ROOT / "outputs/design05/wp0509/pair_model_dataset.csv")
    piv, cat, fams, keep = load_a_features()
    pt["ik_a"] = pt["pair_key"].str.split("|").str[0]; pt["ik_b"] = pt["pair_key"].str.split("|").str[1]
    base = pd.read_csv(ROOT / "outputs/design04/cross_repo/cross_repo_feature_table.csv")
    legal_map = base.set_index("inchikey")["li_eligible"].to_dict()
    pt["legal_pair"] = pt["ik_a"].map(legal_map).eq(1) & pt["ik_b"].map(legal_map).eq(1)
    # build A pair mean/diff features
    new = pd.DataFrame(index=pt.index)
    for fam, fl in [("core", fams["core"]), ("w21n", fams["w21_neutral"]), ("li", fams["w21_li"])]:
        for f in fl:
            if f not in piv.columns:
                continue
            va = pt["ik_a"].map(piv[f]).to_numpy(float); vb = pt["ik_b"].map(piv[f]).to_numpy(float)
            new[f"A_{fam}_{f}_mean"] = (va + vb) / 2.0
            new[f"A_{fam}_{f}_diff"] = np.abs(va - vb)
    li_cols_new = [c for c in new.columns if c.startswith("A_li_")]
    for c in li_cols_new:
        new.loc[~pt["legal_pair"], c] = np.nan
    pt = pd.concat([pt, new], axis=1)
    L0 = [c for c in ["MW_mean", "MW_diff", "TPSA_mean", "TPSA_diff", "HBD_mean", "HBD_diff", "HBA_mean", "HBA_diff", "RotB_mean", "RotB_diff", "Rings_mean", "AroRings_mean", "Fsp3_mean", "LogP_mean", "LogP_diff", "Heavy_mean", "is_protic", "is_water", "T_scaled", "contrast_rel", "contrast_abs", "hb_sum", "hba_sum"] if c in pt.columns]
    L1 = L0 + [c for c in new.columns if c.startswith("A_core_")]
    L2 = L1 + [c for c in new.columns if c.startswith("A_w21n_")]
    L3 = L2 + li_cols_new
    L4 = L3 + [c for c in ["hb_complement", "dipole_product", "polarizability_product", "size_ratio", "logp_diff", "charge_polarity_diff", "q_absmax_mean", "q_absmax_diff", "q_rms_mean", "q_rms_diff", "q_possum_mean", "q_negsum_mean"] if c in pt.columns]
    levels = {"B0_structure": L0, "B0_A_core": L1, "B0_A_w21neutral": L2, "B0_A_legalLi": L3, "B0_A_legalLi_pair": L4}
    rows = []
    def fitpred(cols):
        cols = [c for c in dict.fromkeys(cols) if c in pt.columns]
        tr = pt.split == "dev"; te = pt.split == "test"
        Xtr = pt.loc[tr, cols].apply(pd.to_numeric, errors="coerce"); Xte = pt.loc[te, cols].apply(pd.to_numeric, errors="coerce")
        med = Xtr.median().fillna(0.0); Xtr = Xtr.fillna(med).to_numpy(float); Xte = Xte.fillna(med).to_numpy(float)
        ytr = pt.loc[tr, "A1"].to_numpy(float); yte = pt.loc[te, "A1"].to_numpy(float)
        mdl = Ridge(alpha=10.0).fit(Xtr, ytr); return mdl.predict(Xte), yte, pt.loc[te, "doi"].to_numpy()
    preds = {}
    for name, cols in levels.items():
        pr, yte, dois = fitpred(cols); preds[name] = pr
        rows.append({"target": "A1", "split": "test", "feature_set": name, "n": int(len(yte)), "n_features": len([c for c in dict.fromkeys(cols) if c in pt.columns]),
                     "mae": float(np.mean(np.abs(pr - yte))), "n_dois": int(len(np.unique(dois)))})
    for name in list(levels):
        if name == "B0_structure":
            continue
        pr, yte, dois = preds[name], pt.loc[pt.split == "test", "A1"].to_numpy(float), pt.loc[pt.split == "test", "doi"].to_numpy()
        d = np.abs(pr - yte) - np.abs(preds["B0_structure"] - yte)
        uniq, codes = np.unique(dois, return_inverse=True); G = len(uniq)
        ge = np.bincount(codes, weights=d, minlength=G); gn = np.bincount(codes, minlength=G).astype(float)
        rng = np.random.default_rng(20261217); idx = rng.integers(0, G, size=(10000, G)); boot = ge[idx].sum(axis=1) / gn[idx].sum(axis=1)
        rows.append({"target": "A1", "split": "test", "feature_set": name + "_vs_B0", "n": int(len(yte)), "n_features": np.nan,
                     "mae": float(np.mean(np.abs(pr - yte))), "n_dois": int(G),
                     "delta_mae": float(np.mean(d)), "ci95_low": float(np.percentile(boot, 2.5)), "ci95_high": float(np.percentile(boot, 97.5))})
    pd.DataFrame(rows).to_csv(MET / "a_package_transfer_mixture.csv", index=False)
    return rows


def main():
    receipt = json.loads((OUT / "import/IMPORT_RECEIPT.json").read_text(encoding="utf-8"))
    # verify A package before transfer
    val = validate_package(A_EXPORT)
    assert val["ok"], val["errors"][:5]
    prows, cov, counts = pure_transfer()
    mrows = mixture_transfer()
    res = {"schema": "cross_repo_v1.a_package_transfer/v1", "a_package_release_commit": receipt.get("a_package_expected_commit"),
           "a_package_manifest_sha256": receipt.get("a_package_manifest_sha256"),
           "a_package_validation_ok": True,
           "feature_family_counts": counts,
           "pure_transfer": [r for r in prows if not str(r["feature_set"]).endswith("_vs_B0")],
           "pure_contrasts": [r for r in prows if str(r["feature_set"]).endswith("_vs_B0")],
           "mixture_transfer": [r for r in mrows if not str(r["feature_set"]).endswith("_vs_B0")],
           "mixture_contrasts": [r for r in mrows if str(r["feature_set"]).endswith("_vs_B0")],
           "note": "A 1A committed release 23149a3 / manifest 6fde87c3... imported; eligible QC-A values only; A core/w21/Li features masked for B legal Li; fixed folds/factory; Ridge primary; pure L0-L3 transfer and D05 mixture L0-L4; no new blind/prospective; L6 ensemble not included in primary (only 12 molecules), L8 blocked; RK coefficients are curve-derived targets, no A feature input."}
    (MET / "a_package_transfer.json").write_text(json.dumps(res, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps({"counts": counts, "pure_contrasts": [(r["target"], r["regime"], r["feature_set"], round(r["delta_mae"], 3), [round(x, 3) for x in [r["ci95_low"], r["ci95_high"]]]) for r in prows if str(r["feature_set"]).endswith("_vs_B0")],
                      "mixture_contrasts": [(r["feature_set"], round(r["delta_mae"], 3), [round(x, 3) for x in [r["ci95_low"], r["ci95_high"]]]) for r in mrows if str(r["feature_set"]).endswith("_vs_B0")]}, indent=2))


if __name__ == "__main__":
    main()
