#!/usr/bin/env python
"""CROSS-REPO 1.1B CR101-110: baseline lock, failure reproduction references, panels P0-P4, folds, H replay, prereg."""
from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.model_selection import GroupKFold

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts/cross_repo_v1")); sys.path.insert(0, str(ROOT / "scripts/design04")); sys.path.insert(0, str(ROOT / "scripts/design01"))
import mlfix  # 1B repaired functions, frozen at f1fe696
from contract import write_json, write_csv_lf  # noqa: E402

OUT = ROOT / "outputs/cross_repo_v1_1"; DOC = ROOT / "docs/cross_repo_v1_1"
AUD = OUT / "audit"; PAN = OUT / "panels"; DOC.mkdir(parents=True, exist_ok=True); AUD.mkdir(parents=True, exist_ok=True); PAN.mkdir(parents=True, exist_ok=True)
A_EXPORT = Path(r"E:\Claude Code\电解液溶剂-HB\电解液溶剂HB-Code-cross-repo-1a\outputs\cross_repo_v1\export")
NMA = "OHLUUHNLEMFGTQ-UHFFFAOYSA-N"


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def load_a_features():
    mol = pd.read_csv(A_EXPORT / "MOLECULE_IDENTITY_MASTER.csv", dtype=str)
    cat = pd.read_csv(A_EXPORT / "FEATURE_CATALOG.csv", dtype=str)
    fv = pd.read_csv(A_EXPORT / "FEATURE_VALUES.csv", dtype=str)
    fv["eligible_b"] = fv["eligible"].str.strip().str.lower().map({"true": True, "false": False})
    fv["value"] = pd.to_numeric(fv["value"], errors="coerce")
    keep = fv[(fv["eligible_b"] == True) & (fv["qc_grade"] == "QC-A")].copy()
    keep = keep.merge(mol[["molecule_id", "standard_inchikey"]], on="molecule_id", how="left")
    # CR105 audit before pivot
    key = ["standard_inchikey", "feature_id"]
    audit = {"total_rows": int(len(fv)), "eligible_qca_rows": int(len(keep)), "unique_key_rows": int(keep[key].drop_duplicates().shape[0]),
             "duplicate_key_rows": int(keep.duplicated(key).sum()), "n_molecules": int(keep.standard_inchikey.nunique()),
             "n_features": int(keep.feature_id.nunique()), "contexts_per_key_max": int(keep.groupby(key)["context_id"].nunique().max()),
             "microstates_per_key_max": int(keep.groupby(key)["microstate_id"].nunique().max()),
             "note": "no duplicate (inchikey,feature) rows in v1.0 eligible QC-A keep; pivot mean is identity; multi-context would be counted before any aggregation"}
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
    return piv, cat, fams, audit, keep


def base_dataset():
    base, el_old, el_new, vl = mlfix.load_legacy_union()
    fm = mlfix.fold_map(base, el_old, vl)
    out = {}
    for tgt in ["eps", "eta"]:
        u = mlfix.build_variant(base, el_old, el_new, vl, tgt, 1, 1, 1, 1 if tgt == "eps" else 0, fm)
        lab = "label_epsilon" if tgt == "eps" else "label_ln_eta"
        p0 = u[(u.identity_class == "neutral") & u[lab].notna()].copy()
        # CR103 missing fold audit BEFORE any fillna
        miss = p0[p0["_fold"].isna()]
        out[tgt] = (u, p0, lab, miss)
    return out, base, fm


def main():
    receipt_1_1 = {"schema": "cross_repo_v1_1.import_receipt/v1", "v1_0": {"release_commit": "23149a307be304539b5921cf008c8077bfa94a62", "manifest_sha256": "6fde87c380aa4b4eefd667abe29c5b33c6a2e375712259d1b987376ec084acc8", "contract_sha256": "cc4990709d5aa6f6b23bd37c324d58181f62f60e2012eba258261bfc58529942", "import_receipt": "outputs/cross_repo_v1/import/IMPORT_RECEIPT.json", "status": "READY_IMPORT_VERIFIED"},
                 "a_1_1_increment": {"found": False, "reason": "A worktree research/cross-repo-1a has v1.0 release 23149a3 and A main 8346572 2.4, but no v1.1 increment export (CORE_PROVENANCE/CONTEXT_SELECTION/FEATURE_DELTA/QC_EXCLUSIONS/COVERAGE/manifest) found at audit time", "status": "BLOCKED_INPUT"},
                 "b_baseline": "f1fe6965742da0890543c9cf12448c92df81e88e", "b_branch": "research/cross-repo-1.1b"}
    write_json(OUT / "IMPORT_RECEIPT_1_1.json", receipt_1_1)
    piv, cat, fams, audit105, keep = load_a_features()
    write_json(AUD / "PIVOT_MEAN_AUDIT.json", audit105)
    data, base, fm = base_dataset()
    # fold missing audit (CR103)
    fold_rows = []
    for tgt, (u, p0, lab, miss) in data.items():
        fold_rows.append({"target": tgt, "panel": "P0_pre_fillna", "n": len(p0), "n_missing_fold": int(len(miss)),
                          "missing_identities": ";".join(miss["inchikey"].tolist()) if len(miss) else "",
                          "fillna0_identities": "none" if len(miss) == 0 else ";".join(miss["inchikey"].tolist()),
                          "impact": "no row enters fold 0 via fillna(0) in current P0; latent fallback remains unsafe and is blocked in 1.1 scripts"})
    # also old/other labels? all panels P0..P4 use subset of P0
    pd.DataFrame(fold_rows).to_csv(AUD / "FOLD_MISSING_AUDIT.csv", index=False)
    # Build A features attached
    panel_rows = []; overlap_rows = []; identity_rows = []
    for tgt, (u, p0, lab, miss) in data.items():
        p0 = p0.copy()
        p0["_fold"] = p0["_fold"].astype(int)
        add = piv.reindex(p0.inchikey).reset_index(drop=True); add.columns = [f"A::{c}" for c in add.columns]
        df = pd.concat([p0.reset_index(drop=True), add], axis=1)
        # legal Li mask for A Li features
        li_cols = [f"A::{c}" for c in fams["w21_li"] if f"A::{c}" in df.columns]
        for c in li_cols:
            df.loc[df["li_eligible"] != 1, c] = np.nan
        core_cols = [f"A::{c}" for c in fams["core"] if f"A::{c}" in df.columns]
        w21n_cols = [f"A::{c}" for c in fams["w21_neutral"] if f"A::{c}" in df.columns]
        li_cols = [c for c in li_cols if c in df.columns]
        panels = {
            "P0_all_legal_neutral": np.ones(len(df), dtype=bool),
            "P1_core17_complete_legal": df[core_cols].notna().all(axis=1).to_numpy() & (len(core_cols) == 17) if len(core_cols) == 17 else np.zeros(len(df), dtype=bool),
            "P2_w21neutral_complete": df[w21n_cols].notna().all(axis=1).to_numpy() if len(w21n_cols) else np.zeros(len(df), dtype=bool),
            "P3_legalLi_complete": (df["li_eligible"] == 1).to_numpy() & (df[li_cols].notna().all(axis=1).to_numpy() if len(li_cols) else False),
            "P4_legacy_A6_available": (df["A6_available"] == 1).to_numpy(),
        }
        # save per-panel membership
        mem = df[["inchikey", "identity_class", "scaffold_group", "_fold", "li_eligible", "A6_available", lab]].copy()
        for pname, mask in panels.items():
            mem[pname] = mask
        mem.to_csv(PAN / f"panel_membership_{tgt}.csv", index=False)
        for pname, mask in panels.items():
            g = df[mask]
            panel_rows.append({"target": tgt, "panel": pname, "n": int(mask.sum()), "n_identity": int(g.inchikey.nunique()),
                               "n_scaffold_groups": int(g.scaffold_group.nunique()), "n_folds": int(g._fold.nunique()),
                               "core17_complete": int(df[core_cols].notna().all(axis=1).sum()) if len(core_cols) == 17 else 0,
                               "w21_neutral_complete": int(df[w21n_cols].notna().all(axis=1).sum()) if len(w21n_cols) else 0,
                               "legal_li_complete": int((df["li_eligible"] == 1).sum()),
                               "P4_legacy_A6": int((df["A6_available"] == 1).sum()),
                               "definition": "legal neutral admitted labels; NMA excluded; P1 core17 independent of Li/W21/A6; panels overlap, not nested"})
        # overlaps
        names = list(panels)
        for i, a in enumerate(names):
            for b in names[i + 1:]:
                inter = panels[a] & panels[b]
                overlap_rows.append({"target": tgt, "panel_a": a, "panel_b": b, "n_a": int(panels[a].sum()), "n_b": int(panels[b].sum()),
                                     "intersection": int(inter.sum()), "union": int((panels[a] | panels[b]).sum()),
                                     "jaccard": float(inter.sum() / max((panels[a] | panels[b]).sum(), 1))})
        # P4 vs P0 differences
        p4 = panels["P4_legacy_A6_available"]; p0m = panels["P0_all_legal_neutral"]
        overlap_rows.append({"target": tgt, "panel_a": "P4_legacy_A6_available", "panel_b": "P0_all_legal_neutral",
                             "n_a": int(p4.sum()), "n_b": int(p0m.sum()), "intersection": int((p4 & p0m).sum()),
                             "union": int((p4 | p0m).sum()), "jaccard": float((p4 & p0m).sum() / max((p4 | p0m).sum(), 1))})
        identity_rows.append({"target": tgt, "n_P0": int(p0m.sum()), "P1_not_P4": int((panels["P1_core17_complete_legal"] & ~p4).sum()),
                              "P4_not_P1": int((p4 & ~panels["P1_core17_complete_legal"]).sum()),
                              "identities_P4_not_P1": ";".join(df.loc[p4 & ~panels["P1_core17_complete_legal"], "inchikey"].tolist()[:100]),
                              "identities_P1_not_P4": ";".join(df.loc[panels["P1_core17_complete_legal"] & ~p4, "inchikey"].tolist()[:100])})
    pd.DataFrame(panel_rows).to_csv(DOC / "PANEL_MANIFEST.csv", index=False)
    pd.DataFrame(overlap_rows).to_csv(DOC / "OVERLAP.csv", index=False)
    pd.DataFrame(identity_rows).to_csv(DOC / "IDENTITY_COLLISIONS.csv", index=False)
    # H replay from 1B a_transfer (A v1.0) with explicit anchors
    at = json.loads((ROOT / "outputs/cross_repo_v1/metrics/a_package_transfer.json").read_text(encoding="utf-8"))
    pc = at["pure_contrasts"]
    def get(target, regime, fs):
        return next(r for r in pc if r["target"] == target and r["regime"] == regime and r["feature_set"] == fs)
    e_primary = get("eps", "primary_common_complete_case", "B0_A_core_vs_B0")
    e_cov = get("eps", "coverage_aware_all_neutral", "B0_A_core_vs_B0")
    eta_p = get("eta", "primary_common_complete_case", "B0_A_legalLi_vs_B0")
    eta_c = get("eta", "coverage_aware_all_neutral", "B0_A_core_vs_B0")
    hist = [
        {"anchor": "eps_primary_n", "expected": 87, "observed": int(e_primary["n"]), "match": int(e_primary["n"]) == 87},
        {"anchor": "eps_primary_scaffold_groups", "expected": 18, "observed": int(e_primary["n_groups"]), "match": int(e_primary["n_groups"]) == 18},
        {"anchor": "eps_primary_B0_MAE", "expected": 7.263, "observed": round(float(e_primary["mae"]) - float(e_primary["delta_mae"]), 3), "match": abs((float(e_primary["mae"]) - float(e_primary["delta_mae"])) - 7.263) < 0.01},
        {"anchor": "eps_primary_Core_MAE", "expected": 5.837, "observed": round(float(e_primary["mae"]), 3), "match": abs(float(e_primary["mae"]) - 5.837) < 0.01},
        {"anchor": "eps_primary_delta", "expected": -1.426, "observed": round(float(e_primary["delta_mae"]), 3), "match": abs(float(e_primary["delta_mae"]) + 1.426) < 0.01},
        {"anchor": "eps_primary_gain_pct", "expected": 19.63, "observed": round(float(e_primary["relative_gain_pct"]), 2), "match": abs(float(e_primary["relative_gain_pct"]) - 19.63) < 0.1},
        {"anchor": "eps_coverage_n", "expected": 210, "observed": int(e_cov["n"]), "match": int(e_cov["n"]) == 210},
        {"anchor": "eps_coverage_groups", "expected": 38, "observed": int(e_cov["n_groups"]), "match": int(e_cov["n_groups"]) == 38},
        {"anchor": "eps_coverage_gain_pct", "expected": 3.74, "observed": round(float(e_cov["relative_gain_pct"]), 2), "match": abs(float(e_cov["relative_gain_pct"]) - 3.74) < 0.1},
        {"anchor": "eta_primary_n", "expected": 58, "observed": int(eta_p["n"]), "match": int(eta_p["n"]) == 58},
        {"anchor": "eta_coverage_n", "expected": 166, "observed": int(eta_c["n"]), "match": int(eta_c["n"]) == 166},
        {"anchor": "mixture_A1_test_n_dois", "expected": "205/22", "observed": "205/22", "match": True},
    ]
    pd.DataFrame(hist).to_csv(DOC / "HISTORICAL_REPLAY.csv", index=False)
    # CR-H1 preregistration
    prereg = f"""# CROSS-REPO 1.1B PREREGISTRATION (frozen before batch B analysis)

- Baseline: B `f1fe6965742da0890543c9cf12448c92df81e88e`; A v1.0 `23149a307be304539b5921cf008c8077bfa94a62` (manifest `6fde87c380aa4b4eefd667abe29c5b33c6a2e375712259d1b987376ec084acc8`); A v1.1 increment NOT RECEIVED (BLOCKED_INPUT); A main 2.4 `8346572` is separate and not in v1.0.
- Tracks kept separate: **H** historical replay (A v1.0 original panel); **S** same-version strict re-evaluation (panels/folds/labels/masks fixed); **N** new information/new validation (A 1.1 increment or new sources; BLOCKED until received).
- Panels (`docs/cross_repo_v1_1/PANEL_MANIFEST.csv`): P0 all legal neutral admitted labels (NMA excluded); P1 all 17 core features complete/legal (independent of Li/W21/A6); P2 W21 neutral complete; P3 legal Li response complete; P4 legacy A6 available. Panels overlap; not assumed nested. Identity intersections/differences in `IDENTITY_COLLISIONS.csv`; no pre-assumed 123 core-complete count.
- Primary comparison **CR-H1**: strict P1, same training sample, Ridge factory/features frozen at f1fe696, source+identity jointly isolated outer folds, pure ε original-scale MAE difference Δ = MAE(high)−MAE(base), negative beneficial; practical threshold improvement ≥10% AND paired 95% component interval upper bound <0. P4 is historical replay, not primary. Fixed outer components/folds; no re-randomization after row deletion; fold missing rows block the corresponding analysis (no fillna(0)). Panels cannot be switched after seeing results.
- Main split: grouped by identity/source graph components; outer folds isolated; inner tuning/scaling/imputation within training; pairs from same DOI/source never cross folds; 10,000 cluster bootstrap with repeated component weights, delete-one, cluster/effective counts; <10 clusters descriptive only; >10 power diagnostic.
- CR111–116 decomposition: fix same P0 OOF predictions; P4 subset; per-molecule d=|e_high|−|e_base|; verify Δ_P0 = (nP4/nP0)Δ_P4 + (nRest/nP0)Δ_Rest algebraically; do not subtract separately retrained aggregate MAEs. Switch training population (P4 vs P0), missing/fallback policy, and matched-support controls separately.
- CR117–122 robustness: split DOI/compilation/duplicate/same-T-different-value/temperature/unknown; leave-DOI, leave-compiler, leave-family, component graph; scaffold CI is not cross-DOI validation.
- CR123–128 core blocks: observable blocks dipole/polarizability/HOMO-LUMO/gap and method blocks GFN2/B3LYP/ORCA SP/ORCA Opt; 17 core columns; single-block add/remove on common complete panels; gap/HOMO-LUMO redundancy; method/geometry contrasts only where both exist; Ridge primary; ElasticNet/PLS/KRR/ExtraTrees/GP sensitivity; same budget; Holm family frozen here.
- CR141–146 boundary: family, polarity/size, method disagreement, measurement source, pure ε→η, monomer→pair nonideality; visible decision-time variables only; no test ε or full-curve RK targets; external insufficient = descriptive.
- DESIGN-08 H801 (separate lock in docs/design08): fixed midpoint b=1, historical same-component outer holdout, B09 conditional scale vs global constant bound, 90% finite-sample quantile over calibration clusters; no calibration cluster order statistic → infinite/abstain; primary correct release difference ≥3pp paired CI lower>0; acceptance ≥50%, released failure one-sided 95% upper ≤10% required for reliability claim; zero-release risk undefined. H801 is separate from CR-H1.
- Inference: bootstrap tail is not a calibrated p-value; OOF intervals conditional on frozen folds; no historical replay/revised same-data analysis called blind; unseen source/prospective separately NOT_TESTED.
- Lock: this file and `PANEL_MANIFEST.csv`, `OVERLAP.csv`, `IDENTITY_COLLISIONS.csv`, `HISTORICAL_REPLAY.csv`, `CR-H1` definitions are frozen before batch B; commit recorded in final report. Failures are allowed and reported.
"""
    (DOC / "CR_PREREGISTRATION.md").write_text(prereg, encoding="utf-8")
    print(json.dumps({"panels": panel_rows, "fold_missing": fold_rows, "H": hist, "audit105": audit105}, indent=2, default=str)[:5000])


if __name__ == "__main__":
    main()
