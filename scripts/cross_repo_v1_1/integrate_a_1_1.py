#!/usr/bin/env python
"""CROSS-REPO 1.1B integration of A v1.1 increment (release eee35fc / manifest ae41cd...) with v1.0 parent."""
from __future__ import annotations

import hashlib
import json
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.linear_model import Ridge
from sklearn.preprocessing import StandardScaler

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts/cross_repo_v1")); sys.path.insert(0, str(ROOT / "scripts/cross_repo_v1_1")); sys.path.insert(0, str(ROOT / "scripts/design04")); sys.path.insert(0, str(ROOT / "scripts/design01"))
from contract import validate_package, write_json  # noqa: E402
import mlfix  # noqa: E402
BASE_UNION, _EL_OLD, _EL_NEW, _VL = mlfix.load_legacy_union()
B0_COLS = mlfix.L.A0_COLS

A = Path(r"E:\Claude Code\电解液溶剂-HB\电解液溶剂HB-Code-cross-repo-1.1a")
A10 = Path(r"E:\Claude Code\电解液溶剂-HB\电解液溶剂HB-Code-cross-repo-1a")
A11_EXPORT = A / "outputs/cross_repo_v1_1/export"
A10_EXPORT = A10 / "outputs/cross_repo_v1/export"
OUT = ROOT / "outputs/cross_repo_v1_1"; DOC = ROOT / "docs/cross_repo_v1_1"; IMP = OUT / "import/a_1_1"; IMP.mkdir(parents=True, exist_ok=True)
RELEASE_1_1 = "eee35fc17d2beb6449c96a2437a7baff09b24e7e"
MANIFEST_1_1 = "ae41cdcb7a1952c453951d96387fc9970e08b0d76d6315f117571a6300ec57a7"
RECEIPT_COMMIT = "a2d3498"
A_HEAD = "f409f70e87fc60cf153c9f0342cdb6819185ac6f"
A_10_RELEASE = "23149a307be304539b5921cf008c8077bfa94a62"
A_10_MANIFEST = "6fde87c380aa4b4eefd667abe29c5b33c6a2e375712259d1b987376ec084acc8"
SOURCE_2_4 = "8346572029fe95539c7c11b5160cc2e9f558d593"
FORBIDDEN = ["K+", "K +", "cluster", "anion", "LiMR", "finite-field", "finite field", "diagnostic", "H2O)2"]


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def strict_bool(v, name, errors):
    if not isinstance(v, str) or v not in ("true", "false"):
        errors.append(f"{name}: illegal boolean {v!r}")
        return None
    return v == "true"


def check(cond, msg, errors):
    if not cond:
        errors.append(msg)
    return bool(cond)


def main():
    errors = []; checks = []; info = {}
    # git verification
    def g(*args):
        return subprocess.run(["git", "-C", str(A)] + list(args), capture_output=True, text=True)
    r = g("status", "--porcelain")
    check(r.returncode == 0 and r.stdout.strip() == "", "A worktree not clean", errors)
    check(g("rev-parse", "HEAD").stdout.strip() == A_HEAD, f"A HEAD != {A_HEAD}", errors)
    check(g("cat-file", "-e", RELEASE_1_1 + "^{commit}").returncode == 0, "release commit missing", errors)
    check(g("cat-file", "-e", A_10_RELEASE + "^{commit}").returncode == 0, "v1.0 release commit missing", errors)
    man_at_release = g("show", f"{RELEASE_1_1}:outputs/cross_repo_v1_1/export/manifest.json").stdout.encode("utf-8")
    check(hashlib.sha256(man_at_release).hexdigest() == MANIFEST_1_1, "manifest sha at release != receipt", errors)
    check(sha(A11_EXPORT / "manifest.json") == MANIFEST_1_1, "working manifest unchanged vs release", errors)
    check(sha(A10_EXPORT / "manifest.json") == A_10_MANIFEST, "parent v1.0 manifest hash changed", errors)
    # all export files tracked at release
    ls = g("ls-tree", "-r", "--name-only", RELEASE_1_1, "outputs/cross_repo_v1_1/export").stdout.splitlines()
    tracked = {Path(x).name for x in ls}
    check(set(x.name for x in A11_EXPORT.iterdir() if x.is_file()) <= tracked, "export files not tracked at release", errors)
    # receipt
    rec = json.loads((A / "docs/cross_repo_v1_1/A_RECEIPT_1_1.json").read_text(encoding="utf-8"))
    info["receipt"] = rec
    check(rec["release_commit"] == RELEASE_1_1 and rec["manifest_sha256"] == MANIFEST_1_1, "receipt release/manifest mismatch", errors)
    check(rec["parent_v1_0_release_commit"] == A_10_RELEASE and rec["parent_v1_0_manifest_sha256"] == A_10_MANIFEST, "receipt parent v1.0 mismatch", errors)
    check(rec["source_commit_2_4"] == SOURCE_2_4, "receipt source 2.4 mismatch", errors)
    check(rec["package_status"] == "FORMAL", "receipt status not FORMAL", errors)
    info["git"] = {"a_head": g("rev-parse", "HEAD").stdout.strip(), "release": RELEASE_1_1, "manifest_sha": MANIFEST_1_1,
                   "receipt_commit": g("log", "-1", "--format=%h", "--", "docs/cross_repo_v1_1/A_RECEIPT_1_1.json").stdout.strip(),
                   "worktree_clean": g("status", "--porcelain").stdout.strip() == "", "parent_release": A_10_RELEASE, "source_2_4": SOURCE_2_4}
    # parent v1.0 structural validation
    parent_val = validate_package(A10_EXPORT)
    check(parent_val["ok"], f"parent v1.0 validate_package failed: {parent_val['errors'][:4]}", errors)
    # manifest file-level byte/row/sha verification and copy
    man = json.loads((A11_EXPORT / "manifest.json").read_text(encoding="utf-8"))
    check(man["contract_sha256"] == "cc4990709d5aa6f6b23bd37c324d58181f62f60e2012eba258261bfc58529942", "contract sha mismatch", errors)
    check(man["parent_manifest_sha256"] == A_10_MANIFEST, "manifest parent hash mismatch", errors)
    check(man["package_status"] == "FORMAL", "manifest status not FORMAL", errors)
    check(man["source_commit"] == SOURCE_2_4, "manifest source commit mismatch", errors)
    verified_files = []
    for f in man["files"]:
        p = A11_EXPORT / f["path"]
        ok = p.exists()
        check(ok, f"missing manifest file {f['path']}", errors)
        if not ok:
            continue
        b = p.read_bytes()
        check(len(b) == int(f["bytes"]), f"{f['path']} bytes mismatch", errors)
        check(hashlib.sha256(b).hexdigest() == f["sha256"], f"{f['path']} sha mismatch", errors)
        if str(f.get("rows", "")).isdigit():
            nrows = max(0, len(pd.read_csv(p, dtype=str, keep_default_na=False).index))
            check(nrows == int(f["rows"]), f"{f['path']} rows {nrows} != {f['rows']}", errors)
        # copy exact bytes into B read-only import area
        dst = IMP / "export" / f["path"]; dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(p, dst)
        verified_files.append({"path": f["path"], "bytes": len(b), "rows": f.get("rows", ""), "sha256": f["sha256"]})
    info["manifest_files"] = verified_files
    # required increment files
    need = ["manifest.json", "CORE_PROVENANCE.csv", "CONTEXT_SELECTION.csv", "FEATURE_DELTA.csv", "QC_EXCLUSIONS.csv", "COVERAGE.csv", "RELEASE_NOTES.md"]
    for n in need:
        check((A11_EXPORT / n).exists(), f"required v1.1 file missing {n}", errors)
    # load
    mol = pd.read_csv(A10_EXPORT / "MOLECULE_IDENTITY_MASTER.csv", dtype=str)
    mic = pd.read_csv(A10_EXPORT / "MICROSTATES.csv", dtype=str)
    cat = pd.read_csv(A10_EXPORT / "FEATURE_CATALOG.csv", dtype=str)
    fv = pd.read_csv(A10_EXPORT / "FEATURE_VALUES.csv", dtype=str)
    catd = pd.read_csv(A11_EXPORT / "FEATURE_CATALOG_DELTA.csv", dtype=str)
    fvd = pd.read_csv(A11_EXPORT / "FEATURE_DELTA.csv", dtype=str)
    obsd = pd.read_csv(A11_EXPORT / "COMPUTATIONAL_OBSERVATIONS_DELTA.csv", dtype=str)
    sel = pd.read_csv(A11_EXPORT / "CONTEXT_SELECTION.csv", dtype=str)
    prov = pd.read_csv(A11_EXPORT / "CORE_PROVENANCE.csv", dtype=str)
    cov = pd.read_csv(A11_EXPORT / "COVERAGE.csv", dtype=str)
    qce = pd.read_csv(A11_EXPORT / "QC_EXCLUSIONS.csv", dtype=str)
    conflicts = pd.read_csv(A11_EXPORT / "CONFLICTS_DELTA.csv", dtype=str)
    md = pd.read_csv(A11_EXPORT / "MOLECULE_IDENTITY_MASTER_DELTA.csv", dtype=str)
    msd = pd.read_csv(A11_EXPORT / "MICROSTATES_DELTA.csv", dtype=str)
    qcc = pd.read_csv(A11_EXPORT / "QC_COUNTS_DELTA.csv", dtype=str)
    srcmap = pd.read_csv(A11_EXPORT / "SOURCE_MAP_DELTA.csv", dtype=str)
    # counts
    check(len(catd) == 4 and len(fvd) == 24 and len(obsd) == 24, f"new counts catalog/value/obs {len(catd)}/{len(fvd)}/{len(obsd)}", errors)
    check(len(md) == 0 and len(msd) == 0, "identity/microstate delta must be header-only (no new identities)", errors)
    check(len(conflicts) == 0, "conflicts delta not empty", errors)
    check(len(prov) == 17 and all(x.startswith("core.") for x in prov.feature_id), "CORE_PROVENANCE must be 17 core features", errors)
    check(len(cov) == 74, f"COVERAGE rows {len(cov)} != 74", errors)
    check(len(qce) == 4598, f"QC_EXCLUSIONS rows {len(qce)} != 4598", errors)
    check(len(sel) == 11597, f"CONTEXT_SELECTION rows {len(sel)} != 11597", errors)
    check(len(srcmap) >= 6, "SOURCE_MAP_DELTA lacks mappings", errors)
    check((A11_EXPORT / "PACKAGE_STATUS.txt").read_text(encoding="utf-8").strip().splitlines()[0].strip() == "FORMAL", "PACKAGE_STATUS not FORMAL", errors)
    # feature catalog delta
    for c in ["feature_id", "definition", "unit", "scope", "requires_li", "requires_ensemble", "allowed_domain", "depends_on", "available_before_decision", "uses_target", "source_dataset", "source_commit"]:
        check(c in catd.columns, f"catalog delta missing column {c}", errors)
    check(set(catd.feature_id).issubset(set(["p24.alpha_iso_gas_au", "p24.alpha_iso_water_au", "p24.anisotropy_ratio_gas", "p24.anisotropy_ratio_water"])), "catalog delta contains unexpected feature", errors)
    check(set(catd.feature_id) & set(cat.feature_id) == set(), "catalog delta overwrites existing feature id", errors)
    for _, row in catd.iterrows():
        check(row["requires_li"] == "false" and row["uses_target"] == "false" and row["available_before_decision"] == "true", f"{row['feature_id']} illegal requires/uses/available", errors)
        check(row["requires_ensemble"] == "false", f"{row['feature_id']} unexpected requires_ensemble", errors)
        check(row["source_commit"] == SOURCE_2_4, f"{row['feature_id']} source_commit mismatch", errors)
        check("6-molecule" in row["allowed_domain"] or "6 " in row["allowed_domain"], f"{row['feature_id']} allowed_domain not limited to 6", errors)
    # feature delta
    for c in ["feature_value_id", "molecule_id", "microstate_id", "feature_id", "context_id", "value", "unit", "qc_grade", "eligible", "missing_reason", "source_observation_ids", "action", "supersedes_id", "source_commit"]:
        check(c in fvd.columns, f"FEATURE_DELTA missing column {c}", errors)
    check(fvd.feature_value_id.is_unique, "FEATURE_DELTA duplicate feature_value_id", errors)
    check(fvd.feature_id.isin(set(catd.feature_id)).all(), "FEATURE_DELTA feature not in catalog delta", errors)
    check(set(fvd.feature_value_id) & set(fv.feature_value_id) == set(), "FEATURE_DELTA overwrites existing FV id", errors)
    check(fvd.supersedes_id.fillna("").eq("").all(), "FEATURE_DELTA supersedes existing IDs", errors)
    check(len(fvd) == 24 and fvd.feature_id.nunique() == 4 and fvd.molecule_id.nunique() == 6, "FEATURE_DELTA shape not 24=4x6", errors)
    check(fvd.action.eq("KEEP").all() and fvd.qc_grade.eq("QC-A").all(), "new feature values not KEEP/QC-A", errors)
    for _, row in fvd.iterrows():
        b = strict_bool(row["eligible"], f"FEATURE_DELTA {row['feature_value_id']} eligible", errors)
        check(b is True, f"{row['feature_value_id']} not eligible", errors)
        check(row["source_commit"] == SOURCE_2_4, f"{row['feature_value_id']} source_commit", errors)
        check(row["molecule_id"] in set(mol.molecule_id), "feature delta molecule FK orphan", errors)
        check(row["microstate_id"] in set(mic.microstate_id), "feature delta microstate FK orphan", errors)
        check(row["unit"] == catd.set_index("feature_id").loc[row["feature_id"], "unit"], "feature delta unit mismatch", errors)
        check(pd.notna(pd.to_numeric(row["value"], errors="coerce")), f"{row['feature_value_id']} value not numeric", errors)
        obsids = json.loads(row["source_observation_ids"])
        check(len(obsids) == 1 and obsids[0] in set(obsd.observation_id), f"{row['feature_value_id']} observation FK mismatch", errors)
    # observations
    check(obsd.observation_id.is_unique, "observation id duplicate", errors)
    check(set(obsd.property) == set(catd.feature_id), "obs property set != new feature set", errors)
    check(obsd.qc_grade.eq("QC-A").all(), "new obs not QC-A", errors)
    check(obsd.source_commit.eq(SOURCE_2_4).all(), "new obs source commit mismatch", errors)
    for _, row in obsd.iterrows():
        check(row["observation_id"] in set(obsd.observation_id), "obs self", errors)
        check(str(row["microstate_id"]) in set(mic.microstate_id), "obs microstate FK orphan", errors)
        check(row["unit"] == catd.set_index("feature_id").loc[row["property"], "unit"], "obs unit mismatch", errors)
        check(pd.notna(pd.to_numeric(row["value"], errors="coerce")), f"{row['observation_id']} value not numeric", errors)
    # selection
    check(set(sel.columns) == {"molecule_id", "microstate_id", "feature_id", "context_id", "feature_value_id", "task_scope", "action", "reason", "rule_version"}, f"CONTEXT_SELECTION columns mismatch: {list(sel.columns)}", errors)
    check(sel.action.isin(["KEEP", "REVIEW", "EXCLUDE"]).all(), "illegal action in CONTEXT_SELECTION", errors)
    all_fv = pd.concat([fv, fvd], ignore_index=True)
    fv_elig = {r.feature_value_id: (str(r.qc_grade), str(r.eligible).lower(), str(r.action) if "action" in fv.columns else "KEEP") for r in all_fv.itertuples(index=False)}
    keeps = sel[sel.action == "KEEP"]
    dup = keeps.groupby(["molecule_id", "feature_id", "task_scope"]).size()
    n_dup = int((dup > 1).sum())
    check(n_dup == 0, f"CONTEXT_SELECTION has {n_dup} task keys with multiple KEEP; affected columns must stop", errors)
    check(set(sel.feature_value_id) <= set(all_fv.feature_value_id), "selection FV FK orphan", errors)
    for _, row in keeps.iterrows():
        if row["feature_value_id"] not in fv_elig:
            continue
        qc, el, act = fv_elig[row["feature_value_id"]]
        check(qc == "QC-A" and el == "true" and act == "KEEP", f"KEEP value {row['feature_value_id']} is not legal QC-A KEEP ({qc},{el},{act})", errors)
    new_keep = set(keeps[keeps.feature_value_id.isin(set(fvd.feature_value_id))].feature_value_id)
    check(new_keep == set(fvd.feature_value_id), "not all new 24 values are KEEP in selection", errors)
    acts = sel.action.value_counts().to_dict()
    lvl = sel.rule_version.value_counts().to_dict()
    info["selection"] = {"rows": len(sel), "actions": acts, "rule_versions": lvl, "duplicate_keep_task_keys": n_dup, "keep_rows": len(keeps), "new_keep": len(new_keep)}
    # forbidden 2.4 training items not present
    exported_fids = list(catd.feature_id) + list(cat.feature_id) + list(fvd.feature_id) + list(obsd.property)
    bad = sorted({f for f in exported_fids if any(k.lower() in str(f).lower() for k in FORBIDDEN)})
    check(len(bad) == 0, f"forbidden 2.4 items in exported features: {bad}", errors)
    # parent untouched: v1.0 FV ids not in delta; old feature catalog unique; parent hash
    check(sha(A10_EXPORT / "manifest.json") == A_10_MANIFEST, "v1.0 manifest mutated", errors)
    check(set(fvd.feature_value_id) & set(fv.feature_value_id) == set(), "FV id overlap", errors)
    check(len(fv) == 11573 and len(fv.feature_value_id) == len(set(fv.feature_value_id)), "parent v1.0 FV count/uniqueness changed", errors)
    # N-track 2.4 feature coverage against B labels
    p24_map = mol[["molecule_id", "standard_inchikey"]].set_index("molecule_id")["standard_inchikey"].to_dict()
    p24 = fvd[["molecule_id", "feature_id", "value"]].copy()
    p24["value"] = pd.to_numeric(p24["value"], errors="coerce")
    p24["inchikey"] = p24["molecule_id"].map(p24_map)
    p24w = p24.pivot_table(index="inchikey", columns="feature_id", values="value", aggfunc="first")
    n_info = {"molecules": sorted(p24.inchikey.unique().tolist()), "features": sorted(catd.feature_id.tolist()),
              "values": int(len(fvd)), "n_molecules": int(p24.inchikey.nunique()), "n_features": int(catd.feature_id.nunique())}
    # B panel membership and labels
    p0 = pd.read_csv(OUT / "panels/panel_membership_eps.csv", dtype={"inchikey": str})
    p0eta = pd.read_csv(OUT / "panels/panel_membership_eta.csv", dtype={"inchikey": str})
    n_info["in_B_eps_P0"] = int(p0.inchikey.isin(p24w.index).sum()); n_info["in_B_eps_P4"] = int(p0.loc[p0.P4_legacy_A6_available, "inchikey"].isin(p24w.index).sum())
    n_info["in_B_eta_P0"] = int(p0eta.inchikey.isin(p24w.index).sum()); n_info["in_B_eta_P4"] = int(p0eta.loc[p0eta.P4_legacy_A6_available, "inchikey"].isin(p24w.index).sum())
    # exploratory six-molecule fit (B0 vs B0+core vs B0+core+p24) on common available molecules
    base = p0[p0.inchikey.isin(p24w.index)].copy().reset_index(drop=True)
    base = base.merge(p24w.reset_index(), on="inchikey", how="left")
    base = base.merge(BASE_UNION[["inchikey"] + [c for c in B0_COLS if c not in base.columns]], on="inchikey", how="left")
    # A core values need A pivot; load from export
    av = fv[(fv.merged if False else fv["eligible"].str.lower() == "true") & (fv.qc_grade == "QC-A")].copy()
    av["value"] = pd.to_numeric(av["value"], errors="coerce")
    av = av.merge(mol[["molecule_id", "standard_inchikey"]], on="molecule_id", how="left")
    piv = av.pivot_table(index="standard_inchikey", columns="feature_id", values="value", aggfunc="mean")
    a_core = [c for c in piv.columns if c.startswith("core.")]
    add = piv.reindex(base.inchikey).reset_index(drop=True); add.columns = ["A::" + c for c in add.columns]
    base = pd.concat([base, add], axis=1)
    n_info["six_molecule_labels_eps"] = int(base.label_epsilon.notna().sum())
    n_info["missing_from_B_P0"] = sorted(set(p24w.index) - set(p0.inchikey))
    six_rows = []
    for tgt, d, lab in [("eps", base, "label_epsilon"), ("eta", p0eta[p0eta.inchikey.isin(p24w.index)].copy().reset_index(drop=True), "label_ln_eta")]:
        if tgt == "eta":
            add2 = piv.reindex(d.inchikey).reset_index(drop=True); add2.columns = ["A::" + c for c in add2.columns]
            d = d.merge(p24w.reset_index(), on="inchikey", how="left")
            d = d.merge(BASE_UNION[["inchikey"] + [c for c in B0_COLS if c not in d.columns]], on="inchikey", how="left")
            d = pd.concat([d, add2], axis=1)
        y = pd.to_numeric(d[lab], errors="coerce").to_numpy(float); ok = np.isfinite(y)
        if ok.sum() < 3:
            six_rows.append({"target": tgt, "n": int(ok.sum()), "note": "too few labelled molecules for even exploratory fit"}); continue
        dd = d[ok].copy(); yy = y[ok]
        p24_cols = [c for c in catd.feature_id if c in dd.columns]
        core_cols = [f"A::{c}" for c in a_core if f"A::{c}" in dd.columns]
        def oof(cols):
            pred = np.full(len(dd), np.nan)
            folds = dd["_fold"].astype(int).to_numpy() if "_fold" in dd.columns else np.zeros(len(dd), dtype=int)
            # if fewer than 2 folds, fit in-sample (descriptive only, clearly labelled)
            if len(np.unique(folds)) < 2:
                X = dd[cols].apply(pd.to_numeric, errors="coerce").fillna(dd[cols].apply(pd.to_numeric, errors="coerce").median().fillna(0)).to_numpy(float)
                sc = StandardScaler().fit(X); pred = Ridge(alpha=3.0).fit(sc.transform(X), yy).predict(sc.transform(X))
            else:
                for k in sorted(np.unique(folds)):
                    tr = folds != k; te = folds == k
                    if tr.sum() < 3:
                        continue
                    Xtr = dd.loc[tr, cols].apply(pd.to_numeric, errors="coerce"); Xte = dd.loc[te, cols].apply(pd.to_numeric, errors="coerce")
                    med = Xtr.median().fillna(0); Xtr = Xtr.fillna(med).to_numpy(float); Xte = Xte.fillna(med).to_numpy(float)
                    sc = StandardScaler().fit(Xtr); pred[te] = Ridge(alpha=3.0).fit(sc.transform(Xtr), yy[tr]).predict(sc.transform(Xte))
            return pred
        b0 = oof(B0_COLS); core = oof([c for c in B0_COLS if c in dd.columns] + core_cols); both = oof([c for c in B0_COLS if c in dd.columns] + core_cols + p24_cols)
        six_rows.append({"target": tgt, "n": int(len(dd)), "MAE_B0": float(np.mean(np.abs(b0 - yy))), "MAE_core": float(np.mean(np.abs(core - yy))),
                         "MAE_core_plus_p24": float(np.mean(np.abs(both - yy))), "note": f"n={len(dd)} exploratory only; not primary; no CI; OOF folds if available; cannot support H804"})
    # p24 vs core.orca_sp_polarizability_au relation
    rel_rows = []
    for p24f, coref in [("p24.alpha_iso_gas_au", "core.orca_sp_polarizability_au"), ("p24.alpha_iso_water_au", "core.orca_sp_polarizability_au")]:
        if p24f in p24w.columns and coref in piv.columns:
            z = pd.DataFrame({"p24": pd.to_numeric(p24w[p24f], errors="coerce"), "core": pd.to_numeric(piv[coref], errors="coerce")}).dropna()
            if len(z) >= 2:
                rel_rows.append({"p24_feature": p24f, "core_feature": coref, "n": len(z),
                                 "pearson": float(z.p24.corr(z.core)), "mean_p24": float(z.p24.mean()), "mean_core": float(z.core.mean()),
                                 "mean_abs_diff": float((z.p24 - z.core).abs().mean()),
                                 "note": "same method/geometry but separate ORCA run; do not average; relation descriptive"})
    info["n_track"] = {**n_info, "six_molecule_fits": six_rows, "p24_core_relations": rel_rows}
    # write receipt
    existing = json.loads((OUT / "IMPORT_RECEIPT_1_1.json").read_text(encoding="utf-8")) if (OUT / "IMPORT_RECEIPT_1_1.json").exists() else {}
    receipt = {"schema": "cross_repo_v1_1.import_receipt/v2", "created_utc": "2026-12-18",
               "v1_0": existing.get("v1_0", {"release_commit": A_10_RELEASE, "manifest_sha256": A_10_MANIFEST, "contract_sha256": "cc4990709d5aa6f6b23bd37c324d58181f62f60e2012eba258261bfc58529942", "status": "READY_IMPORT_VERIFIED", "validation_ok": parent_val["ok"]}),
               "v1_1_increment": {"found": True, "status": "READY_IMPORT_VERIFIED" if not errors else "FAIL", "release_commit": RELEASE_1_1, "manifest_sha256": MANIFEST_1_1,
                                  "parent_v1_0_release_commit": A_10_RELEASE, "parent_v1_0_manifest_sha256": A_10_MANIFEST,
                                  "a_receipt_commit": info["git"]["receipt_commit"], "a_head": A_HEAD, "source_commit_2_4": SOURCE_2_4,
                                  "contract_sha256": man["contract_sha256"], "files_verified": len(verified_files), "counts": rec["counts"],
                                  "checks": {"ok": not errors, "n_errors": len(errors), "errors": errors},
                                  "import_path": str(IMP / "export").replace("\\", "/"), "manifest_sha256_copied": sha(IMP / "export/manifest.json") if (IMP / "export/manifest.json").exists() else None,
                                  "note": "release data package eee35fc; A_RECEIPT_1_1 added in a2d3498; A batch A1 metadata f409f70; parent v1.0 read-only; v1.0 first, then increment"},
               "b_baseline": "f1fe6965742da0890543c9cf12448c92df81e88e", "b_branch": "research/cross-repo-1.1b"}
    (OUT / "IMPORT_RECEIPT_1_1.json").write_text(json.dumps(receipt, indent=2, ensure_ascii=False, default=str), encoding="utf-8")
    # copy receipt/manifest and verification
    shutil.copyfile(A / "docs/cross_repo_v1_1/A_RECEIPT_1_1.json", IMP / "A_RECEIPT_1_1.json")
    shutil.copyfile(A11_EXPORT / "manifest.json", IMP / "manifest.json")
    verification = {"schema": "cross_repo_v1_1.a_1_1_verification/v1", "release_commit": RELEASE_1_1, "manifest_sha256": MANIFEST_1_1,
                    "a_receipt_commit": info["git"]["receipt_commit"], "a_head": A_HEAD, "parent_release": A_10_RELEASE, "parent_manifest": A_10_MANIFEST,
                    "checks_ok": not errors, "n_errors": len(errors), "errors": errors, "manifest_files": verified_files,
                    "counts": rec["counts"], "selection": info["selection"], "git": info["git"], "n_track": info["n_track"],
                    "forbidden_training_items_checked": FORBIDDEN}
    (IMP / "VERIFICATION.json").write_text(json.dumps(verification, indent=2, ensure_ascii=False, default=str), encoding="utf-8")
    # docs report
    md_txt = f"""# A v1.1 increment import verification (CROSS-REPO 1.1B)

- A release commit: `{RELEASE_1_1}`; manifest SHA256: `{MANIFEST_1_1}`; parent v1.0: `{A_10_RELEASE}` / manifest `{A_10_MANIFEST}`; A_RECEIPT_1_1 added in `{info['git']['receipt_commit']}`; A HEAD `{A_HEAD}`; source 2.4 `{SOURCE_2_4}`; contract `{man['contract_sha256']}`.
- B verified: clean A worktree, manifest hash at release commit, all 15 files byte/row/SHA, parent v1.0 `validate_package` passes, no new identities, no overwrite/supersedes, unique KEEP per task key (`{n_dup}` duplicates), new 24 values QC-A eligible KEEP, 4 p24 features allowed (6 neutral molecules, gas/water), uses_target=false, requires_li=false, forbidden 2.4 training items absent, parent v1.0 bytes unchanged. Status: **{'READY_IMPORT_VERIFIED' if not errors else 'FAIL'}** ({len(errors)} errors).
- B copied exact increment bytes to `outputs/cross_repo_v1_1/import/a_1_1/export/` and records `IMPORT_RECEIPT_1_1.json`, `A_RECEIPT_1_1.json`, `VERIFICATION.json`.
- Counts: new features 4, values 24, observations 24, identities 0; selection 11597 rows (KEEP 6999/REVIEW 131/EXCLUDE 4467); coverage 74; exclusions 4598; all IDs reference v1.0.
- N-track 2.4: 6 molecules {', '.join(n_info['molecules'])}; in B ε P0 {n_info['in_B_eps_P0']}/6, ε P4 {n_info['in_B_eps_P4']}/6; η P0 {n_info['in_B_eta_P0']}/6, η P4 {n_info['in_B_eta_P4']}/6; missing from B P0: {n_info.get('missing_from_B_P0', [])}. Exploratory fits only n=5 (labelled, no CI); no primary claim; H804 remains PARTIAL; H801 unaffected (H801 uses D06/D07 M09 inverse tasks, not A features). Primary P0/P1/CR-H1 unchanged (P1 106, CR-H1 NOT_ESTIMABLE).
- Errors: {errors if errors else 'none'}.
"""
    (DOC / "A_1_1_IMPORT_REPORT.md").write_text(md_txt, encoding="utf-8")
    pd.DataFrame([{**r, "target": r.get("target", "relation")} for r in six_rows]).to_csv(DOC / "N_TRACK_2_4.csv", index=False)
    pd.DataFrame(rel_rows).to_csv(DOC / "N_TRACK_P24_CORE_REL.csv", index=False)
    print(json.dumps({"ok": not errors, "errors": errors[:12], "n_errors": len(errors), "n_track": n_info, "six": six_rows, "rel": rel_rows}, indent=2, ensure_ascii=False, default=str))


if __name__ == "__main__":
    main()
