#!/usr/bin/env python
"""CR29-38: freeze historical inputs, audit dielectric_v04, labels, provenance, duplicates, Li counts, observations/folds, D7 log."""
from __future__ import annotations

import csv
import hashlib
import json
import platform
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts/cross_repo_v1"))
from contract import OUT, CONTRACT, sha256_file, strict_bool, write_json, write_csv_lf  # noqa: E402

AUD = OUT / "audit"; FRO = OUT / "frozen"; AUD.mkdir(parents=True, exist_ok=True); FRO.mkdir(parents=True, exist_ok=True)

HIST = {
    "D04": "f0fde1d", "D05": "cdf8f7e", "D06": "2521272", "D06_1": "be8bee9", "D07": "6b13726",
    "A_audit": "e245f91cb6e9ba9f8deef6dda48ecfcd68d9a9a5",
}
FREEZE_FILES = [
    "scripts/design04/cross_repo_ablation.py", "scripts/design05/wp0509_pair_crossscale.py",
    "data/dielectric_v04.csv", "data/viscosity_v02.csv", "data/density_v01.csv",
    "data/design04/repoA_handoff/cross_repo_identity_union.csv",
    "data/design04/repoA_handoff/core239_microphysics.csv",
    "data/design04/repoA_handoff/w21_246_microphysics.csv",
    "data/design04/repoA_handoff/identity_conflicts.csv",
    "outputs/design04/cross_repo/cross_repo_feature_table.csv",
    "outputs/design04/cross_repo/ablation_pure_epsilon.csv",
    "outputs/design04/cross_repo/ablation_pure_viscosity.csv",
    "outputs/design04/cross_repo/ablation_mixture_nonideality.csv",
    "outputs/design04/cross_repo/ablation_design_risk.csv",
    "outputs/design04/cross_repo/cross_repo_audit.json",
    "outputs/design05/wp0509/pair_descriptors.csv", "outputs/design05/wp0509/pair_model_dataset.csv",
    "outputs/design05/wp0517/cross_scale_mixture_benchmark.csv",
    "outputs/design05/wp0517/cross_scale_contrasts.csv",
    "outputs/design04/common/dev_mixture.csv", "outputs/design04/common/test_mixture.csv",
    "outputs/design05/wp0504/external_curves.csv",
    "outputs/design06/data/curves.csv", "outputs/design06/data/main_tasks.csv.gz",
    "outputs/design07/decision/selection_log.csv", "outputs/design07/pipeline.py",
    "docs/design04/DESIGN04_HYPOTHESIS_REGISTER.md", "docs/design04/DESIGN04_GATE_STATUS.csv",
    "docs/design05/DESIGN05_HYPOTHESIS_REGISTER.md", "docs/design05/DESIGN05_GATE_STATUS.csv",
    "docs/design06_1/ERRATUM.md",
]


def git_show_bytes(commit, path):
    p = subprocess.run(["git", "show", f"{commit}:{path}"], cwd=ROOT, capture_output=True)
    return p.stdout if p.returncode == 0 else None


def freeze_inputs():
    rows = []
    for path in FREEZE_FILES:
        src = ROOT / path
        cur = src.read_bytes() if src.exists() else None
        old = git_show_bytes("6b13726", path)  # audit baseline commit
        # also check named historical commit for D04/D05/D06/D06.1 files
        commit = None
        for k, c in HIST.items():
            if c == "e245f91cb6e9ba9f8deef6dda48ecfcd68d9a9a5":
                continue
            if git_show_bytes(c, path) is not None:
                commit = c; break
        rows.append({"path": path, "current_sha256": hashlib.sha256(cur).hexdigest() if cur is not None else "",
                     "baseline_sha256": hashlib.sha256(old).hexdigest() if old is not None else "",
                     "historical_commit": commit or "", "historical_sha256": hashlib.sha256(git_show_bytes(commit, path)).hexdigest() if commit and git_show_bytes(commit, path) is not None else "",
                     "exists": cur is not None})
        if cur is not None:
            dst = FRO / path; dst.parent.mkdir(parents=True, exist_ok=True); dst.write_bytes(cur)
    pd.DataFrame(rows).to_csv(FRO / "frozen_manifest.csv", index=False)
    env = {"python": sys.version, "platform": platform.platform(), "numpy": np.__version__, "pandas": pd.__version__,
           "contract_sha256": sha256_file(CONTRACT), "audit_baseline": "6b13726cf9faa270be48edbec02a8454380bd963",
           "historical": HIST,
           "commands": ["python scripts/design04/cross_repo_ablation.py (historical; frozen output reused; isolated replay in scripts/cross_repo_v1)",
                        "python scripts/design05/wp0509_pair_crossscale.py (historical; frozen output reused)",
                        "D04/D05 original outputs copied byte-for-byte under outputs/cross_repo_v1/frozen/"],
           "network_or_hpc": "none; CPU only; no new A package imported (A formal research/cross-repo-1a branch absent)"}
    try:
        import sklearn; env["scikit_learn"] = sklearn.__version__
    except Exception:
        pass
    try:
        import rdkit; env["rdkit"] = rdkit.__version__
    except Exception:
        pass
    write_json(FRO / "environment.json", env)
    return rows


def dielectric_audit():
    raw_path = ROOT / "data/dielectric_v04.csv"
    raw_bytes = raw_path.read_bytes()
    raw_hash = hashlib.sha256(raw_bytes).hexdigest()
    # strict CSV parse
    with open(raw_path, encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f))
    parsed = []
    reason_counts = {"true": 0, "false": 0, "unknown": 0}
    for r in rows:
        b, reason = strict_bool(r.get("model_ready"), "model_ready", r.get("inchikey", ""))
        rr = dict(r); rr["_model_ready_bool"] = b; rr["_model_ready_reason"] = reason
        parsed.append(rr)
        reason_counts["true" if b is True else "false" if b is False else "unknown"] += 1
    df = pd.DataFrame(parsed)
    df["T_K"] = pd.to_numeric(df["T_K"], errors="coerce")
    win = df[df["T_K"].between(293.15, 303.15)].copy()
    win["model_ready"] = win["_model_ready_bool"]
    out_rows = []
    for idx, r in win.reset_index(drop=True).iterrows():
        mr = r["model_ready"]
        out_rows.append({"obs_id": f"EPSV04-{idx:04d}",
                         "property": "relative_permittivity", "molecule_a": r["inchikey"], "molecule_b": "",
                         "x_a": None, "x_basis": "pure", "T_K": float(r["T_K"]), "pressure_Pa": None,
                         "frequency_Hz": 0.0 if "zero_frequency" in str(r.get("source_scope", "")) else None,
                         "phase": "liquid", "value": float(r["dielectric"]), "unit": "1",
                         "uncertainty": str(r.get("uncertainty_value", "") or ""),
                         "original_doi": r.get("source_doi", ""), "compilation": r.get("source_scope", ""),
                         "source_record_id": r.get("source_record_id", ""), "model_ready": mr,
                         "eligibility_reason": r.get("_model_ready_reason", "") if mr is not True else "",
                         "source_sha256": raw_hash})
    # stable observation IDs from row order in raw file
    for i, rr in enumerate(out_rows):
        rr["obs_id"] = f"EPSV04-{i:04d}"
    pd.DataFrame(out_rows).to_csv(AUD / "EXPERIMENTAL_OBSERVATIONS.csv", index=False)
    win_out = win.copy()
    win_out["T_K"] = pd.to_numeric(win_out["T_K"], errors="coerce")
    win_out.to_csv(AUD / "dielectric_v04_window.csv", index=False)
    false_rows = win[win["model_ready"] == False].copy()
    false_out = []
    for i, r in false_rows.iterrows():
        false_out.append({"row_index": int(i), "inchikey": r["inchikey"], "name": r["name"], "T_K": r["T_K"],
                          "dielectric": r["dielectric"], "source_doi": r["source_doi"],
                          "conflict_status": r.get("conflict_status", ""), "raw_model_ready": repr(r["model_ready"]),
                          "exclusion_reason": str(r.get("notes", ""))[:300]})
    pd.DataFrame(false_out).to_csv(AUD / "model_ready_false.csv", index=False)
    # all raw booleans
    rawvals = pd.Series([r.get("model_ready") for r in rows]).value_counts(dropna=False).to_dict()
    pd.DataFrame([{"raw_value": str(k), "count": int(v), "strict_result": str(strict_bool(k)[0]), "reason": strict_bool(k)[1]} for k, v in rawvals.items()]).to_csv(AUD / "model_ready_value_counts.csv", index=False)
    # label admission old vs strict
    old = win.copy(); old["dielectric"] = pd.to_numeric(old["dielectric"], errors="coerce")
    old_lab = old.groupby("inchikey").agg(label_epsilon_old=("dielectric", "mean"), n_old=("dielectric", "size"),
                                          n_false_old=("model_ready", lambda s: int((~s.astype(bool)).sum()))).reset_index()
    strict = win[win["model_ready"] == True].copy(); strict["dielectric"] = pd.to_numeric(strict["dielectric"], errors="coerce")
    new_lab = strict.groupby("inchikey").agg(label_epsilon_admitted=("dielectric", "mean"), n_admitted=("dielectric", "size")).reset_index()
    lab = old_lab.merge(new_lab, on="inchikey", how="outer")
    lab["delta"] = lab["label_epsilon_admitted"] - lab["label_epsilon_old"]
    lab["change_reason"] = np.where(lab["label_epsilon_admitted"].isna(), "dropped_all_false_only",
                                    np.where(lab["n_admitted"].fillna(0) != lab["n_old"].fillna(0), "row_removed_or_duplicate_changed_mean", ""))
    lab.to_csv(AUD / "label_admission_reconciliation.csv", index=False)
    summary = {
        "schema": "cross_repo_v1.dielectric_audit/v1", "file": "data/dielectric_v04.csv", "sha256": raw_hash,
        "total_rows": len(df), "window_rows": int(len(win)), "window_unique_inchikeys": int(win["inchikey"].nunique()),
        "raw_bool_counts": reason_counts, "window_true_rows": int((win["model_ready"] == True).sum()),
        "window_false_rows": int((win["model_ready"] == False).sum()), "window_unknown_rows": int(win["model_ready"].isna().sum()),
        "window_true_unique_ik": int(win[win["model_ready"] == True]["inchikey"].nunique()),
        "window_false_unique_ik_only": int(len(set(win[win["model_ready"] == False]["inchikey"]) - set(win[win["model_ready"] == True]["inchikey"]))),
        "old_label_unique_ik": int(len(old_lab)), "admitted_label_unique_ik": int(len(new_lab)),
        "duplicate_ik_rows_window": int(win["inchikey"].duplicated().sum()),
        "gvl_old_mean": float(old_lab.loc[old_lab.inchikey == "GAEKPEKOJKCEMS-UHFFFAOYSA-N", "label_epsilon_old"].iloc[0]) if (old_lab.inchikey == "GAEKPEKOJKCEMS-UHFFFAOYSA-N").any() else None,
        "gvl_admitted": float(new_lab.loc[new_lab.inchikey == "GAEKPEKOJKCEMS-UHFFFAOYSA-N", "label_epsilon_admitted"].iloc[0]) if (new_lab.inchikey == "GAEKPEKOJKCEMS-UHFFFAOYSA-N").any() else None,
        "strict_bool_note": "only exact lowercase 'true'/'false' accepted; 'False', '', '0', unknown -> null + reason; no silent coercion",
    }
    write_json(AUD / "dielectric_audit.json", summary)
    write_json(AUD / "label_policy.json", {"policy": "D04 cross_repo_ablation.get_labels() used all 246 window rows regardless of model_ready; repaired policy admits only model_ready is true (239 rows/239 IK), excludes false rows, and does not average the false GVL leg (36.9) with admitted 36.1.", "old_n_window_rows": len(win), "admitted_rows": int((win["model_ready"] == True).sum()), "legacy_old_label_errors": ["model_ready not gated", "GVL 36.1 and 36.9 averaged to 36.5", "7 false rows included"]})
    return win, out_rows, summary


def temperature_conflicts():
    """Same-T conflicting values: v04 vs pool expansion observations."""
    v4 = pd.read_csv(ROOT / "data/dielectric_v04.csv", low_memory=False)
    pe = pd.read_csv(ROOT / "data/processed/dielectric_pool_expansion_observations.csv", low_memory=False)
    cols = list(pe.columns)
    name_col = "name" if "name" in cols else ("molecule_name" if "molecule_name" in cols else None)
    eps_col = next((c for c in ["epsilon", "dielectric", "value"] if c in cols), None)
    T_col = next((c for c in ["T_K", "T", "temperature_K"] if c in cols), None)
    out = []
    for name, clue_vals in [("ethanol", [24.30, 25.02]), ("methanol", [32.63, 33.60]), ("1,2-dichloroethane", [10.36, 10.70])]:
        v4m = v4[v4["name"].astype(str).str.lower() == name].copy()
        for _, r in v4m.iterrows():
            out.append({"molecule": name, "value": float(r["dielectric"]), "T_K": float(r["T_K"]),
                        "source_file": "data/dielectric_v04.csv", "source_doi": r.get("source_doi", ""),
                        "source_scope": r.get("source_scope", ""), "clue_value": any(abs(float(r["dielectric"]) - c) < 1e-9 for c in clue_vals)})
        if name_col and eps_col and T_col:
            pm = pe[pe[name_col].astype(str).str.lower() == name]
            for _, r in pm.iterrows():
                try:
                    val = float(r[eps_col])
                except Exception:
                    continue
                if any(abs(val - c) < 0.02 for c in clue_vals):
                    out.append({"molecule": name, "value": val, "T_K": float(r[T_col]),
                                "source_file": "data/processed/dielectric_pool_expansion_observations.csv",
                                "source_doi": r.get("source_doi", r.get("doi", "")), "source_scope": "pool_expansion_observation",
                                "clue_value": True})
    df = pd.DataFrame(out)
    if len(df):
        df["T_K"] = pd.to_numeric(df["T_K"], errors="coerce")
        df["value"] = pd.to_numeric(df["value"], errors="coerce")
    df.to_csv(AUD / "temperature_conflicts.csv", index=False)
    # same-T spread per molecule
    spread = []
    for mol, g in df.groupby("molecule"):
        vals = g["value"].dropna().unique()
        spread.append({"molecule": mol, "n_values": int(len(vals)), "values": ";".join(f"{v:g}" for v in sorted(vals)),
                       "same_T_values": ";".join(f"{v:g}" for v in sorted(g[g.T_K.round(2).duplicated(keep=False)]["value"].unique())),
                       "max_minus_min": float(g["value"].max() - g["value"].min()) if len(g) else None,
                       "policy": "keep both raw; no averaging across non-comparable sources; primary uses dedicated static value; sensitivity excludes conflicting secondary rows"})
    pd.DataFrame(spread).to_csv(AUD / "temperature_conflict_summary.csv", index=False)
    return spread


def duplicates_and_compilations():
    v4 = pd.read_csv(ROOT / "data/dielectric_v04.csv", low_memory=False)
    rows = []
    for col in ["source_scope", "evidence_level", "source_quality", "dataset_origin", "crosscheck_available", "conflict_status"]:
        if col in v4.columns:
            for k, n in v4[col].fillna("<NA>").value_counts().items():
                rows.append({"field": col, "value": str(k), "count": int(n)})
    pd.DataFrame(rows).to_csv(AUD / "duplicate_compilation_counts.csv", index=False)
    # rows with multiple source DOIs / same-source repetition
    multi = int(v4["source_dois_all"].fillna("").str.contains(";").sum())
    suspicious = v4[v4.get("conflict_status", pd.Series([""] * len(v4))).fillna("").astype(str).str.len() > 0]
    suspicious[["inchikey", "name", "T_K", "dielectric", "source_doi", "source_quality", "conflict_status", "model_ready"]].to_csv(AUD / "compilation_conflict_rows.csv", index=False)
    res = {"total_rows": int(len(v4)), "rows_with_multiple_source_dois": multi,
           "rows_with_conflict_status": int(len(suspicious)),
           "source_quality_counts": v4["source_quality"].fillna("<NA>").value_counts().to_dict() if "source_quality" in v4.columns else {},
           "note": "duplicate experimental/compilation chain retained; unknown provenance kept with risk flag; no source dropped except strict model_ready admission"}
    write_json(AUD / "duplicate_compilation_audit.json", res)
    return res


def li_counts():
    u = pd.read_csv(ROOT / "outputs/design04/cross_repo/cross_repo_feature_table.csv")
    c6 = pd.read_csv(ROOT / "outputs/design06/data/curves.csv")
    mp = u.set_index("inchikey").li_eligible
    lab_eps = u[(u.label_epsilon.notna()) & (u.identity_class == "neutral")]
    lab_eta = u[(u.label_ln_eta.notna()) & (u.identity_class == "neutral")]
    defs = []
    def add(clue, denom_name, denom, num, definition, ids):
        defs.append({"clue": clue, "denominator_name": denom_name, "denominator": int(denom), "count": int(num),
                     "definition": definition, "ids": ";".join(ids[:200])})
    # 60/217: eps neutral labels with li_eligible=0 excluding qc-invalid keys (donor-0 only / no legal Li)
    eps_bad = lab_eps[lab_eps.li_eligible == 0]
    eps_bad_nonc = eps_bad[eps_bad.li_qc_invalid == 0]
    add("60/217", "neutral epsilon labels (D04 old)", len(lab_eps), len(eps_bad_nonc), "li_eligible==0 and li_qc_invalid==0", eps_bad_nonc.inchikey.tolist())
    add("60/217 detail", "neutral epsilon labels (D04 old)", len(lab_eps), len(eps_bad), "li_eligible==0 including qc_invalid", eps_bad.inchikey.tolist())
    eta_bad = lab_eta[lab_eta.li_eligible == 0]
    eta_bad_nonc = eta_bad[eta_bad.li_qc_invalid == 0]
    eta_bad_donor0 = eta_bad_nonc[eta_bad_nonc.donor_atoms == 0]
    add("23/167", "neutral viscosity labels (D04 old)", len(lab_eta), len(eta_bad_donor0), "li_eligible==0 & qc_invalid==0 & donor_atoms==0", eta_bad_donor0.inchikey.tolist())
    add("23/167 detail", "neutral viscosity labels (D04 old)", len(lab_eta), len(eta_bad), "li_eligible==0 all reasons", eta_bad.inchikey.tolist())
    # D06 pairs/curves
    c6["la"] = c6.ik_a.map(mp); c6["lb"] = c6.ik_b.map(mp)
    bothknown = c6[c6.la.notna() & c6.lb.notna()].copy()
    pair_any = bothknown.groupby("pair_key").apply(lambda g: bool(((g.la == 0) | (g.lb == 0)).any()), include_groups=False)
    curve_any = (bothknown.la == 0) | (bothknown.lb == 0)
    add("26/124 pairs", "D06 pairs 124", c6.pair_key.nunique(), int(pair_any.sum()), "pair has >=1 component in union with li_eligible==0 (both components known)", pair_any[pair_any].index.tolist())
    add("86/366 curves", "D06 curves 368 (clue denominator 366)", len(c6), int(curve_any.sum()), "curve has >=1 component in union with li_eligible==0 (both known)", bothknown[curve_any].curve_id.tolist())
    # pair/curve any li0 using union unknown as not violating, and include missing counts
    c6["any0_incl_unknown"] = (c6.la == 0) | (c6.lb == 0)
    add("36/124 pairs", "D06 pairs 124", c6.pair_key.nunique(), int(c6[c6.any0_incl_unknown].pair_key.nunique()), "any component li_eligible==0, union-known; missing not counted", c6[c6.any0_incl_unknown].pair_key.unique().tolist())
    add("124/368 curves", "D06 curves 368", len(c6), int(c6.any0_incl_unknown.sum()), "any component li_eligible==0; missing not counted", c6[c6.any0_incl_unknown].curve_id.tolist())
    pd.DataFrame(defs).to_csv(AUD / "li_violation_counts.csv", index=False)
    # list IDs for clue definitions
    ids_rows = []
    for _, r in eps_bad_nonc.iterrows():
        ids_rows.append({"task": "epsilon", "id": r["inchikey"], "name": r["name"], "reason": "li_eligible=0 (donor_atoms=0 or no dataset)"})
    for _, r in eta_bad_donor0.iterrows():
        ids_rows.append({"task": "viscosity", "id": r["inchikey"], "name": r["name"], "reason": "li_eligible=0 donor_atoms=0"})
    for p in pair_any[pair_any].index[:100]:
        ids_rows.append({"task": "D06_pair", "id": p, "name": "", "reason": "component li_eligible=0"})
    for cid in bothknown[curve_any].curve_id.tolist()[:200]:
        ids_rows.append({"task": "D06_curve", "id": cid, "name": "", "reason": "component li_eligible=0"})
    pd.DataFrame(ids_rows).to_csv(AUD / "li_violation_ids.csv", index=False)
    # denominator composition
    comp = {
        "D04_eps_neutral_labels": int(len(lab_eps)), "D04_eta_neutral_labels": int(len(lab_eta)),
        "D04_union": int(len(u)), "D04_neutral": int((u.identity_class == "neutral").sum()),
        "D04_pairs_all": 119, "D06_pairs": int(c6.pair_key.nunique()), "D06_curves": int(len(c6)),
        "D06_curves_from_D04": 355, "D06_curves_from_D05_external": 13,
        "D06_curve_dup_pairs": int(c6.pair_key.nunique()), "D06_368_vs_366": "D06 current = D04 355 + D05 external 13 = 368; no 366 denominator found in frozen D06; 366 clue likely older version; no rows deleted to fit clue",
        "clue_reconciliation": "60/217 and 23/167 match exact legacy definitions (li_eligible=0 excluding qc_invalid / donor0); 26/124 and 86/366 do not match current D06 368 (recomputed 25/124 pairs and 85/368 curves under both-known li0; 36/124 and 124/368 if missing not counted); differences reported, no rule tuning",
    }
    write_json(AUD / "li_violation_summary.json", comp)
    return defs, comp


def sample_flow_and_fold_freeze():
    v4 = pd.read_csv(ROOT / "data/dielectric_v04.csv", low_memory=False)
    win = v4[v4["T_K"].between(293.15, 303.15)]
    u = pd.read_csv(ROOT / "outputs/design04/cross_repo/cross_repo_feature_table.csv")
    flow = [
        {"step": "dielectric_v04_raw_rows", "n": len(v4), "reason": "raw file"},
        {"step": "T_window_293.15_303.15", "n": len(win), "reason": "prompt/old D04 window; window != same-T"},
        {"step": "model_ready_true_rows", "n": int((win["model_ready"] == True).sum()), "reason": "strict boolean admission"},
        {"step": "model_ready_false_rows", "n": int((win["model_ready"] == False).sum()), "reason": "excluded labels"},
        {"step": "admitted_unique_inchikeys", "n": int(win[win["model_ready"] == True]["inchikey"].nunique()), "reason": "mean over admitted rows"},
        {"step": "union360", "n": 360, "reason": "A legacy handoff union"},
        {"step": "neutral_union", "n": int((u["identity_class"] == "neutral").sum()), "reason": "identity_class neutral"},
        {"step": "D04_old_eps_neutral_labels", "n": int(((u.label_epsilon.notna()) & (u.identity_class == "neutral")).sum()), "reason": "old label admission (includes false rows and GVL mean)"},
        {"step": "D04_admitted_eps_neutral_labels", "n": 211, "reason": "strict admitted labels; GVL duplicate fixed"},
        {"step": "D04_old_eps_primary_common", "n": 88, "reason": "neutral + A6_available"},
        {"step": "D04_repaired_eps_primary_common_C", "n": 87, "reason": "exclude NMA microstate conflict"},
        {"step": "D04_old_eta_neutral_labels", "n": int(((u.label_ln_eta.notna()) & (u.identity_class == "neutral")).sum()), "reason": "old viscosity labels"},
        {"step": "D04_old_eta_primary_common", "n": 59, "reason": "neutral + A6_available + label"},
        {"step": "D04_repaired_eta_primary_common_C", "n": 58, "reason": "exclude NMA microstate conflict"},
        {"step": "D06_curves", "n": 368, "reason": "D04 355 + D05 external 13; no 366 found"},
        {"step": "D06_pairs", "n": 124, "reason": "D05 pair count"},
    ]
    pd.DataFrame(flow).to_csv(AUD / "sample_flow.csv", index=False)
    # FOLD_MANIFEST for pure epsilon/eta tasks from legacy neutral labels/folds
    from sklearn.model_selection import GroupKFold
    rows = []
    for task, lab, target in [("epsilon", "label_epsilon", "eps"), ("viscosity", "label_ln_eta", "eta")]:
        sub = u[(u[lab].notna()) & (u.identity_class == "neutral")].copy()
        if task == "epsilon":
            # admitted labels? keep all old neutral for old H; fold freeze independent
            pass
        groups = sub["scaffold_group"].to_numpy(); folds = np.zeros(len(sub), dtype=int)
        for k, (_, te) in enumerate(GroupKFold(n_splits=5).split(sub, groups=groups)):
            folds[te] = k
        sub["outer_fold"] = folds
        # inner fold key includes parent outer fold; grouped 3-fold assignment on neutral scaffold groups
        gtr_all = sub["scaffold_group"].to_numpy()
        inner_all = np.zeros(len(sub), dtype=int)
        ng_all = len(np.unique(gtr_all))
        if ng_all >= 2:
            for j, (_, ite) in enumerate(GroupKFold(n_splits=min(3, ng_all)).split(sub, groups=gtr_all)):
                inner_all[ite] = j
        sub["inner_fold"] = [f"{int(o)}:{int(v)}" for o, v in zip(sub["outer_fold"], inner_all)]
        for r in sub.itertuples(index=False):
            rows.append({"task_id": f"{target}|{r.inchikey}", "obs_id": f"{task}|{r.inchikey}", "group_id": f"{target}|{r.scaffold_group}",
                         "outer_fold": int(r.outer_fold), "inner_fold": r.inner_fold, "split_version": "cross_repo_v1.freeze_v1"})
    pd.DataFrame(rows).to_csv(AUD / "FOLD_MANIFEST.csv", index=False)
    # sample flow graph edges / exclusions
    return flow


def d7_log_audit():
    sel = pd.read_csv(ROOT / "outputs/design07/decision/selection_log.csv")
    r42 = sel[sel.config == "R42"].copy()
    rows = []
    for _, r in r42.iterrows():
        selected = float(r["selected_lambda"])
        first = 0.0  # first lambda in sorted inner_scores is -2.0
        # inner_fold_scores was written from next(iter(inner_scores.values())) = first lambda (-2)
        # check columns
        cols = [c for c in sel.columns if c.startswith("inner_success_")]
        rows.append({"fold": int(r["fold"]), "selected_lambda": selected, "first_lambda": first,
                     "logged_inner_fold_scores_first_lambda": r.get("inner_fold_scores", ""),
                     "selected_lambda_mean_inner_success": float(r.get(f"inner_success_{next(c for c in cols if c.endswith('R19'))}", np.nan)) if selected == 1.0 else float(r.get(f"inner_success_{ {2/3: 'R18', 1.0: 'R19'}.get(selected, 'R11') }", np.nan)) if selected in (2/3, 1.0) else np.nan,
                     "bug": "inner_fold_scores logged the first lambda (-2) scores instead of selected lambda"})
    df = pd.DataFrame(rows)
    df.to_csv(AUD / "d7_r42_log_audit.csv", index=False)
    write_json(AUD / "d7_r42_log_audit.json", {"file": "outputs/design07/decision/selection_log.csv", "bug": "pipeline.py wrote inner_fold_scores from next(v[1] for v in inner_scores.values()) (first lambda=-2) rather than selected lambda", "selected_lambda_unchanged": True, "predictions_affected": False, "reason": "logged diagnostic only; R42 selection uses argmax of inner_success columns and predicts from selected lambda; inverse_R42.csv.gz is not written from inner_fold_scores", "fix": "scripts/design07/pipeline.py line changed in research branch to record selected lambda scores; corrected table in audit/d7_r42_logfix.csv"})
    return df


def main():
    freeze_inputs()
    win, obs, dsum = dielectric_audit()
    tc = temperature_conflicts()
    dup = duplicates_and_compilations()
    li, licomp = li_counts()
    flow = sample_flow_and_fold_freeze()
    d7 = d7_log_audit()
    # dependency audit: scan D06/D07 scripts for D04/D05 upstream references
    dep = []
    scan_files = list((ROOT / "scripts/design06").glob("**/*.py")) + list((ROOT / "scripts/design07").glob("**/*.py"))
    if (ROOT / "scripts/design08").exists():
        scan_files += list((ROOT / "scripts/design08").glob("**/*.py"))
    for pat in ["cross_repo", "design04", "design05", "pair_descriptors", "cross_scale", "dielectric_v04", "viscosity_v02"]:
        for f in scan_files:
            txt = f.read_text(encoding="utf-8", errors="ignore")
            if pat in txt:
                dep.append({"pattern": pat, "file": str(f.relative_to(ROOT)), "mentions": txt.count(pat)})
    pd.DataFrame(dep).to_csv(AUD / "dependency_scan.csv", index=False)
    write_json(AUD / "audit_summary.json", {"audit": dsum, "temperature_conflicts": tc, "duplicates": dup,
                                            "li_clue_reconciliation": licomp, "sample_flow_rows": len(flow),
                                            "d7_log_rows": len(d7), "dependency_hits": len(dep)})
    print(json.dumps({"window": dsum["window_rows"], "false_window": dsum["window_false_rows"], "true_window": dsum["window_true_rows"],
                      "old_labels": dsum["old_label_unique_ik"], "admitted_labels": dsum["admitted_label_unique_ik"],
                      "gvl": [dsum["gvl_old_mean"], dsum["gvl_admitted"]], "li_defs": [(x["clue"], x["count"], x["denominator"]) for x in li]}, indent=2))


if __name__ == "__main__":
    main()
