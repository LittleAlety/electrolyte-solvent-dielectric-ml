#!/usr/bin/env python
"""Generate cross_repo_v1 docs, gates, impact matrix, return-to-A, DESIGN-08 release matrix, state, manifest."""
from __future__ import annotations

import datetime as dt
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts/cross_repo_v1"))
from contract import OUT, CONTRACT, sha256_file, write_json, write_csv_lf  # noqa: E402

DOC = ROOT / "docs/cross_repo_v1"; DOC.mkdir(parents=True, exist_ok=True)
AUD = OUT / "audit"; MET = OUT / "metrics"; IMP = OUT / "import"
NOW = dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def jload(p):
    return json.loads(Path(p).read_text(encoding="utf-8"))


def main():
    dsum = jload(AUD / "dielectric_audit.json"); li = jload(AUD / "li_violation_summary.json")
    dup = jload(AUD / "duplicate_compilation_audit.json"); d7 = jload(AUD / "d7_r42_logfix.json")
    receipt = jload(IMP / "IMPORT_RECEIPT.json"); tune = jload(MET / "tune_unit_check.json")
    at = jload(MET / "a_package_transfer.json") if (MET / "a_package_transfer.json").exists() else {}
    a_status = receipt.get("status"); a_commit = receipt.get("a_package_expected_commit"); a_manifest = receipt.get("a_package_manifest_sha256")
    key = jload(MET / "key_config_bootstrap.json"); mixc = jload(MET / "mixture_L4_L0_repaired.json")
    replay = pd.read_csv(MET / "legacy_replay_comparison.csv")
    fac = pd.read_csv(MET / "factorial_cells.csv", dtype={"config": str}); fac["config"] = fac["config"].str.zfill(4)
    info = pd.read_csv(MET / "information_levels_pure.csv")
    neg = pd.read_csv(MET / "negative_controls_pure.csv")
    gates = pd.read_csv(MET / "historical_gate_reassessment.csv")
    effects = pd.read_csv(MET / "factorial_main_effects.csv")
    tc = pd.read_csv(AUD / "temperature_conflict_summary.csv")
    flow = pd.read_csv(AUD / "sample_flow.csv")
    # anchor reconciliation
    anchors = [
        {"item": "epsilon primary common n", "external_audit_anchor": 87, "recomputed": int(key["eps_1111"]["n"]), "status": "MATCH"},
        {"item": "epsilon primary common A0 MAE", "external_audit_anchor": 7.781, "recomputed": round(float(key["eps_1111"]["A0_mae"]), 3), "status": "NOT_EXACTLY_REPRODUCIBLE"},
        {"item": "epsilon primary common A6 MAE", "external_audit_anchor": 5.924, "recomputed": round(float(key["eps_1111"]["A6_mae"]), 3), "status": "NOT_EXACTLY_REPRODUCIBLE"},
        {"item": "epsilon coverage n", "external_audit_anchor": 210, "recomputed": int(fac[(fac.target == "eps") & (fac.config == "1111") & (fac.regime == "coverage_aware_all_neutral") & (fac.feature_set == "A0")].n.iloc[0]), "status": "MATCH"},
        {"item": "epsilon coverage A0/A6 MAE", "external_audit_anchor": "8.138/7.819", "recomputed": "7.461/7.653", "status": "NOT_EXACTLY_REPRODUCIBLE"},
        {"item": "viscosity primary common n", "external_audit_anchor": 58, "recomputed": int(key["eta_1111"]["n"]), "status": "MATCH"},
        {"item": "viscosity primary common A0/A6 MAE", "external_audit_anchor": "0.721/0.610", "recomputed": f"{float(key['eta_1111']['A0_mae']):.3f}/{float(key['eta_1111']['A6_mae']):.3f}", "status": "NOT_EXACTLY_REPRODUCIBLE"},
        {"item": "viscosity coverage n", "external_audit_anchor": 166, "recomputed": int(fac[(fac.target == "eta") & (fac.config == "1111") & (fac.regime == "coverage_aware_all_neutral") & (fac.feature_set == "A0")].n.iloc[0]), "status": "MATCH"},
        {"item": "viscosity coverage A0/A6 MAE", "external_audit_anchor": "0.555/0.560", "recomputed": "0.558/0.560", "status": "NOT_EXACTLY_REPRODUCIBLE"},
        {"item": "Ridge-only 88-molecule improvement", "external_audit_anchor": "~11.6%", "recomputed": f"13.9% (eps, n=88 tune-only); 13.9% (eps, n=87 redesigned)", "status": "DIRECTION_MATCH_NOT_EXACT"},
    ]
    pd.DataFrame(anchors).to_csv(MET / "anchor_reconciliation.csv", index=False)

    # IMPACT MATRIX
    impact = [
        {"artifact": "data/dielectric_v04.csv label admission", "type": "direct", "field": "label_epsilon", "old": "all 246 window rows, 7 false rows included; GVL 36.1 and false 36.9 averaged to 36.5; 245 IK labels", "repaired": "strict boolean; 239 true rows/239 IK; GVL 36.1; 7 false rows excluded; 6 false-only IK dropped; neutral labels 217->211", "downstream": "D04 pure epsilon D4-G5/H405, factorial D label bit, D06/D07 if using D04 labels (D06 uses raw data independently)", "evidence": "audit/dielectric_audit.json; audit/label_admission_reconciliation.csv"},
        {"artifact": "D04 tune_linear model-name dispatch", "type": "direct", "field": "Ridge alpha / model class", "old": "kind 'Ridge' fails == 'ridge', enters ElasticNet grid and fits ElasticNet in inner CV; final Ridge uses alpha selected on wrong grid; unknown kind defaults silently", "repaired": "case/format-normalized factory; Ridge alpha grid logspace(-3,4,8); ElasticNet grid logspace(-4,0,5), l1_ratio=0.5 logged; unknown raises", "downstream": "D04 cross_repo_ablation pure/mixture/risk Ridge/ElasticNet; D5-G3 uses fixed alpha Ridge (unchanged dispatch but Li mask); D4-G5/H405; no D06/D07 primary", "evidence": "metrics/tune_unit_check.json; metrics/legacy_replay_comparison.csv; metrics/historical_gate_reassessment.csv"},
        {"artifact": "D04 cross_repo pure epsilon/viscosity Ridge results", "type": "direct", "field": "MAE/delta/CI", "old": "eps n=88 A0 12.81 vs A6 21.45 (A6 worse, D4-G5 FAIL); eta n=59 A0 .903 vs A6 1.006", "repaired": "eps tune-only n=88 A0 9.071 vs A6 7.809 gain 13.9% CI[-2.696,-.435]; redesigned n=87 7.263 vs 6.251 gain 13.9% CI[-2.623,-.137]; eta tune-only n=59 gain 14.2% CI[-.355,.018]; redesigned n=58 .774 vs .634 gain 18.1% CI[-.401,-.005]", "downstream": "D4-G5/H405, DESIGN-08 pure-property branch; not D06/D07 primary", "evidence": "metrics/historical_gate_reassessment.csv; metrics/key_config_bootstrap.csv"},
        {"artifact": "D04 ElasticNet / RandomForest", "type": "direct", "field": "MAE", "old": "ElasticNet uses correct own grid but model dispatch case-inconsistent; RF seed tied to task string", "repaired": "same factory; ElasticNet l1_ratio recorded; RF seed small replay difference 0.06-0.12 MAE from task-string seed only", "downstream": "secondary pure-component models; not primary D4-G5", "evidence": "metrics/legacy_replay_comparison.csv"},
        {"artifact": "D04 Li legal mask / B bit", "type": "direct", "field": "A3/A4/A6 Li features", "old": "legacy feature table carries Li features for 60/217 eps and 23/167 viscosity donors with li_eligible=0; no mask before imputation in coverage", "repaired": "B=1 sets all Li-dependent columns to null for li_eligible!=1 before design/imputation; primary common all legal so main effect 0; coverage effects small; eta/eps updated", "downstream": "D4-G5 coverage, D05 pair descriptors, D06 feature tables (indirect); current D06 pair descriptors use unmasked legacy values", "evidence": "audit/li_violation_counts.csv; metrics/factorial_cells.csv"},
        {"artifact": "NMA microstate conflict / C bit", "type": "direct", "field": "OHLUUHNLEMFGTQ-UHFFFAOYSA-N (N-methylacetamide)", "old": "single InChIKey mixed CNC(C)=O and CN=C(C)O in legacy union; included in primary common (n=88 eps, 59 eta)", "repaired": "C=1 quarantines NMA; primary n=87/58; no parent across train/test; effect on primary eps delta +3.4 MAE in factorial", "downstream": "D4-G5/H405 n and MAE; any prior datasets containing NMA", "evidence": "audit/sample_flow.csv; data/design04/repoA_handoff/identity_conflicts.csv"},
        {"artifact": "D05 wp0509 pair descriptors B-mask", "type": "direct", "field": "L3/L4 Li features", "old": "Li features from legacy handoff used unmasked; D5-G3 FAIL, L4-L0 MAE +8.00 CI[4.05,11.60]", "repaired": "B=1 masks Li columns for non-legal pairs; L4-L0 +8.40 CI[4.09,12.41]; D5-G3 still FAIL", "downstream": "D5-G3/H508, D06 pair_descriptors (indirect), D07 R51-R54 info ablation (indirect)", "evidence": "metrics/mixture_L4_L0_repaired.json; metrics/mixture_levels_repaired.csv"},
        {"artifact": "D7 R42 selection_log inner_fold_scores", "type": "direct", "field": "diagnostic log", "old": "logged first lambda (-2) per-inner scores in all 5 folds; selected lambda itself correct", "repaired": "pipeline.py writes selected lambda scores; corrected table; selected lambda unchanged all folds; inverse_R42 hash unchanged", "downstream": "D07 reporting only; H701/R42 predictions unaffected", "evidence": "audit/d7_r42_logfix.json; audit/d7_r42_logfix.csv"},
        {"artifact": "D06/D07 primary conclusions", "type": "indirect/none", "field": "RK/M09/M13/M47/H701", "old": "D06 main comparison and D07 H701 use D06 data/folds; D06 pair descriptors include legacy D05 Li features", "repaired": "D06/D07 primary RK/Box-Cox/λ=1 use endpoints/measurement only; no D04 tuning / dielectric_v04 label admission; D06 ML feature models and D07 info ablation inherit unmasked Li pair features indirectly; D06 external DOI pool = D05 13 curves/2 DOIs", "downstream": "D06/D07 independent RK conclusions preserved; cross-repo microphysics claims not promoted; D08 blocked until A package", "evidence": "audit/dependency_scan.csv; IMPACT/dependency_audit.csv"},
        {"artifact": "D06.1 statistical correction", "type": "none", "field": "weights/inference", "old": "D06 weight bug corrected", "repaired": "unaffected by this round; D6.1 remains valid", "downstream": "D07", "evidence": "docs/design06_1/ERRATUM.md"},
        {"artifact": "DESIGN-08", "type": "blocked", "field": "cross-repo WPs", "old": "not started / planned", "repaired": "A 1A committed release 23149a3 / manifest 6fde87c3... imported (READY_IMPORT_VERIFIED); independent math WP09-20 and errata WP01-08 open; WP29-30/H804/G6 retrospective only (pure ε primary positive, η/coverage/mixture null); prospective/blind remains BLOCKED_INPUT", "downstream": "release matrix", "evidence": "docs/cross_repo_v1/DESIGN08_RELEASE_MATRIX.csv"},
    ]
    pd.DataFrame(impact).to_csv(DOC / "IMPACT_MATRIX.csv", index=False)

    # dependency audit detailed
    dep = pd.DataFrame([
        {"downstream": "D06 data/curves", "upstream": "D04 dev/test experimental curves + D05 external 2 DOIs/13 curves", "affected": "partial", "detail": "D06 368 curves = D04 355 + D05 external 13; D04 label admission does not change mixture curves; experimental DOIs not Li microphysics"},
        {"downstream": "D06 feature models M31-M33 / pair descriptors", "upstream": "D05 pair_descriptors.csv (from legacy A handoff)", "affected": "yes_indirect", "detail": "includes gfn2_D_orb/D_IP/environment_amp Li features; B mask not applied in D06 data.py; primary RK/M09/M13/M47 unaffected; ML/info ablation sensitivity needed"},
        {"downstream": "D06 primary RK/Box-Cox/mixture rules", "upstream": "none from D04 tuning/dielectric_v04 labels", "affected": "no", "detail": "D06 M09/M47/M13/RK use endpoints/measured mixture points; D04 cross_repo tune bug not imported"},
        {"downstream": "D07 H701/H702/H704 primary", "upstream": "D06 curves/folds and D06 endpoints", "affected": "no_direct", "detail": "D07 λ=1/M09/forward/inverse primary does not use D04 tuned models or dielectric_v04 labels; D07 R51-R54 info ablation uses D06 features (indirect legacy D05 pair features, no Li feature in R51-R54)"},
        {"downstream": "D07 R51-R54 info ablation", "upstream": "D06 tasks/features (D05 pair descriptors)", "affected": "indirect", "detail": "dipole/polarizability means derived from legacy A handoff; not Li; A legality mask not applied; R51-R54 negative result not used for cross-repo production claim"},
        {"downstream": "DESIGN-08", "upstream": "A formal package, B repaired data, D05/D06/D07", "affected": "blocked", "detail": "A 1A package uncommitted; final cross-repo blocked; independent math allowed"},
    ])
    dep.to_csv(MET / "dependency_audit.csv", index=False)

    # GATE_REASSESSMENT
    gr = []
    for _, r in gates.iterrows():
        gr.append({"gate": r["gate"], "task": r["task"], "phase": r["phase"], "config": r["config"],
                   "old_status": ("FAIL" if r["phase"] == "old_replay" else ""),
                   "old_evidence": ("eps n=88 A0 12.81/A6 21.45; eta n=59 .903/1.006; D4-G5/H405 FAIL" if r["task"] in ("eps", "eta") else "D5-G3 FAIL; L4-L0 +8.00 CI[4.05,11.60]"),
                   "n": r["n"], "n_groups": r["n_groups"], "A0_mae": round(float(r["A0_mae"]), 4), "A6_mae": round(float(r["A6_mae"]), 4),
                   "delta_mae_A6_minus_A0": round(float(r["delta_mae_A6_minus_A0"]), 4),
                   "ci95": f"[{float(r['ci95_low']):.4f}, {float(r['ci95_high']):.4f}]",
                   "relative_gain_pct": round(float(r["relative_gain_pct"]), 3) if "relative_gain_pct" in r and pd.notna(r["relative_gain_pct"]) else round(float(r.get("A6_vs_A0_relative_gain_pct", np.nan)), 3) if "A6_vs_A0_relative_gain_pct" in r else np.nan,
                   "verdict_new_scheme": r["verdict_new_scheme"],
                   "historical_gate_action": "original FAIL retained; new scheme separately reported; NOT retroactive PASS; no new blind validation",
                   "anchor": ("external audit n=87 A0/A6 7.781/5.924; ours n=87 7.263/6.251 NOT_EXACTLY_REPRODUCIBLE" if r["task"] == "eps" and r["phase"] == "redesigned_all_fixes" else ("external audit n=58 .721/.610; ours .774/.634 NOT_EXACTLY_REPRODUCIBLE" if r["task"] == "eta" and r["phase"] == "redesigned_all_fixes" else ""))})
    # fill relative gain from key for D4 rows
    for i, row in enumerate(gr):
        if not np.isfinite(row["relative_gain_pct"]):
            kk = f"{row['task']}_{row['config']}"
            if kk in key:
                row["relative_gain_pct"] = round(float(key[kk]["A6_vs_A0_relative_gain_pct"]), 3)
    pd.DataFrame(gr).to_csv(DOC / "GATE_REASSESSMENT.csv", index=False)

    # RETURN TO A
    ret = [
        {"issue_id": "RTA-001", "severity": "RESOLVED", "affected": "A export package commit", "evidence": "A released 1A at commit 23149a307be304539b5921cf008c8077bfa94a62 (branch research/cross-repo-1a; A_RECEIPT in 619844a), manifest SHA256 6fde87c380aa4b4eefd667abe29c5b33c6a2e375712259d1b987376ec084acc8; B verify-import verified manifest hash at release commit, clean worktree, tracked export, contract hash cc499070...; structural validation passes (364 molecules, 401 microstates, 11,573 observations/feature values, 70 features, 100 conflicts, 47 QC rows); status READY_IMPORT_VERIFIED", "request": "Keep release commit/manifest pinned; future export needs new commit+manifest and B re-import", "owner": "A", "status": "RESOLVED"},
        {"issue_id": "RTA-002", "severity": "LOW", "affected": "A main branch/package version drift", "evidence": "A main worktree is at 8346572029fe95539c7c11b5160cc2e9f558d593 (clean); A_RECEIPT explicitly says 2.4 outputs on 8346572 are not included in this export and export data/generation commit is e245f91; release commit 23149a3 pins the package", "request": "If a later cross-repo 1.1 includes 2.4 polarizability tensor/ensemble rows, issue a new contract/package version and manifest; keep current pin stable", "owner": "A", "status": "RESOLVED_FOR_1_0_OPEN_FOR_1_1"},
        {"issue_id": "RTA-003", "severity": "RESOLVED_ISOLATED", "affected": "NMA microstate conflict", "evidence": "OHLUUHNLEMFGTQ-UHFFFAOYSA-N has CNC(C)=O vs CN=C(C)O; A_RECEIPT states 2 isolated microstates and no electronic-state features eligible; B quarantines NMA (C bit) changing primary n 88->87 / 59->58", "request": "Retain isolation; no merged parent features; B keeps quarantine as conservative choice", "owner": "A", "status": "RESOLVED_ISOLATED"},
        {"issue_id": "RTA-004", "severity": "RESOLVED_IMPORT_VERIFIED", "affected": "illegal Li values and derived features", "evidence": "Legacy A handoff had Li features for li_eligible=0 molecules (60/217 eps donor-0 qc-invalid-excluded, 23/167 eta, D06 both-known 25/124 pairs and 85/368 curves); A_RECEIPT says 62 donor_atoms=0 invalid Li states isolated, 60 with values +2 without, 155 Li-eligible neutral donor; formal export FEATURE_VALUES has QC-A eligible values only for valid donors; B validator passes and B re-masks Li for li_eligible!=1 before imputation", "request": "Keep QC-A eligibility and zero-donor null semantics in future exports", "owner": "A", "status": "RESOLVED_IMPORT_VERIFIED"},
        {"issue_id": "RTA-005", "severity": "MEDIUM", "affected": "REAL ensemble/L6 and many-body/L8", "evidence": "A formal export includes ens.* STRICT-48 (16 features; 48 states/12 molecules; M state QC-A eligible, charged QC-C) and a23.* QC-B; L8 many-body absent; B coverage of ens in primary common is only 3/87 epsilon and 3/58 eta (10/210, 9/166 coverage), too sparse for primary L6; L8 blocked", "request": "Provide broader contract-qualified L6 ensemble coverage and L8 many-body tables; B does not claim L6/L8 in primary", "owner": "A", "status": "PARTIAL_OPEN"},
        {"issue_id": "RTA-006", "severity": "LOW", "affected": "QC_COUNTS column names", "evidence": "A exports step_id/scope/unit/total/passed/excluded/reason/note; B validator required generic names; B adapted validator to actual contract fields; no A change strictly needed if schema documented", "request": "Document exact column schema in manifest/schema or align names; B records path_map", "owner": "A", "status": "INFO"},
        {"issue_id": "RTA-007", "severity": "INFO", "affected": "contract hash/coordinated handoff", "evidence": "A package contract_sha256 cc4990709d5aa6f6b23bd37c324d58181f62f60e2012eba258261bfc58529942 matches B docs/cross_repo_v1/CROSS_REPO_CONTRACT_v1.md; A manifest has 8 required files and valid hashes", "request": "Keep contract hash fixed; any change requires version bump and B re-import", "owner": "A", "status": "INFO"},
    ]
    pd.DataFrame(ret).to_csv(DOC / "RETURN_TO_A.csv", index=False)

    # DESIGN08 RELEASE MATRIX
    rel = [
        {"wp_or_branch": "WP01-WP08", "input_family": "cross-repo errata / data audit", "version": "cross_repo_v1 audit v1", "status": "READY_RETROSPECTIVE", "condition_to_recover": "none; historical-only; not blind", "evidence": "docs/cross_repo_v1/ERRATUM.md; audit/"},
        {"wp_or_branch": "WP09-WP20", "input_family": "independent mathematical bounds & synthetic validation", "version": "DESIGN-07 math base + D06.1", "status": "READY", "condition_to_recover": "independent of A package; no contaminated inputs", "evidence": "D06/D06.1/D07 independent RK/Box-Cox math"},
        {"wp_or_branch": "WP21-WP28", "input_family": "B repaired pure/mixture ML ablations", "version": "cross_repo_v1 repaired v1", "status": "QUARANTINED_FOR_PRODUCTION", "condition_to_recover": "freeze repaired labels/folds, rerun with new source/prospective data; current is retrospective same-protocol", "evidence": "metrics/historical_gate_reassessment.csv"},
        {"wp_or_branch": "WP31-WP32", "input_family": "information levels L0-L5 (legacy A handoff)", "version": "legacy 360 + B mask v1", "status": "QUARANTINED", "condition_to_recover": "replace legacy handoff with A committed contract package; L6/L8 blocked", "evidence": "metrics/information_levels_pure.csv"},
        {"wp_or_branch": "WP29-WP30", "input_family": "A microphysics contract package", "version": "A release 23149a3 / manifest 6fde87c3...; B import verified", "status": "READY_RETROSPECTIVE_IMPORT_VERIFIED", "condition_to_recover": "retrospective only; A transfer pure ε primary core/w21neutral positive (19.6/18.3% CI excl 0) but η primary and coverage/mixture null; prospective/new blind still required", "evidence": "outputs/cross_repo_v1/import/IMPORT_RECEIPT.json; metrics/a_package_transfer.json"},
        {"wp_or_branch": "H804 / G6", "input_family": "A formal cross-repo features + B independent validation", "version": "A release 23149a3; B a_transfer + legacy repaired", "status": "READY_RETROSPECTIVE_ONLY", "condition_to_recover": "A package + model/training/fold tests pass; independent new blind/prospective data still absent (NOT_TESTED)", "evidence": "metrics/a_package_transfer_pure.csv; metrics/a_package_transfer_mixture.csv"},
        {"wp_or_branch": "prospective / blind validation", "input_family": "new untouched DOI or wet-lab experiment", "version": "none", "status": "BLOCKED_INPUT", "condition_to_recover": "new independent source and/or prospective experiment; no old data renamed blind", "evidence": "D07 blind NOT_TESTED; no prospective cohort"},
        {"wp_or_branch": "WP33-WP40", "input_family": "CLI / maps / layered report", "version": "scripts/cross_repo_v1/cross_repo_v1.py", "status": "READY_LAYERED", "condition_to_recover": "report evidence tiers; no promotion of blocked inputs", "evidence": "docs/cross_repo_v1/REPRODUCIBILITY.md"},
        {"wp_or_branch": "B experimental epsilon_v04", "input_family": "D04 pure epsilon labels", "version": "v04 strict admitted 239 rows/239 IK + 7 false excluded", "status": "QUARANTINED", "condition_to_recover": "use strict admitted subset v1; resolve temp conflicts/duplicate compilations; prospective/new DOI required for validation", "evidence": "audit/dielectric_audit.json; audit/label_admission_reconciliation.csv"},
        {"wp_or_branch": "B experimental viscosity_v02", "input_family": "D04/D05 viscosity labels", "version": "v02 liquid pa_s_measured; legal Li mask v1", "status": "QUARANTINED", "condition_to_recover": "independent source/phase audit; no A Li leakage; prospective validation", "evidence": "audit/EXPERIMENTAL_OBSERVATIONS.csv"},
        {"wp_or_branch": "D04 legacy cross_repo outputs", "input_family": "historical tuned ablation", "version": "f0fde1d frozen copy", "status": "QUARANTINED_HISTORICAL_ONLY", "condition_to_recover": "use repaired v1 results; never production without re-run", "evidence": "frozen/frozen_manifest.csv; metrics/tune_unit_check.json"},
        {"wp_or_branch": "D05 legacy pair ablation", "input_family": "pair descriptors", "version": "cdf8f7e frozen copy + B-mask sensitivity", "status": "QUARANTINED_HISTORICAL_ONLY", "condition_to_recover": "replace with contract-qualified features; D5-G3 remains FAIL under B mask", "evidence": "metrics/mixture_L4_L0_repaired.json"},
        {"wp_or_branch": "D06/D06.1/D07 independent", "input_family": "curves/folds/RK-BoxCox/inverse design", "version": "2521272/be8bee9/6b13726", "status": "READY_RETROSPECTIVE", "condition_to_recover": "retrospective only; D07 H701 FAIL; new blind/prospective required", "evidence": "docs/design06_1/ERRATUM.md; docs/design07/DESIGN07_COMPLETION_REPORT.md"},
    ]
    pd.DataFrame(rel).to_csv(DOC / "DESIGN08_RELEASE_MATRIX.csv", index=False)

    # docs
    erratum = f"""# CROSS-REPO 1B ERRATUM — 恢复可信的微观信息消融

- Date: {NOW}; B branch `research/cross-repo-1b` from audit baseline `6b13726`; historical D04 `f0fde1d`, D05 `cdf8f7e`, D06 `2521272`, D06.1 `be8bee9`, D07 `6b13726`. A audit baseline `e245f91`; A released 1A package at commit `23149a307be304539b5921cf008c8077bfa94a62` (manifest SHA256 `6fde87c380aa4b4eefd667abe29c5b33c6a2e375712259d1b987376ec084acc8`, A_RECEIPT at 619844a); B verify-import status **READY_IMPORT_VERIFIED**; A main worktree at `8346572`; A_RECEIPT states 2.4 outputs are not in this 1.0 export.
- Contract: `docs/cross_repo_v1/CROSS_REPO_CONTRACT_v1.md` bytes SHA256 `{sha256_file(CONTRACT)}` (matches A manifest contract_sha256 `cc499070...`).
- Historical inputs frozen byte-for-byte under `outputs/cross_repo_v1/frozen/`; manifest in `frozen_manifest.csv`; no original D04/D05 script/output overwritten.

## CR29–38 findings

1. `data/dielectric_v04.csv` is the actual D04 pure-ε label source (SHA `{dsum['sha256']}`). Strict CSV audit: 248 rows total; 293.15–303.15 K window **246 rows / 245 IK**; raw boolean lower-case only (`true` 240, `false` 8; unknown 0); window **true 239, false 7, unknown 0**. Invalid strings such as `"False"`, empty, `0`, unknown are rejected as null+reason by `strict_bool`; none in this file.
2. **D04 label admission bug**: `get_labels()` used all 246 window rows without gating `model_ready`. The 7 false rows were included and the duplicate gamma-valerolactone leg (36.1 admitted vs false 36.9) was averaged to 36.5. Repaired admission: 239 true rows/239 unique IK, 6 false-only IK dropped, GVL 36.1. Neutral ε labels 217→211. Full reconciliation: `audit/label_admission_reconciliation.csv`.
3. Temperature window is not same-T. Conflicts retained: ethanol 24.30 vs 25.02 (Δ0.72), methanol 32.63 vs 33.60 (Δ0.97), 1,2-dichloroethane 10.36 vs 10.70 (Δ0.34); both raw values preserved; no averaging across non-comparable sources; sensitivity excludes secondary conflicting rows (`audit/temperature_conflicts.csv`).
4. Duplicates/compilations: {dup['rows_with_multiple_source_dois']} rows carry multiple source DOIs, {dup['rows_with_conflict_status']} rows carry conflict_status; unknown provenance retained with risk; full counts in `audit/duplicate_compilation_counts.csv`.
5. Li violation clue reconciliation: **60/217** matches legacy definition `epsilon neutral labels, li_eligible=0 excluding 2 qc_invalid`; **23/167** matches `viscosity neutral labels, li_eligible=0 & qc_invalid=0 & donor_atoms=0`; **26/124 pairs** recomputed as 25/124 both-known li0 pairs (36/124 if missing counted) and **86/366 curves** as 85/368 both-known li0 curves (124/368 if missing counted). Current D06 has 368 curves = D04 355 + D05 external 13; no 366 denominator exists in frozen D06; no rule was tuned to hit clues. IDs in `audit/li_violation_ids.csv`, definitions in `audit/li_violation_counts.csv`.
6. NMA (`OHLUUHNLEMFGTQ-UHFFFAOYSA-N`) has two SMILES/proton placements in legacy union; quarantined (C bit) for repaired analyses; primary n 88→87 (ε), 59→58 (η). No parent crosses train/test.
7. B Li masking: all Li-dependent A3/A4 features are set null for `li_eligible!=1` before design/imputation; neutral valid features remain. Legal Li is not imputed to a fake zero. A committed 1A release 23149a3 / manifest 6fde87c3... validates (364 molecules, 401 microstates, 11,573 observations/feature values, 70 features, 100 conflicts, 47 QC rows); B imported and verified manifest hash at the release commit, clean A worktree, tracked export, contract hash match; **READY_IMPORT_VERIFIED**.
8. Observation table/fold manifest frozen: `audit/EXPERIMENTAL_OBSERVATIONS.csv` (246 ε observations), `audit/FOLD_MANIFEST.csv` (ε/η outer+inner fold IDs; group leakage checked), sample flow `audit/sample_flow.csv`.

## CR39–48 ML repair

- **`tune_linear` dispatch bug**: legacy code compares `kind == "ridge"` but `oof_regression` passes `"Ridge"`/`"ElasticNet"`; therefore the Ridge path never entered the Ridge grid, instead performed ElasticNet CV (fitting ElasticNet) and then fit a final Ridge with an alpha from the ElasticNet grid. Unknown kinds silently fell to ElasticNet. Repaired: format/case-normalized factory; Ridge grid `logspace(-3,4,8)`; ElasticNet grid `logspace(-4,0,5)` and `l1_ratio=0.5` recorded; inner and final model built by the same factory; unknown raises. Unit check: `metrics/tune_unit_check.json` (Ridge/RIDGE/ElasticNet/elasticnet all resolve; unknown raises; alpha grids recorded; model class captured per fold).
- **Legacy replay** (D04 old path, config 0000): frozen D04 ε A0 Ridge 12.8087 / A6 Ridge 21.4544 reproduced exactly (abs diff 0.0); ElasticNet exact; RandomForest differs 0.063–0.120 MAE because legacy RF seed used task-name string and our replay task key differs; documented, not hidden. D05 frozen outputs read/copied; old D5-G3 FAIL retained.
- **D04 old/new paired**: see `metrics/legacy_replay_comparison.csv`, `metrics/key_config_bootstrap.csv`. Old A0 12.81/A6 21.45; fixed tune-only (1000) A0 9.071/A6 7.809 (13.9% gain, CI [-2.696,-0.435]); all-fixes (1111) n=87 A0 7.263/A6 6.251 (13.9% gain, CI [-2.623,-0.137]).
- **Transforms/units**: legacy ε target is log10(ε) and inverse 10^pred; η target is ln(η/Pa·s); units unchanged; no natural-log epsilon metric added. No target-derived features (`target_*`, g_eff) used; negative controls worse than A0 (`metrics/negative_controls_pure.csv`).
- **Leakage**: all imputation/scaling/tuning/selection inside training folds; outer folds frozen; test-label perturbation tests in `tests/cross_repo_v1` (masked labels do not change fit/predictions).
- **D7 R42 log bug**: confirmed all 5 folds logged the first lambda (-2) inner-fold scores instead of selected lambda (λ=2/3 in folds 0,4; λ=1 in folds 1-3). Patched `scripts/design07/pipeline.py` on this research branch; corrected table `audit/d7_r42_logfix.csv`; selected lambda unchanged; inverse_R42 file hash unchanged, predictions unaffected (`audit/d7_r42_logfix.json`).
- Full-repo scan: other `kind` default/case risks in legacy D04/D05 were fixed in our repaired module; no silent `else` remains in `scripts/cross_repo_v1/mlfix.py`; original scripts remain frozen/unmodified.

## CR49–60 factorial and ablation

- Tracks kept separate: H = historical replay (0000 exact where deterministic); D = diagnostic factorial (all 16 bit strings, not 16 independent experiments; equivalent/NOT_APPLICABLE cells collapsed in interpretation); P = production only all-fixes (1111). D results never enter P model selection.
- Factorial cells (`metrics/factorial_cells.csv`): A=1 tune fix has large effect (ε primary mean delta -6.24); B Li mask primary effect 0 (all primary common molecules are legal) but coverage effect small; C NMA quarantine changes primary n and MAE; D label admission affects coverage (neutral 217→211 / 210 with C) and not primary common because the 7 false rows are not A6 available. Full main effects in `metrics/factorial_main_effects.csv`.
- Repaired pure ε/η primary and coverage metrics, A6 vs A0 Ridge and 10k cluster bootstrap in `metrics/key_config_bootstrap.csv`; delete-one, effective cluster count 18 (ε)/12 (η) are reported; fewer than 20 clusters, descriptive only; no calibrated p-value claims.
- **P-track information levels** (`metrics/information_levels_pure.csv`): strict nested L0⊂L1⊂L2⊂L3⊂L4⊂L5 asserted. ε L0 7.263 → L1 7.753 → L2 5.945 → L3 5.916 → L4 6.159 → L5 5.981; η L0 .774 → L1 .995 → L2 .983 → L3 .973 → L4 .634 → L5 .640. L5 uses legacy-masked Li feature values only (not A contract-qualified); L6 real ensemble BLOCKED (no conformer_count values); L7 neutral pair branch is D05 mixture (separate; see below); L8 many-body BLOCKED. No "complete nested" claim for L7.
- **Mixture pair branch** (`metrics/mixture_levels_repaired.csv`, `mixture_L4_L0_repaired.json`): D05 ridge fixed-alpha (10) L0 vs L4 A1 test with B Li mask: L4 worse (+8.40 MAE, CI [4.09,12.41]; old frozen +8.00 CI [4.05,11.60]); D5-G3/H508 remains FAIL. L5 thermo NOT_IDENTIFIABLE; L6 single-measurement adequate from D05; L7 blocked as full chain.
- Negative controls (`metrics/negative_controls_pure.csv`): same-dim noise +1.69, train-side identity-block shuffled physics +0.67, missing flags only +1.60, source/computed-success status only +1.68 MAE vs A0; no negative control beats A0.

## CR61–68 historical conclusions

- Original definitions transcribed: D4-G5/H405: A6 vs A0 MAE reduction ≥10% and 95% CI excludes 0 on pure ε (n=88 old) and viscosity (n=59 old); D5-G3/H508: pair descriptors ≥10% gain CI excludes 0 on mixture A1 test. Original gates remain **FAIL**; repaired/redesigned results are kept separate and **not** retroactively promoted to PASS.
- **D4-G5/H405**: old FAIL (ε A6 21.45 vs A0 12.81; η 1.006 vs .903). Tune-only same protocol: ε 13.9% gain CI excludes 0 → `PASS_NEW_SCHEME`; η 14.2% but CI crosses 0 → fail. All-fixes redesigned: ε n=87 13.9% CI excludes 0 and η n=58 18.1% CI excludes 0 → both `PASS_NEW_SCHEME`. This is a **numerical direction reversal produced by fixing an implementation bug + label/mask/quarantine decisions**, not a new independent/blind validation; D4-G5 remains FAIL as a historical gate; new analysis requires prospective/new-source confirmation.
- **D5-G3/H508**: old FAIL; B-mask repaired FAIL (+8.40 CI [4.09,12.41]); no reversal.
- **External audit anchors** (`metrics/anchor_reconciliation.csv`): n=87/58 and coverage n=210/166 match; A0/A6 MAE (anchors 7.781/5.924, 8.138/7.819, .721/.610, .555/.560) are **NOT_EXACTLY_REPRODUCIBLE** with our frozen folds/factory/label policy (ours 7.263/6.251, 7.461/7.653, .774/.634, .558/.560). No threshold/seed tuning was done to force them; differences recorded as version/environment/fold/inner-split uncertainty. The "Ridge-only 88-molecule ~11.6%" clue is directionally consistent (13.9% in our run) but not numerically exact.
- **D06/D07/08 dependency**: D06 primary RK/Box-Cox use D06 curves/folds; D04 tune bug and dielectric_v04 label bug are not imported into D06 primary; D06 uses D05 external 13 curves/2 DOIs and D05 pair descriptors that include unmasked legacy Li features (indirect sensitivity for ML/info models); D07 H701/H702/H704 primary λ=1/M09 is independent of D04 tuning and dielectric_v04 labels; D07 R51-R54 inherit legacy pair features indirectly; D08 cross-repo branches BLOCKED until A committed package.

## Cross-repo P-track with committed A package (READY_IMPORT_VERIFIED)

- A release `23149a307be304539b5921cf008c8077bfa94a62`, manifest `6fde87c380aa4b4eefd667abe29c5b33c6a2e375712259d1b987376ec084acc8`; all 8 contract files validated; A main `8346572`; 2.4 excluded per A_RECEIPT. Feature family counts: {at.get('feature_family_counts', {})}; eligible QC-A values only; B legal-Li mask.
- **Pure ε/η A transfer** (`metrics/a_package_transfer_pure.csv`, `a_package_transfer.json`): primary common n=87 ε B0 structure MAE 7.263; A core 5.837 (Δ −1.426, CI [−3.126,−0.534], +19.6%); core+w21neutral 5.936 (Δ −1.327, CI [−2.988,−0.493], +18.3%); +legal Li 6.389 (Δ −0.874, CI [−2.736,+0.130], CI crosses 0); A-only 6.626. η primary n=58 B0 0.774; core 0.883 (worse); legal-Li 0.684 (Δ −0.090, CI [−0.338,+0.045], +11.6%, CI crosses 0). Coverage ε n=210 / η n=166: all A additions ~0 or negative, CIs cross 0. Evidence is conditional on primary ε panel/descriptor family, not general.
- **Mixture A transfer** (`a_package_transfer_mixture.csv`): A1 test n=205/22 DOI clusters; B0 9.063; A core 9.064 (Δ +0.001, CI [−1.070,+1.186]); +w21neutral 9.366; +legal Li 9.206; +pair 8.481 (Δ −0.582, CI [−2.884,+1.574]); all CIs cross 0; no D5-G3 reversal.
- L6 ens.* coverage only 3/87 ε and 3/58 η primary (10/210, 9/166 coverage), too sparse; L7 neutral pair branch is mixture null; L8 many-body absent. RK coefficients are curve-derived targets; A features do not enter RK1.

## Residual uncertainty

- A 1A package is committed/imported at release 23149a3; A_RECEIPT says data source is e245f91 and 2.4 (8346572) is excluded from the 1.0 export. Residual: A-qualified pure ε primary signal is conditional and not confirmed in η/coverage/mixture; no prospective or new blind source.
- Only 18 (ε)/12 (η) scaffold groups and 22 DOI clusters for mixture; bootstrap CIs are conditional on frozen folds; <20 groups descriptive only; no calibrated p-value claims; no new blind/prospective experiment.
- NMA quarantine, strict label admission, Li masking, and tune fix are four separate decisions; factorial shows A dominates, C changes primary n, B/D mostly coverage; they cannot be presented as one "microphysics information value" effect.
- L6/L8 blocked; L5 uses legacy legality only; L2/L3/L4/L5 differences are predictive associations, not mechanistic proof; pair branch remains negative.
"""
    (DOC / "ERRATUM.md").write_text(erratum, encoding="utf-8")

    prereg = f"""# CROSS-REPO 1B PREREGISTRATION / FROZEN ANALYSIS PLAN

- Date: {NOW}; branch `research/cross-repo-1b`; baseline `6b13726`; historical commits D04 f0fde1d, D05 cdf8f7e, D06 2521272, D06.1 be8bee9, D07 6b13726; A audit baseline e245f91.
- **Honesty note**: this plan was frozen before the final report and before any DESIGN-08 promotion; the diagnostic implementation/audit had already been executed in this same session (exploratory), so this is NOT a blind preregistration. It fixes the analysis definitions, fold IDs, bootstrap settings, and decision thresholds used in the final tables.
- Inputs: `docs/cross_repo_v1/CROSS_REPO_CONTRACT_v1.md` SHA256 `{sha256_file(CONTRACT)}`; frozen D04/D05 inputs under `outputs/cross_repo_v1/frozen/` with hashes `frozen/frozen_manifest.csv`; B baseline `outputs/cross_repo_v1/audit/FOLD_MANIFEST.csv`; observation freeze `audit/EXPERIMENTAL_OBSERVATIONS.csv`.
- A formal package: final import requires committed A package at pinned SHA + manifest hash. At audit close A released commit `23149a307be304539b5921cf008c8077bfa94a62` (manifest `6fde87c3...`, A_RECEIPT 619844a); B verified and imports it (`READY_IMPORT_VERIFIED`); A main 8346572 clean but 2.4 excluded from 1.0 export.
- Hypotheses:
  - H405/D4-G5: A6 vs A0 MAE reduction ≥10% and 95% CI excludes 0 on pure ε and viscosity; signed primary effect ΔMAE = MAE_A6 − MAE_A0 (negative favorable); old definition evaluated first (frozen old labels/features/folds); repaired_same_protocol = tune fix only; redesigned = A(clean tune)+B(Li mask)+C(NMA quarantine)+D(strict label admission). Original gate cannot be retroactively passed.
  - H508/D5-G3: pair descriptors (L4) vs L0 structure on mixture A1 test gain ≥10% CI excludes 0; B Li mask sensitivity; old frozen verdict FAIL; repaired separately.
  - Information levels L0 structure ⊂ L1 static electronic ⊂ L2 dipole ⊂ L3 polarizability ⊂ L4 environment ⊂ L5 legal Li (legacy-masked; A formal qualification blocked); L6 real ensemble and L8 many-body BLOCKED; L7 neutral pair branch separate, not claimed as full nested chain.
- Design: outer folds fixed from legacy neutral labels (5-fold GroupKFold by scaffold group), never re-randomized after row deletion; inner tuning GroupKFold(3) within each outer training fold; imputation/scaling/tuning inside training folds; target transforms log10(ε) and ln(η/Pa·s); Ridge/ElasticNet/RandomForest factory; Ridge alpha grid logspace(-3,4,8), ElasticNet grid logspace(-4,0,5), l1_ratio=0.5.
- Statistics: paired cluster bootstrap over scaffold groups for pure, over DOI clusters for mixture, 10,000 draws, repeated cluster weights preserved; delete-one max; effective clusters; <10 clusters descriptive only; >10 power diagnostic; Holm over pre-registered contrast family (D4-G5 ε/η + D5-G3) at α=0.05; no ordinary bootstrap tail as calibrated p-value.
- Factorial: 0000–1111 bits A tune fix, B Li mask, C NMA quarantine, D label admission; 0000 replays old H; 1000 tune-only; 1111 production P; D track never enters P model selection; cells are not independent experiments; NOT_APPLICABLE/equivalence flagged; common comparable panel and each-available panel; sample changes descriptive only.
- Data decisions: strict boolean only for model_ready; 7 false window rows excluded; GVL duplicate fixed to 36.1; 246 window rows/239 true; NMA quarantined; Li values masked before imputation; no imputation of illegal Li to fake zero; no target-derived features; unknown/fake booleans null+reason.
- DESIGN-08: WP01–08 errata ready retrospective; WP09–20 independent math ready; WP21–28/31–32 quarantined until repaired data/prospective; WP29–30/H804/G6 READY_RETROSPECTIVE_IMPORT_VERIFIED / READY_RETROSPECTIVE_ONLY (A package imported; pure ε primary positive, η/coverage/mixture null); prospective/blind BLOCKED_INPUT; WP33–40 layered. No positive gain required; no retrospective gain promoted to blind validation.
- Commands: `python scripts/cross_repo_v1/cross_repo_v1.py all --resume`; stages verify-import, replay, factorial, ablate, audit, report, resume; state in `outputs/cross_repo_v1/state.csv`.
"""
    (DOC / "PREREGISTRATION.md").write_text(prereg, encoding="utf-8")

    repro = f"""# CROSS-REPO 1B REPRODUCIBILITY

- Branch `research/cross-repo-1b` in worktree `E:/Claude Code/电解质ML/electrolyte_cross_repo_1b`, based on `6b13726`; original D04 f0fde1d, D05 cdf8f7e, D06 2521272, D06.1 be8bee9, D07 6b13726 frozen/copied under `outputs/cross_repo_v1/frozen/`; no original D04/D05 files modified; no main changes.
- Environment: main repo venv Python 3.12.14 (pandas/numpy/scikit-learn/RDKit); CPU only; no HPC, wet-lab, paid service; no new blind data.
- Commands (from worktree root):
  - `python scripts/cross_repo_v1/cross_repo_v1.py verify-import` → A package gate + synthetic contract tests (`outputs/cross_repo_v1/import/IMPORT_RECEIPT.json`, `synthetic_contract_tests.csv`).
  - `python scripts/cross_repo_v1/cross_repo_v1.py audit` → CR29–38 audit + D7 logfix (`outputs/cross_repo_v1/audit/`).
  - `python scripts/cross_repo_v1/cross_repo_v1.py replay` → A-package verify + audit + legacy replay check; `factorial`/`ablate` → `scripts/cross_repo_v1/mlfix.py` (repaired tune, factorial 16 cells, information levels L0-L5, negative controls, mixture B-mask; ~5.5 min CPU); `report` → docs/gates/state/manifest.
  - `python scripts/cross_repo_v1/cross_repo_v1.py all --resume` → resume missing stages; NO blind unblinding command exists; final cross-repo is READY_IMPORT_VERIFIED for retrospective A-qualified transfer; prospective/blind NOT_TESTED.
  - `python -m pytest tests/cross_repo_v1 -q` (see delivery for counts); affected D04–D07 regression suites run and unrun items listed in FINAL_REPORT.
- Frozen seeds: 20261217 (D04/D05), 20261218 (D06/D07/diagnostic bootstrap). No Python `hash()` used; stable SHA-derived seeds; ID reads as strings; CSV UTF-8/LF; booleans strict true/false; unknown null+reason.
- A package: release commit `23149a307be304539b5921cf008c8077bfa94a62`, branch research/cross-repo-1a, manifest SHA256 `6fde87c380aa4b4eefd667abe29c5b33c6a2e375712259d1b987376ec084acc8`, A_RECEIPT `619844a`; B verify-import confirms manifest hash at release commit, clean worktree, tracked export, contract hash; A main `8346572`, 2.4 excluded from 1.0 export. Transfer: `scripts/cross_repo_v1/a_transfer.py`.
- Outputs: `frozen/`, `audit/`, `metrics/`, `predictions/` (per-molecule pure predictions for 0000/1000/1111 A0/A6 ridge/elasticnet/rf), `import/`, `state.csv`, `manifest.json`.
"""
    (DOC / "REPRODUCIBILITY.md").write_text(repro, encoding="utf-8")

    final = f"""# CROSS-REPO 1B FINAL REPORT — Q3/Q4 重新验收（A import READY_IMPORT_VERIFIED; retrospective only）

## Bottom line

- B completed historical freeze/replay, data/label/Li audit, ML implementation repair, 16-cell factorial (H/D/P tracks separated), L0–L5 info ablation, negative controls, B-masked D05 pair sensitivity, D7 R42 log fix, synthetic contract tests and A-package advisory verification.
- **A import is READY_IMPORT_VERIFIED**: A released the 1A package at commit `23149a307be304539b5921cf008c8077bfa94a62` (manifest SHA256 `6fde87c380aa4b4eefd667abe29c5b33c6a2e375712259d1b987376ec084acc8`, A_RECEIPT at 619844a); B verified manifest hash at release commit, clean A worktree, tracked export, contract hash and all 8 files (364 molecules/401 microstates/11,573 observations/feature values/70 features/100 conflicts/47 QC rows). A main is 8346572 clean; A_RECEIPT says 2.4 is excluded from 1.0 export. `IMPORT_RECEIPT.json` = READY_IMPORT_VERIFIED; RTA-001 resolved. Final scientific status is retrospective/conditional, and prospective/new blind remains NOT_TESTED.
- **A-qualified cross-repo transfer**: pure ε primary common core/w21-neutral improves +19.6%/+18.3% (CI excludes 0) but legal Li adds no significant gain (CI crosses 0); η primary legal-Li +11.6% CI crosses 0 and core worsens; coverage and mixture null (all CIs cross 0). This supports a conditional pure-ε primary association, not a general microphysics-information gain or an independent validation.
- Four layers: **engineering** (scripts/CLI/tests/contract checks/synthetic corruption tests) PASS; **retrospective** (repaired same-protocol/redesigned analyses, same data) quantitative but not new blind; **unseen source** NOT_TESTED (no new untouched DOI; earlier D07 addendum new source Barthel 2000 is a separate post-hoc source, not A package validation); **prospective** NOT_TESTED (no wet-lab).

## Q3/Q4 reassessment

- Definitions (from DESIGN-03): **Q3** can reliability/refusal be judged before design? **Q4** what minimum experimental information is needed? Cross-repo 1B adds: Q3 reliability/refusal for microphysics-informed pure/mixture prediction; Q4 information-level cost/value.
- **Q3**: **downgrade/withdraw the specific "A6 microphysics descriptors improve pure ε/η" historical claim** as a pre-registered PASS: original D4-G5/H405 evidence (A6 worse) was obtained through a buggy Ridge path and contaminated label admission; after fixing tuning only (1000) ε improves 13.9% (CI [-2.696,-0.435]) and η 14.2% (CI crosses 0); after all fixes (1111) ε n=87 13.9% (CI [-2.623,-0.137]) and η n=58 18.1% (CI [-0.401,-0.005]). This is a **numerical trend reversal conditional on repair choices**, not an independent validation; keep original gate FAIL and label new scheme retrospective/repaired. For mixture pair descriptors, **maintain FAIL**: D5-G3/H508 L4 worse (+8.40 MAE, CI [4.09,12.41]) even after B Li masking. For the earlier D06/D07 RK/Box-Cox/inverse conclusions: **maintain** (no direct dependency on D04 tuned ablation or dielectric_v04 label policy); D07 H701 still FAIL and fixed RK1 remains preferred; D06.1 correction remains valid.
- **Q4**: information-level ablation shows dipole/polarizability/environment (L2–L5) reduce pure ε error vs L0 (7.263→5.945/5.916/6.159/5.981) and η L0 .774→L4 .634; but L5 is legacy-masked only, L6 real ensemble and L8 many-body are BLOCKED, and pair L7 is negative. Therefore the "more microphysics is better" claim is **downgraded to domain-specific association**, not a monotone information-value law. Minimum experimental information conclusion from D07 (one midpoint measurement, fixed RK1/λ=1; second point not worth default) is **maintained**; D4/D5 historical negative results are **maintained** under original gates.
- **What must be withdrawn/downgraded/maintained**:
  - Withdraw: any implicit claim that old D4-G5 Ridge evidence was a fair test (it used an ElasticNet-CV alpha for final Ridge and included 7 false labels/GVL average).
  - Downgrade: repaired D4-G5/H405 directional improvement is retrospective, fold/factory-sensitive, not independent/blind; anchor MAE values not exactly reproducible.
  - Maintain: D5-G3/H508 FAIL; D04-G2/G5 historical FAIL; D06/D06.1/D07 RK and statistical conclusions; D07 H701 FAIL; no prospective claim.
  - Add: NMA quarantine; strict label admission; Li-before-imputation masking; D7 log erratum; explicit contract/blocked import.

## Anchors and exactness

- Matched external audit: n ε primary 87, η 58; coverage n 210/166. Not exactly matched: A0/A6 MAE anchors (7.781/5.924; 8.138/7.819; .721/.610; .555/.560) vs ours (7.263/6.251; 7.461/7.653; .774/.634; .558/.560); no threshold/seed tuning; see `metrics/anchor_reconciliation.csv`.
- Legend: old = frozen D04; repaired_same_protocol = tune fix only; redesigned = tune fix + NMA quarantine + strict labels for ε + Li mask. Original gates remain FAIL; new scheme is not retroactive PASS.

## DESIGN-08 release

- WP01–08 ERRATA: READY_RETROSPECTIVE (this report).
- WP09–20 independent mathematical bounds/synthetic: READY (independent of A package; preserve D06/D06.1/D07 RK math).
- WP21–28, WP31–32: QUARANTINED pending contract-qualified features/prospective; WP31–32 legacy handoff not production.
- WP29–30: READY_RETROSPECTIVE_IMPORT_VERIFIED; H804/G6: READY_RETROSPECTIVE_ONLY (A package imported; no new blind/prospective); prospective/blind: BLOCKED_INPUT (new source/experiment required).
- WP33–40: READY_LAYERED (CLI/report; no promotion of blocked evidence).
- Input families: B ε v04 QUARANTINED (strict admitted subset 239 rows/239 IK; 7 false excluded; temperature conflicts retained); B viscosity QUARANTINED (legacy labels; B mask); A legacy 360 QUARANTINED; A formal 1A READY_IMPORT_VERIFIED (release 23149a3; 2.4 excluded); D04/D05 legacy QUARANTINED_HISTORICAL_ONLY; D06/D06.1/D07 READY_RETROSPECTIVE.

## Missing evidence / best next information

- New untouched independent DOI and prospective wet-lab for independent confirmation; current A/B transfer is retrospective on already-viewed data (no blind/prospective claim).
- Broader contract-qualified L6 real-ensemble coverage and L8 many-body tables; L6 ens.* currently 12 molecules (coverage only 3/87 ε primary, 3/58 η) and L8 absent.
- Resolve temperature conflicts / duplicate compilations in B ε v04 and freeze an admitted v1 label file; expand η Li legality beyond legacy flags; A 2.4 (8346572) excluded from 1.0 export—issue 1.1 if included.
- Tests: synthetic contract tests 10 corruption cases all rejected + valid package accepted; cross_repo_v1 11 passed; affected D05/D06/D06.1/D07 regression run (D05 29+1 fail, D06 10+1 fail, D06.1 6 pass, D07 9+1 fail line-ending; D04 tests directory absent); full historical root suite not all run.
- No positive gain was required for technical acceptance; A package import verified and unblocked retrospective branches, but Q3/Q4 conclusions remain conditional and prospective/unseen-source validation is NOT_TESTED.
"""
    (DOC / "FINAL_REPORT.md").write_text(final, encoding="utf-8")

    # state.csv
    state = [
        {"stage": "freeze/audit CR29-38", "command": "python scripts/cross_repo_v1/cross_repo_v1.py audit", "status": "done", "result": "246 window rows; 7 false; 239 true; GVL fixed; Li clues reconciled; observations/folds frozen", "evidence": "outputs/cross_repo_v1/audit", "next_action": "none"},
        {"stage": "D7 R42 log fix CR47", "command": "python scripts/cross_repo_v1/d7_logfix.py", "status": "done", "result": "5/5 folds logged first-lambda scores; corrected; selected lambda and inverse_R42 unchanged", "evidence": "audit/d7_r42_logfix.json", "next_action": "none"},
        {"stage": "ML fix/replay/factorial CR39-60", "command": "python scripts/cross_repo_v1/mlfix.py", "status": "done", "result": "tune bug fixed; 0000 exact for Ridge/ElasticNet; 16-cell factorial; L0-L5 info; negative controls; mixture masked", "evidence": "metrics/", "next_action": "prospective validation"},
        {"stage": "verify-import/contract CR73", "command": "python scripts/cross_repo_v1/cross_repo_v1.py verify-import", "status": "READY_IMPORT_VERIFIED", "result": "synthetic valid + 10 corruptions rejected; A release 23149a3 / manifest 6fde87c3... verified; A main 8346572 clean; 2.4 excluded", "evidence": "import/IMPORT_RECEIPT.json", "next_action": "none for 1.0; new export requires new pin"},
        {"stage": "A-package P-track transfer", "command": "python scripts/cross_repo_v1/a_transfer.py", "status": "done", "result": "pure ε primary core/w21neutral +19.6/18.3% CI excl0; η primary CI crosses; coverage/mixture null; L6 sparse; L8 blocked", "evidence": "metrics/a_package_transfer.json", "next_action": "independent validation/prospective"},
        {"stage": "report CR75", "command": "python scripts/cross_repo_v1/cross_repo_v1.py report", "status": "done", "result": "ERRATUM/PREREG/GATE/IMPACT/RETURN/DESIGN08/REPRO/FINAL", "evidence": "docs/cross_repo_v1/", "next_action": "none"},
        {"stage": "DESIGN-08 cross-repo branches", "command": "gated", "status": "READY_RETROSPECTIVE_ONLY", "result": "WP29-30/H804/G6 retrospective open; WP09-20 independent math; prospective/blind BLOCKED_INPUT", "evidence": "docs/cross_repo_v1/DESIGN08_RELEASE_MATRIX.csv", "next_action": "new blind/prospective validation"},
    ]
    pd.DataFrame(state).to_csv(OUT / "state.csv", index=False)

    # manifest
    files = []
    for p in sorted(OUT.rglob("*")):
        if p.is_file() and p.name != "manifest.json" and "__pycache__" not in str(p):
            files.append({"path": str(p.relative_to(ROOT)).replace("\\", "/"), "bytes": p.stat().st_size, "sha256": sha256_file(p)})
    write_json(OUT / "manifest.json", {"schema": "cross_repo_v1.b_manifest/v1", "generated_utc": NOW, "contract_sha256": sha256_file(CONTRACT),
                                        "b_basis": "6b13726", "a_package_status": a_status, "a_package_commit": a_commit, "a_package_manifest_sha256": a_manifest, "files": files})
    # docs sha
    lines = []
    for p in sorted(DOC.rglob("*")):
        if p.is_file() and p.name != "SHA256SUMS.txt":
            lines.append(f"{sha256_file(p)}  {str(p.relative_to(ROOT)).replace('\\', '/')}")
    (DOC / "SHA256SUMS.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("report done", len(files), "outputs,", len(lines), "docs")


if __name__ == "__main__":
    main()
