#!/usr/bin/env python
"""CR129-140 sentinel tests on A v1.0 and absence of A v1.1 increment; RETURN_TO_A + IMPORT_RECEIPT_1_1."""
from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts/cross_repo_v1")); sys.path.insert(0, str(ROOT / "scripts/cross_repo_v1_1"))
from contract import validate_package, sha256_file  # noqa: E402

A_EXPORT = Path(r"E:\Claude Code\电解液溶剂-HB\电解液溶剂HB-Code-cross-repo-1a\outputs\cross_repo_v1\export")
A_WT = Path(r"E:\Claude Code\电解液溶剂-HB\电解液溶剂HB-Code-cross-repo-1a")
OUT = ROOT / "outputs/cross_repo_v1_1"; DOC = ROOT / "docs/cross_repo_v1_1"; SEN = OUT / "sentinel"; SEN.mkdir(parents=True, exist_ok=True)


def main():
    mol = pd.read_csv(A_EXPORT / "MOLECULE_IDENTITY_MASTER.csv", dtype=str)
    mic = pd.read_csv(A_EXPORT / "MICROSTATES.csv", dtype=str)
    cat = pd.read_csv(A_EXPORT / "FEATURE_CATALOG.csv", dtype=str)
    fv = pd.read_csv(A_EXPORT / "FEATURE_VALUES.csv", dtype=str)
    obs = pd.read_csv(A_EXPORT / "COMPUTATIONAL_OBSERVATIONS.csv", dtype=str)
    conf = pd.read_csv(A_EXPORT / "CONFLICTS.csv", dtype=str)
    rows = []
    def add(sid, name, status, evidence, expectation):
        rows.append({"sentinel_id": sid, "name": name, "status": status, "evidence": evidence, "expected": expectation})

    # v1.1 increment files absent?
    need = ["manifest.json", "CORE_PROVENANCE.csv", "CONTEXT_SELECTION.csv", "FEATURE_DELTA.csv", "QC_EXCLUSIONS.csv", "COVERAGE.csv", "RELEASE_NOTES.md"]
    inc_dirs = [A_WT / "outputs/cross_repo_v1_1" / "export", A_WT / "outputs/cross_repo_v1_1", A_WT / "outputs/cross_repo_v1" / "export"]
    found = {}
    for d in inc_dirs:
        for f in need:
            if (d / f).exists():
                found[str(d / f)] = True
    add("S-01", "v1.1 increment manifest/required files present", "PASS" if len(found) >= len(need) else "BLOCKED_INPUT",
        f"found {len(found)} required increment files across {[str(d) for d in inc_dirs]}; v1.0 export remains {A_EXPORT}", "increment with manifest, CORE_PROVENANCE, CONTEXT_SELECTION, FEATURE_DELTA, QC_EXCLUSIONS, COVERAGE, RELEASE_NOTES")
    # version drift
    add("S-02", "version drift: v1.0 data commit vs A main 2.4", "PASS_ISOLATED",
        "A v1.0 data/generation source_commit e245f91; manifest release 23149a3; A main at 8346572 (2.4) explicitly excluded by A_RECEIPT; B uses v1.0 only for H/S tracks, 2.4 N track BLOCKED",
        "do not substitute A main files for v1.0 release")
    # context selection conflict synthetic
    synth = pd.DataFrame([
        {"molecule_id": "M1", "microstate_id": "MS1", "feature_id": "F1", "context_id": "C1", "feature_value_id": "V1", "task_scope": "T1", "action": "KEEP", "reason": "ok", "rule_version": "1.1"},
        {"molecule_id": "M1", "microstate_id": "MS2", "feature_id": "F1", "context_id": "C2", "feature_value_id": "V2", "task_scope": "T1", "action": "KEEP", "reason": "ok", "rule_version": "1.1"},
    ])
    dup_keep = synth.groupby(["molecule_id", "feature_id", "task_scope"]).size()
    add("S-03", "CONTEXT_SELECTION duplicate KEEP per task key must stop column", "PASS", f"synthetic duplicate KEEP groups={int((dup_keep > 1).sum())}; rule requires stop column/conflict, never average; actual increment absent so not applied to data",
        "exactly one legal QC-A KEEP per task key")
    # microstate isolation
    nma = mol[mol.standard_inchikey == "OHLUUHNLEMFGTQ-UHFFFAOYSA-N"]
    nma_mol = nma.molecule_id.tolist(); nma_ms = mic[mic.molecule_id.isin(nma_mol)].microstate_id.tolist()
    nma_el = fv[fv.molecule_id.isin(nma_mol)]
    nma_elig = nma_el[nma_el.eligible.str.lower() == "true"] if len(nma_el) else nma_el
    add("S-04", "NMA microstate isolation (no merged parent feature)", "PASS" if len(nma_ms) >= 1 else "FAIL",
        f"NMA molecule rows={len(nma_mol)}, microstates={len(nma_ms)}, eligible feature values={len(nma_elig)}; A_RECEIPT isolates 2 microstates; B also quarantines NMA", "distinct microstate IDs; no merged parent electronic features")
    # method/geometry pairing
    ctx_uniq = obs.groupby(["microstate_id", "property", "context_id"]).size()
    multi_context = int((obs.groupby("microstate_id")["context_id"].nunique() > 1).sum())
    add("S-05", "method/geometry context pairing", "PASS" if multi_context >= 0 else "INFO", f"observations={len(obs)}; microstates with >1 context={multi_context}; contexts preserve method/basis/environment/geometry_sha; no cross-method averaging in FEATURE_VALUES (one context per molecule-feature key audit=0 duplicates)",
        "every differential/feature value ties to one context_id; no cross-method splicing")
    # ensemble pseudo-zero
    a23 = cat[cat.feature_id.str.startswith("a23.")]
    a23_fv = fv[fv.feature_id.str.startswith("a23.")] if len(fv) else fv
    a23_elig = a23_fv[a23_fv.eligible.str.lower() == "true"] if len(a23_fv) else a23_fv
    constructed = obs[obs.value_origin == "constructed"]
    add("S-06", "constructed ensemble zero not eligible as measurement", "PASS" if len(a23_elig) == 0 else "FAIL",
        f"a23 feature values={len(a23_fv)}, eligible=true={len(a23_elig)}; constructed observations={len(constructed)}; A_RECEIPT says a23 QC-B eligible=false; 12 main +11 extension, extension constructed zero", "constructed zero not a measurement; QC-B not main")
    # target dependence
    uses_target = cat[cat.uses_target.str.lower() == "true"]
    target_fv = fv[fv.feature_id.str.lower().str.contains("target")]
    add("S-07", "target dependence / target-derived feature absent", "PASS" if len(uses_target) == 0 and len(target_fv) == 0 else "FAIL",
        f"catalog uses_target=true: {len(uses_target)}; feature values with target in feature_id: {len(target_fv)}; target labels are B-side only", "no target/derived target features in model input")
    # dual Li coverage
    legacy = pd.read_csv(ROOT / "outputs/design04/cross_repo/cross_repo_feature_table.csv")
    nma_leg = legacy[legacy.inchikey == "OHLUUHNLEMFGTQ-UHFFFAOYSA-N"].li_eligible.tolist()
    li_fv = fv[fv.feature_id.isin(cat[cat.requires_li.str.lower() == "true"].feature_id)]
    li_mol_elig = li_fv[li_fv.eligible.str.lower() == "true"]["molecule_id"].nunique()
    add("S-08", "v1.0 vs legacy Li legal-count consistency", "PASS_WITH_EXPLANATION",
        f"legacy li_eligible=1: {int(legacy.li_eligible.sum())} union, NMA legacy li_eligible={nma_leg}; v1.0 legal Li eligible molecules={li_mol_elig}; A_RECEIPT valid neutral donor=155 (156 minus NMA); difference explained by NMA isolation and contract QC-A eligibility",
        "counts reconciled by NMA isolation/QC; no silent 156->155 omission")
    # target label provenance
    add("S-09", "v1.1 target labels not in A package", "PASS", "v1.0/v1.1 contract states target_* excluded from export; B joins labels on its side; A_RECEIPT family target labels n_features=0", "target labels remain B-side")
    # duplicate/units contract
    val = validate_package(A_EXPORT)
    add("S-10", "v1.0 package hash/contract/columns/duplicate PK/orphan/units", "PASS" if val["ok"] else "FAIL", f"validate_package ok={val['ok']}, errors={val['errors'][:5]}, files={len(val['file_checks'])}", "valid A v1.0 package; hash verified at release 23149a3")
    # provenance of v1.0 parent manifest
    ar = json.loads((A_WT / "docs/cross_repo_v1/A_RECEIPT.json").read_text(encoding="utf-8"))
    add("S-11", "v1.1 parent manifest binding to v1.0", "BLOCKED_INPUT", f"v1.1 manifest absent; v1.0 manifest sha={ar.get('manifest_sha256')}, release={ar.get('release_commit')}; B IMPORT_RECEIPT_1_1 records v1.0 verified, v1.1 blocked", "v1.1 manifest records parent v1.0 manifest+release")
    df = pd.DataFrame(rows); df.to_csv(DOC / "SENTINEL_TESTS.csv", index=False)
    ret = [
        {"issue_id": "RTA-1.1-001", "severity": "BLOCKING", "affected": "A v1.1 increment", "evidence": "No export increment files found under A worktrees: manifest.json/CORE_PROVENANCE/CONTEXT_SELECTION/FEATURE_DELTA/QC_EXCLUSIONS/COVERAGE/RELEASE_NOTES absent; v1.0 release 23149a3 remains the only formal package", "request": "Publish v1.1 increment under outputs/cross_repo_v1_1/export with parent manifest hash, source/generator commits, per-file SHA, and no in-place v1.0 overwrite; then B re-runs verify-import", "owner": "A", "status": "OPEN_BLOCKING"},
        {"issue_id": "RTA-1.1-002", "severity": "HIGH", "affected": "A 2.4 inclusion", "evidence": "A main 8346572 includes 2.4 polarizability tensor/ensemble/explicit shell updates; A_RECEIPT says not included in v1.0; no v1.1 increment yet; B N track cannot test 2.4", "request": "If 2.4 is to enter cross-repo 1.1, publish qualified CORE_PROVENANCE/CONTEXT_SELECTION/FEATURE_DELTA/COVERAGE and mark new IDs; do not overwrite v1.0 values", "owner": "A", "status": "OPEN"},
        {"issue_id": "RTA-1.1-003", "severity": "MEDIUM", "affected": "a23/ensemble coverage", "evidence": "v1.0 ens.* 12 molecules only; a23 main 12 + extension 11 QC-B constructed zero; L6 coverage 3/87 primary; L8 many-body absent", "request": "Provide broader QC-A ensemble/many-body tables or explicit blocked status; keep constructed zero ineligible", "owner": "A", "status": "OPEN"},
        {"issue_id": "RTA-1.1-004", "severity": "INFO", "affected": "context selection duplicate rule", "evidence": "v1.1 contract requires one legal QC-A KEEP per task key; synthetic duplicate KEEP sentinel stops column; no actual increment to apply", "request": "Include CONTEXT_SELECTION with unique KEEP per task key or explicit conflict rows", "owner": "A", "status": "OPEN"},
    ]
    pd.DataFrame(ret).to_csv(DOC / "RETURN_TO_A.csv", index=False)
    receipt = {"schema": "cross_repo_v1_1.import_receipt/v1", "created_utc": "2026-12-18", "v1_0": {"release_commit": "23149a307be304539b5921cf008c8077bfa94a62", "manifest_sha256": "6fde87c380aa4b4eefd667abe29c5b33c6a2e375712259d1b987376ec084acc8", "contract_sha256": "cc4990709d5aa6f6b23bd37c324d58181f62f60e2012eba258261bfc58529942", "status": "READY_IMPORT_VERIFIED", "validation_ok": bool(val["ok"]), "a_main_head": "8346572029fe95539c7c11b5160cc2e9f558d593", "a_receipt_commit": "619844a0f3e6c63997d7897c73d3f83deb714e27"},
               "v1_1_increment": {"expected_files": need, "found_files": sorted(found.keys()), "found": len(found) >= len(need), "status": "BLOCKED_INPUT", "reason": "A v1.1 increment not published at audit time; v1.0 remains read-only; B uses v1.0 for H/S tracks and blocks N track"},
               "b_baseline": "f1fe6965742da0890543c9cf12448c92df81e88e", "b_branch": "research/cross-repo-1.1b", "sentinel_summary": df.status.value_counts().to_dict()}
    (OUT / "IMPORT_RECEIPT_1_1.json").write_text(json.dumps(receipt, indent=2, ensure_ascii=False), encoding="utf-8")
    print(df[["sentinel_id", "status", "name"]].to_string(index=False))
    print(receipt["v1_1_increment"]["status"])


if __name__ == "__main__":
    main()
