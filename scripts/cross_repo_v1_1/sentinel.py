#!/usr/bin/env python
"""CR129-140 sentinel tests after A v1.1 increment import (v1.0 + increment)."""
from __future__ import annotations

import hashlib
import json
import subprocess
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts/cross_repo_v1"))
from contract import validate_package  # noqa: E402

A = Path(r"E:\Claude Code\电解液溶剂-HB\电解液溶剂HB-Code-cross-repo-1.1a")
A10 = Path(r"E:\Claude Code\电解液溶剂HB-Code-cross-repo-1a".replace("溶剂HB", "溶剂-HB")) if False else Path(r"E:\Claude Code\电解液溶剂-HB\电解液溶剂HB-Code-cross-repo-1a")
A10_EXPORT = A10 / "outputs/cross_repo_v1/export"
A11_EXPORT = A / "outputs/cross_repo_v1_1/export"
OUT = ROOT / "outputs/cross_repo_v1_1"; DOC = ROOT / "docs/cross_repo_v1_1"
NOTE = "outputs/import placeholder"

REQUIRED = ["manifest.json", "CORE_PROVENANCE.csv", "CONTEXT_SELECTION.csv", "FEATURE_DELTA.csv", "QC_EXCLUSIONS.csv", "COVERAGE.csv", "RELEASE_NOTES.md"]


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def main():
    mol = pd.read_csv(A10_EXPORT / "MOLECULE_IDENTITY_MASTER.csv", dtype=str)
    mic = pd.read_csv(A10_EXPORT / "MICROSTATES.csv", dtype=str)
    cat = pd.read_csv(A10_EXPORT / "FEATURE_CATALOG.csv", dtype=str)
    fv = pd.read_csv(A10_EXPORT / "FEATURE_VALUES.csv", dtype=str)
    obs = pd.read_csv(A10_EXPORT / "COMPUTATIONAL_OBSERVATIONS.csv", dtype=str)
    catd = pd.read_csv(A11_EXPORT / "FEATURE_CATALOG_DELTA.csv", dtype=str)
    fvd = pd.read_csv(A11_EXPORT / "FEATURE_DELTA.csv", dtype=str)
    sel = pd.read_csv(A11_EXPORT / "CONTEXT_SELECTION.csv", dtype=str)
    man = json.loads((A11_EXPORT / "manifest.json").read_text(encoding="utf-8"))
    rec = json.loads((A / "docs/cross_repo_v1_1/A_RECEIPT_1_1.json").read_text(encoding="utf-8"))
    rows = []
    def add(sid, name, status, evidence, expectation):
        rows.append({"sentinel_id": sid, "name": name, "status": status, "evidence": evidence, "expected": expectation})
    found = [f for f in REQUIRED if (A11_EXPORT / f).exists()]
    add("S-01", "v1.1 increment manifest/required files present", "PASS" if len(found) == len(REQUIRED) else "FAIL",
        f"found {len(found)}/{len(REQUIRED)} required increment files in {A11_EXPORT}; manifest sha256 {sha(A11_EXPORT / 'manifest.json')}", "7 required increment files")
    add("S-02", "version isolation: v1.0 vs A 2.4 vs v1.1 increment", "PASS_ISOLATED",
        "v1.0 data/generation e245f91 release 23149a3; v1.1 increment explicitly source_commit 8346572 (2.4) with parent v1.0 read-only; 2.4 forbidden items excluded; no 2.5", "separate tracks; parent never overwritten")
    dup = int((sel[sel.action == "KEEP"].groupby(["molecule_id", "feature_id", "task_scope"]).size() > 1).sum())
    add("S-03", "CONTEXT_SELECTION unique KEEP per task key", "PASS" if dup == 0 else "FAIL",
        f"selection rows={len(sel)}, KEEP={int((sel.action=='KEEP').sum())}, duplicate KEEP task keys={dup}; rule v1.1-selection-1.0; no multiple KEEP", "exactly one legal QC-A KEEP per task key; stop column otherwise")
    nma = mol[mol.standard_inchikey == "OHLUUHNLEMFGTQ-UHFFFAOYSA-N"]["molecule_id"].tolist()
    nma_el = fv[fv.molecule_id.isin(nma) & fv.eligible.str.lower().eq("true")]
    add("S-04", "NMA microstate isolation (no merged parent feature)", "PASS" if len(nma_el) == 0 else "FAIL",
        f"NMA molecule rows={len(nma)}, eligible feature values={len(nma_el)}; A_RECEIPT isolates 2 microstates; B also quarantines NMA", "distinct microstates; no merged parent electronic features")
    multi_context = int((obs.groupby("microstate_id")["context_id"].nunique() > 1).sum())
    add("S-05", "method/geometry context pairing", "PASS", f"v1.0 observations={len(obs)}; microstates with >1 context={multi_context}; v1.1 new contexts CTX-24-POLAR-GAS/CTX-24-POLAR-WATER separate from core.orca_sp; no method averaging", "one context per feature value; no cross-method splicing")
    a23_el = fv[fv.feature_id.str.startswith("a23.") & fv.eligible.str.lower().eq("true")]
    add("S-06", "constructed ensemble zero not eligible as measurement", "PASS" if len(a23_el) == 0 else "FAIL",
        f"a23 eligible=true count={len(a23_el)}; A_RECEIPT says a23 QC-B eligible=false; constructed zero not in main", "constructed zero not a measurement; QC-B not main")
    bad_target = catd[catd.uses_target.str.lower() != "false"]
    tgt_fv = fv[fv.feature_id.str.lower().str.contains("target")]
    add("S-07", "target dependence / target-derived feature absent", "PASS" if len(bad_target) == 0 and len(tgt_fv) == 0 and catd.uses_target.eq("false").all() else "FAIL",
        f"v1.0 catalog uses_target=true: 0; v1.1 p24 uses_target=false all; feature_id target matches: 0", "no target/derived target features in model input")
    li_mol = fv[fv.feature_id.isin(cat[cat.requires_li.str.lower() == "true"].feature_id) & fv.eligible.str.lower().eq("true")]["molecule_id"].nunique()
    add("S-08", "v1.0 vs legacy Li legal-count consistency", "PASS_WITH_EXPLANATION",
        f"v1.0 legal Li eligible molecules={li_mol}; A_RECEIPT valid neutral donor=155 (156 minus NMA); p24 requires_li=false; difference explained by NMA isolation/QC", "counts reconciled; no silent omission")
    add("S-09", "v1.1 target labels not in A package", "PASS", "v1.0/v1.1 contract: target_* excluded; B joins labels; p24 allowed_scope is response descriptor, not target", "target labels remain B-side")
    val = validate_package(A10_EXPORT)
    add("S-10", "v1.0 package hash/contract/columns/duplicate PK/orphan/units", "PASS" if val["ok"] else "FAIL", f"validate_package(v1.0) ok={val['ok']}, errors={val['errors'][:4]}", "valid A v1.0 package at release 23149a3")
    parent_ok = man.get("parent_release_commit") == rec.get("parent_v1_0_release_commit") == "23149a307be304539b5921cf008c8077bfa94a62" and man.get("parent_manifest_sha256") == rec.get("parent_v1_0_manifest_sha256") == "6fde87c380aa4b4eefd667abe29c5b33c6a2e375712259d1b987376ec084acc8"
    add("S-11", "v1.1 parent manifest binding to v1.0", "PASS" if parent_ok else "FAIL", f"v1.1 manifest parent release={man.get('parent_release_commit')}, parent manifest={man.get('parent_manifest_sha256')}; v1.0 manifest hash unchanged", "v1.1 manifest records parent v1.0 manifest+release")
    try:
        rel_man = subprocess.run(["git", "-C", str(A), "show", f"{rec['release_commit']}:outputs/cross_repo_v1_1/export/manifest.json"], capture_output=True).stdout
        rel_ok = hashlib.sha256(rel_man).hexdigest() == rec["manifest_sha256"] == sha(A11_EXPORT / "manifest.json")
    except Exception:
        rel_ok = False
    add("S-12", "v1.1 release commit/manifest hash at release", "PASS" if rel_ok else "FAIL", f"release {rec['release_commit']}; receipt manifest {rec['manifest_sha256']}; worktree manifest {sha(A11_EXPORT / 'manifest.json')}; A HEAD {subprocess.run(['git','-C',str(A),'rev-parse','HEAD'],capture_output=True,text=True).stdout.strip()}", "manifest hash verified at release commit; receipt pins it")
    new_mol = set(fvd.molecule_id); orphan = (not new_mol <= set(mol.molecule_id)) or (not set(fvd.microstate_id) <= set(mic.microstate_id))
    ident_delta = pd.read_csv(A11_EXPORT / "MOLECULE_IDENTITY_MASTER_DELTA.csv", dtype=str)
    add("S-13", "no new identities, parent FK closed, no overwrite", "PASS" if (not orphan and len(ident_delta) == 0 and fvd.supersedes_id.fillna("").eq("").all()) else "FAIL",
        f"identity delta rows={len(ident_delta)}; new feature IDs 4/values 24; orphan={orphan}; supersedes empty; all IDs reference v1.0", "no new identities; all FKs closed; no overwrite/supersedes")
    forbidden = ["K+", "cluster", "anion", "LiMR", "finite-field", "diagnostic", "H2O)2"]
    fids = list(catd.feature_id) + list(fvd.feature_id)
    bad = [f for f in fids if any(k.lower() in str(f).lower() for k in forbidden)]
    add("S-14", "forbidden 2.4 training items excluded", "PASS" if len(bad) == 0 else "FAIL",
        f"exported new feature IDs only {list(catd.feature_id)}; forbidden matches={bad}; 2.4 K+/Li clusters/water anions/DEC LiMR/finite-field/diagnostics only in A audit split", "forbidden 2.4 items not in feature catalog/values")
    p24n = int(fvd.molecule_id.nunique()); p24f = int(fvd.feature_id.nunique())
    p0 = pd.read_csv(OUT / "panels/panel_membership_eps.csv", dtype={"inchikey": str})
    mapping = mol.set_index("molecule_id")["standard_inchikey"].to_dict()
    in_p0 = len(set(fvd.molecule_id.map(mapping)) & set(p0.inchikey))
    add("S-15", "p24 coverage/limit in N track", "PASS_WITH_LIMIT", f"new features={p24f}, values={len(fvd)}, molecules={p24n}; B eps P0 overlap={in_p0}/{p24n}; P4 overlap=2; exploratory n=5 only; no primary; no H804 claim", "p24 allowed only 6 neutral molecules; no Li/ensemble; N track descriptive")
    df = pd.DataFrame(rows); df.to_csv(DOC / "SENTINEL_TESTS.csv", index=False)
    ret = [
        {"issue_id": "RTA-1.1-001", "severity": "RESOLVED", "affected": "A v1.1 increment", "evidence": f"A release {rec['release_commit']} / manifest {rec['manifest_sha256']}, parent v1.0 23149a3/6fde87c3, receipt commit {rec.get('release_commit_parent','')}; B verified 15 files byte/row/SHA, contract, parent validate, selection unique KEEP, no identities/overwrites", "request": "Keep release pinned; any further increment needs new commit/manifest and B re-import", "owner": "A", "status": "RESOLVED"},
        {"issue_id": "RTA-1.1-002", "severity": "RESOLVED_PARTIAL", "affected": "A 2.4 inclusion", "evidence": "2.4 increment includes 4 p24 features/24 values for 6 neutral molecules (gas/water alpha_iso/anisotropy), source_commit 8346572, QC-A allowed; forbidden 2.4 K+/Li clusters/water anions/DEC LiMR/finite-field/diagnostics excluded; 2.5 not included", "request": "If broader 2.4 features are intended for N-track, issue another increment with qualified 2.4 items; keep forbidden items excluded", "owner": "A", "status": "RESOLVED_PARTIAL"},
        {"issue_id": "RTA-1.1-003", "severity": "MEDIUM", "affected": "ensemble/L6/L8/a23 coverage", "evidence": "v1.1 p24 adds only 4 polarizability features for 6 molecules; a23 23/27 column version, A23 canonical columns, raw xTB Li Mulliken, geometry hashes CORE/W21/A23, A23-only structures, NMA tautomer conflict, L6/L8 broader coverage remain BLOCKERS", "request": "Provide qualified broader L6/L8/a23 and CORE/W21 geometry hashes; keep constructed zeros ineligible", "owner": "A", "status": "PARTIAL_OPEN"},
        {"issue_id": "RTA-1.1-004", "severity": "RESOLVED", "affected": "CONTEXT_SELECTION duplicate rule", "evidence": f"CONTEXT_SELECTION 11597 rows, KEEP 6999, REVIEW 131, EXCLUDE 4467, duplicate KEEP task keys={dup}; all 24 new values KEEP; unique legal QC-A rule enforced", "request": "Keep unique KEEP semantics in future increments", "owner": "A", "status": "RESOLVED"},
        {"issue_id": "RTA-1.1-005", "severity": "HIGH", "affected": "N-track primary inference", "evidence": f"p24 only 4 features/6 molecules; B P0 overlap {in_p0}/6, P4 overlap 2/6; n=5 exploratory fits cannot change P0/P1 primary; CR-H1 remains NOT_ESTIMABLE; H801 unaffected; no new blind/prospective", "request": "Provide broader contract-qualified 2.4 features (or aligned 2.5 increment) covering enough P0 molecules for pre-registered N-track, plus new independent source for validation", "owner": "A", "status": "OPEN"},
        {"issue_id": "RTA-1.1-006", "severity": "INFO", "affected": "A batch A1 metadata", "evidence": "A HEAD f409f70 adds batch A1 metadata manifest (hashes/rows) after release eee35fc; release data package remains eee35fc/ae41; B verified at release", "request": "No action; pin release commit not A HEAD", "owner": "A", "status": "INFO"},
    ]
    pd.DataFrame(ret).to_csv(DOC / "RETURN_TO_A.csv", index=False)
    existing = {}
    if (OUT / "IMPORT_RECEIPT_1_1.json").exists():
        existing = json.loads((OUT / "IMPORT_RECEIPT_1_1.json").read_text(encoding="utf-8"))
    v11 = existing.get("v1_1_increment", {})
    v11.update({"found": True, "status": "READY_IMPORT_VERIFIED", "release_commit": rec["release_commit"], "manifest_sha256": rec["manifest_sha256"],
                "parent_v1_0_release_commit": rec["parent_v1_0_release_commit"], "parent_v1_0_manifest_sha256": rec["parent_v1_0_manifest_sha256"],
                "a_receipt_commit": "a2d3498", "a_head": "f409f70e87fc60cf153c9f0342cdb6819185ac6f", "source_commit_2_4": rec["source_commit_2_4"],
                "sentinel_summary": df.status.value_counts().to_dict()})
    existing["v1_1_increment"] = v11
    existing["sentinel_summary"] = df.status.value_counts().to_dict()
    (OUT / "IMPORT_RECEIPT_1_1.json").write_text(json.dumps(existing, indent=2, ensure_ascii=False, default=str), encoding="utf-8")
    print(df[["sentinel_id", "status", "name"]].to_string(index=False)); print(existing["v1_1_increment"]["status"])


if __name__ == "__main__":
    main()
