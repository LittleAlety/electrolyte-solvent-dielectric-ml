#!/usr/bin/env python
"""CROSS-REPO v1.0.0 contract utilities: strict CSV/boolean, hashes, A-package validation, synthetic package."""
from __future__ import annotations

import csv
import hashlib
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "outputs/cross_repo_v1"
CONTRACT = ROOT / "docs/cross_repo_v1/CROSS_REPO_CONTRACT_v1.md"

REQUIRED_A_FILES = [
    "MOLECULE_IDENTITY_MASTER.csv", "MICROSTATES.csv", "SOURCE_MAP.csv",
    "COMPUTATIONAL_OBSERVATIONS.csv", "FEATURE_CATALOG.csv", "FEATURE_VALUES.csv",
    "CONFLICTS.csv", "QC_COUNTS.csv",
]
REQUIRED_COLS = {
    "MOLECULE_IDENTITY_MASTER.csv": ["molecule_id", "standard_inchikey", "parent_smiles", "family", "entity_type", "identity_status"],
    "MICROSTATES.csv": ["microstate_id", "molecule_id", "explicit_smiles", "tautomer_id", "formal_charge", "multiplicity", "stereo_status", "identity_status"],
    "SOURCE_MAP.csv": ["source_dataset", "source_record_id", "molecule_id", "microstate_id", "match_rule", "review_status", "source_sha256"],
    "COMPUTATIONAL_OBSERVATIONS.csv": ["observation_id", "calc_id", "microstate_id", "conformer_id", "geometry_sha256", "method", "basis", "software_version", "environment", "property", "value", "unit", "value_origin", "qc_grade", "reason", "source_path", "source_sha256"],
    "FEATURE_CATALOG.csv": ["feature_id", "definition", "unit", "scope", "requires_li", "requires_ensemble", "allowed_domain", "depends_on", "available_before_decision", "uses_target"],
    "FEATURE_VALUES.csv": ["feature_value_id", "molecule_id", "microstate_id", "feature_id", "context_id", "value", "unit", "qc_grade", "eligible", "missing_reason", "source_observation_ids"],
    "CONFLICTS.csv": ["conflict_id", "affected_ids", "kind", "evidence", "disposition", "owner"],
    "QC_COUNTS.csv": ["step_id", "scope", "unit", "total", "passed", "excluded", "reason", "note"],
}


def sha256_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def sha256_file(p: Path) -> str:
    return sha256_bytes(Path(p).read_bytes())


def write_json(p: Path, obj):
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(obj, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")


def write_csv_lf(p: Path, rows, columns=None):
    p.parent.mkdir(parents=True, exist_ok=True)
    if columns is None:
        columns = list(rows[0].keys()) if rows else []
    with open(p, "w", encoding="utf-8", newline="\n") as f:
        w = csv.DictWriter(f, fieldnames=columns, lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow(r)


def strict_bool(v, field="", context=""):
    """Contract: only exact true/false accepted; 'False', '', '0', 'yes', None, unknown -> (None, reason)."""
    if isinstance(v, bool):
        return v, ""
    if isinstance(v, (int, float)) and not isinstance(v, bool):
        return None, f"non-bool numeric {v!r} in {field} {context}"
    if isinstance(v, str):
        s = v.strip()
        if s == "true":
            return True, ""
        if s == "false":
            return False, ""
        return None, f"invalid boolean {v!r} in {field} {context}"
    return None, f"missing/non-boolean {v!r} in {field} {context}"


def read_csv_rows(p: Path):
    with open(p, encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def validate_package(pkg: Path):
    """Validate A export package. Returns dict {ok, errors, files, manifest}."""
    pkg = Path(pkg)
    errors = []
    file_checks = {}
    manifest = None
    mp = pkg / "manifest.json"
    if not mp.exists():
        errors.append("manifest.json missing")
    else:
        try:
            manifest = json.loads(mp.read_text(encoding="utf-8"))
        except Exception as e:
            errors.append(f"manifest parse error: {e}")
    for fn in REQUIRED_A_FILES:
        p = pkg / fn
        if not p.exists():
            errors.append(f"required file missing: {fn}")
            file_checks[fn] = {"exists": False}
            continue
        b = p.read_bytes()
        rows = read_csv_rows(p)
        cols = list(rows[0].keys()) if rows else []
        miss = [c for c in REQUIRED_COLS[fn] if c not in cols]
        if miss:
            errors.append(f"{fn}: missing columns {miss}")
        file_checks[fn] = {"exists": True, "sha256": sha256_bytes(b), "bytes": len(b), "rows": len(rows), "cols": cols}
        # manifest file hash check
        if manifest and isinstance(manifest.get("files"), list):
            ent = next((x for x in manifest["files"] if x.get("path", "").endswith(fn)), None)
            if ent is None:
                errors.append(f"{fn}: absent from manifest")
            elif ent.get("sha256") != sha256_bytes(b):
                errors.append(f"{fn}: manifest hash mismatch (tamper)")
    # primary key uniqueness
    pk = {"MOLECULE_IDENTITY_MASTER.csv": ["molecule_id"], "MICROSTATES.csv": ["microstate_id"],
          "SOURCE_MAP.csv": ["source_dataset", "source_record_id"], "COMPUTATIONAL_OBSERVATIONS.csv": ["observation_id"],
          "FEATURE_CATALOG.csv": ["feature_id"], "FEATURE_VALUES.csv": ["feature_value_id"], "CONFLICTS.csv": ["conflict_id"]}
    tables = {}
    for fn, keys in pk.items():
        p = pkg / fn
        if not p.exists():
            continue
        rows = read_csv_rows(p)
        tables[fn] = rows
        seen = set()
        for r in rows:
            k = tuple(r.get(c, "") for c in keys)
            if k in seen:
                errors.append(f"{fn}: duplicate primary key {k}")
            seen.add(k)
    # orphan FKs
    mol_ids = {r["molecule_id"] for r in tables.get("MOLECULE_IDENTITY_MASTER.csv", [])}
    micro_ids = {r["microstate_id"] for r in tables.get("MICROSTATES.csv", [])}
    obs_ids = {r["observation_id"] for r in tables.get("COMPUTATIONAL_OBSERVATIONS.csv", [])}
    feat_ids = {r["feature_id"] for r in tables.get("FEATURE_CATALOG.csv", [])}
    for r in tables.get("MICROSTATES.csv", []):
        if r.get("molecule_id") and r["molecule_id"] not in mol_ids:
            errors.append(f"orphan microstate molecule_id {r['molecule_id']}")
    for r in tables.get("SOURCE_MAP.csv", []):
        if r.get("molecule_id") and r["molecule_id"] not in mol_ids:
            errors.append(f"orphan source_map molecule_id {r['molecule_id']}")
        if r.get("microstate_id") and r["microstate_id"] not in micro_ids:
            errors.append(f"orphan source_map microstate_id {r['microstate_id']}")
    for r in tables.get("COMPUTATIONAL_OBSERVATIONS.csv", []):
        if r.get("microstate_id") and r["microstate_id"] not in micro_ids:
            errors.append(f"orphan observation microstate_id {r['microstate_id']}")
    # feature catalog: no target use, DAG acyclic
    catalog = {r["feature_id"]: r for r in tables.get("FEATURE_CATALOG.csv", [])}
    for r in catalog.values():
        if r.get("uses_target", "") in ("true", "True", "1"):
            errors.append(f"feature {r['feature_id']} uses_target=true")
        rawdep = (r.get("depends_on") or "").strip()
        if rawdep:
            try:
                deps = json.loads(rawdep) if rawdep.startswith("[") else [x.strip() for x in rawdep.replace(";", ",").split(",") if x.strip()]
            except Exception:
                deps = [x.strip() for x in rawdep.replace(";", ",").split(",") if x.strip()]
            for dep in deps:
                if dep not in catalog:
                    errors.append(f"feature {r['feature_id']} depends on missing {dep}")
    # feature values: eligible must be strict bool; missing/failed/constructed cannot be eligible; illegal Li/source propagation
    for r in tables.get("FEATURE_VALUES.csv", []):
        fv = r.get("feature_value_id")
        eb, reason = strict_bool(r.get("eligible"), "eligible", fv)
        if eb is None:
            errors.append(f"feature_value {fv}: {reason}")
            continue
        if r.get("missing_reason") and eb:
            errors.append(f"feature_value {fv}: eligible but missing_reason present")
        feat = catalog.get(r.get("feature_id", ""), {})
        so = r.get("source_observation_ids", "")
        try:
            ids = json.loads(so) if so else []
        except Exception:
            ids = [x.strip() for x in so.replace(";", ",").split(",") if x.strip()]
        if eb:
            if not ids:
                errors.append(f"feature_value {fv}: eligible with no source observations")
            for oid in ids:
                if oid not in obs_ids:
                    errors.append(f"feature_value {fv}: orphan observation_id {oid}")
            # source propagation: eligible feature cannot be sourced from constructed/missing or non-QC-A
            obs_map = {o["observation_id"]: o for o in tables.get("COMPUTATIONAL_OBSERVATIONS.csv", [])}
            for oid in ids:
                o = obs_map.get(oid)
                if o and (o.get("value_origin") in ("constructed", "missing") or o.get("qc_grade") != "QC-A"):
                    errors.append(f"feature_value {fv}: eligible derived from non-QC-A/constructed source {oid}")
            if feat.get("requires_li", "") in ("true", "True", "1"):
                for oid in ids:
                    o = obs_map.get(oid)
                    if o and o.get("value_origin") in ("constructed", "missing"):
                        errors.append(f"feature_value {fv}: illegal-Li derived from constructed/missing {oid}")
                    if o and o.get("qc_grade") != "QC-A":
                        errors.append(f"feature_value {fv}: illegal-Li derived from non-QC-A {oid}")
            # structural missing imputed as zero when feature value is eligible
            if r.get("value", "").strip() == "0" and "imput" in (r.get("missing_reason") or "").lower():
                errors.append(f"feature_value {fv}: fake zero imputation eligible=true")
    # fold manifest (B side if present) and label pollution
    fm = pkg / "FOLD_MANIFEST.csv"
    if fm.exists():
        rows = read_csv_rows(fm)
        seen = {}
        for r in rows:
            tid = r.get("task_id", "")
            g = r.get("group_id", "")
            outer = r.get("outer_fold", "")
            inner = r.get("inner_fold", "")
            if tid in seen:
                errors.append(f"FOLD_MANIFEST duplicate task_id {tid}")
            seen[tid] = (g, outer, inner)
            if inner and ":" not in inner and len(inner) > 0:
                pass
        # group leakage across outer folds
        go = {}
        for r in rows:
            go.setdefault(r.get("group_id", ""), set()).add(r.get("outer_fold", ""))
        for g, s in go.items():
            if len(s) > 1:
                errors.append(f"fold leakage group {g} appears in outer folds {sorted(s)}")
    # unit conflicts
    for r in tables.get("COMPUTATIONAL_OBSERVATIONS.csv", []):
        if r.get("value") not in ("", None) and not r.get("unit"):
            errors.append(f"observation {r.get('observation_id')} value without unit")
    # manifest/contract metadata
    if manifest is not None:
        if not manifest.get("contract_sha256") or manifest.get("contract_sha256") != sha256_file(CONTRACT):
            errors.append("manifest contract_sha256 missing or mismatched")
        if not manifest.get("source_commit") or len(str(manifest.get("source_commit"))) < 7:
            errors.append("manifest source_commit missing")
        for fn in REQUIRED_A_FILES:
            if fn not in (manifest.get("files") or []) and not any(str(x.get("path", "")).endswith(fn) for x in manifest.get("files", [])):
                pass
    return {"ok": len(errors) == 0, "errors": errors, "file_checks": file_checks, "manifest": manifest}


def make_synthetic_package(dest: Path):
    """Build a minimal contract-valid synthetic A package; returns manifest dict."""
    dest = Path(dest); dest.mkdir(parents=True, exist_ok=True)
    contract_sha = sha256_file(CONTRACT)
    # molecule/identity
    mols = [
        {"molecule_id": "M000001", "standard_inchikey": "SYNTHETIC-A", "parent_smiles": "CO", "family": "alcohol", "entity_type": "neutral", "identity_status": "resolved"},
        {"molecule_id": "M000002", "standard_inchikey": "SYNTHETIC-B", "parent_smiles": "CC#N", "family": "nitrile", "entity_type": "neutral", "identity_status": "resolved"},
    ]
    micros = [
        {"microstate_id": "MS000001", "molecule_id": "M000001", "explicit_smiles": "CO", "tautomer_id": "T1", "formal_charge": "0", "multiplicity": "1", "stereo_status": "none", "identity_status": "resolved"},
        {"microstate_id": "MS000002", "molecule_id": "M000002", "explicit_smiles": "CC#N", "tautomer_id": "T1", "formal_charge": "0", "multiplicity": "1", "stereo_status": "none", "identity_status": "resolved"},
    ]
    smap = [
        {"source_dataset": "synthetic_exp", "source_record_id": "R1", "molecule_id": "M000001", "microstate_id": "MS000001", "match_rule": "inchikey_parent", "review_status": "reviewed", "source_sha256": "0" * 64},
        {"source_dataset": "synthetic_exp", "source_record_id": "R2", "molecule_id": "M000002", "microstate_id": "MS000002", "match_rule": "inchikey_parent", "review_status": "reviewed", "source_sha256": "0" * 64},
    ]
    obs = [
        {"observation_id": "O1", "calc_id": "C1", "microstate_id": "MS000001", "conformer_id": "K1", "geometry_sha256": "1" * 64, "method": "GFN2-xTB", "basis": "none", "software_version": "6.7", "environment": "gas", "property": "dipole_D", "value": "1.5", "unit": "D", "value_origin": "computed", "qc_grade": "QC-A", "reason": "", "source_path": "synthetic/x", "source_sha256": "2" * 64},
        {"observation_id": "O2", "calc_id": "C2", "microstate_id": "MS000002", "conformer_id": "K2", "geometry_sha256": "3" * 64, "method": "GFN2-xTB", "basis": "none", "software_version": "6.7", "environment": "gas", "property": "dipole_D", "value": "3.9", "unit": "D", "value_origin": "computed", "qc_grade": "QC-A", "reason": "", "source_path": "synthetic/x", "source_sha256": "4" * 64},
    ]
    cat = [
        {"feature_id": "F_DIPOLE", "definition": "molecular gas-phase dipole", "unit": "D", "scope": "molecule", "requires_li": "false", "requires_ensemble": "false", "allowed_domain": "neutral", "depends_on": "", "available_before_decision": "true", "uses_target": "false"},
        {"feature_id": "F_LI_RESP", "definition": "Li response proxy", "unit": "eV", "scope": "molecule", "requires_li": "true", "requires_ensemble": "false", "allowed_domain": "legal_li", "depends_on": "F_DIPOLE", "available_before_decision": "true", "uses_target": "false"},
    ]
    fv = [
        {"feature_value_id": "FV1", "molecule_id": "M000001", "microstate_id": "MS000001", "feature_id": "F_DIPOLE", "context_id": "gas_gfn2", "value": "1.5", "unit": "D", "qc_grade": "QC-A", "eligible": "true", "missing_reason": "", "source_observation_ids": '["O1"]'},
        {"feature_value_id": "FV2", "molecule_id": "M000002", "microstate_id": "MS000002", "feature_id": "F_LI_RESP", "context_id": "li_gas", "value": "-1.2", "unit": "eV", "qc_grade": "QC-A", "eligible": "true", "missing_reason": "", "source_observation_ids": '["O2"]'},
    ]
    conflicts = [{"conflict_id": "C1", "affected_ids": '["M000001"]', "kind": "tautomer", "evidence": "synthetic", "disposition": "quarantined", "owner": "A"}]
    qc = [{"step_id": "synthetic", "scope": "synthetic", "unit": "molecule", "total": "2", "passed": "2", "excluded": "0", "reason": "", "note": ""}]
    tables = {"MOLECULE_IDENTITY_MASTER.csv": mols, "MICROSTATES.csv": micros, "SOURCE_MAP.csv": smap,
              "COMPUTATIONAL_OBSERVATIONS.csv": obs, "FEATURE_CATALOG.csv": cat,
              "FEATURE_VALUES.csv": fv, "CONFLICTS.csv": conflicts, "QC_COUNTS.csv": qc}
    from contract import write_csv_lf  # type: ignore
    files = []
    for fn, rows in tables.items():
        write_csv_lf(dest / fn, rows, list(rows[0].keys()))
        b = (dest / fn).read_bytes()
        files.append({"path": fn, "bytes": len(b), "rows": len(rows), "sha256": sha256_bytes(b)})
    manifest = {"contract_version": "1.0.0", "contract_sha256": contract_sha, "source_commit": "synthetic-valid-v1",
                "generated_by": "cross_repo_v1.contract.make_synthetic_package", "environment": "python",
                "files": files}
    write_json(dest / "manifest.json", manifest)
    return manifest


if __name__ == "__main__":
    import sys
    if len(sys.argv) >= 2:
        res = validate_package(Path(sys.argv[1]))
        print(json.dumps(res, indent=2)[:2000])
