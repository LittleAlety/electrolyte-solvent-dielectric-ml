#!/usr/bin/env python3
"""Build the minimal SYNTHETIC CROSS-REPO 1.0 (A side) package.

The synthetic package is schema-valid and exercises the mandatory rules
(missing/null, constructed zero, invalid-Li masking, tautomer conflict,
non-target salt, electronic-state microstate).  It is NOT a scientific
deliverable and must never substitute for the formal export.

Usage: python -X utf8 scripts/cross_repo_v1/make_synthetic.py --out outputs/cross_repo_v1/synthetic
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common  # noqa: E402
import validate  # noqa: E402

DATE = "2026-12-18"
SYN_SHA = common.sha256_text("CROSS-REPO 1.0 SYNTHETIC package")


def build(out_dir: Path) -> Path:
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    schema = common.load_schema()

    master = [
        {"molecule_id": "MOL-SYN-A", "standard_inchikey": "SYNTHETIC-A", "parent_smiles": "CO", "family": "synthetic", "entity_type": "neutral_single", "identity_status": "resolved"},
        {"molecule_id": "MOL-SYN-B", "standard_inchikey": "SYNTHETIC-B", "parent_smiles": "CCO", "family": "synthetic", "entity_type": "neutral_single", "identity_status": "resolved"},
        {"molecule_id": "MOL-SYN-C", "standard_inchikey": "SYNTHETIC-C", "parent_smiles": "CC(=O)NC", "family": "synthetic", "entity_type": "neutral_single", "identity_status": "tautomer_conflict"},
        {"molecule_id": "MOL-SYN-D", "standard_inchikey": "SYNTHETIC-D", "parent_smiles": "[Na+].[Cl-]", "family": "synthetic", "entity_type": "salt_or_ion_pair", "identity_status": "resolved_salt"},
        {"molecule_id": "MOL-SYN-E", "standard_inchikey": "SYNTHETIC-E", "parent_smiles": "CCC", "family": "synthetic", "entity_type": "neutral_single", "identity_status": "resolved"},
    ]
    micro = [
        {"microstate_id": "MS-SYN-A", "molecule_id": "MOL-SYN-A", "explicit_smiles": "CO", "tautomer_id": "T0", "formal_charge": 0, "multiplicity": 1, "stereo_status": "unspecified", "identity_status": "resolved"},
        {"microstate_id": "MS-SYN-B", "molecule_id": "MOL-SYN-B", "explicit_smiles": "CCO", "tautomer_id": "T0", "formal_charge": 0, "multiplicity": 1, "stereo_status": "unspecified", "identity_status": "resolved"},
        {"microstate_id": "MS-SYN-C-01", "molecule_id": "MOL-SYN-C", "explicit_smiles": "CC(=O)NC", "tautomer_id": "T0", "formal_charge": 0, "multiplicity": 1, "stereo_status": "unspecified", "identity_status": "tautomer_conflict_unresolved"},
        {"microstate_id": "MS-SYN-C-02", "molecule_id": "MOL-SYN-C", "explicit_smiles": "CC(O)=NC", "tautomer_id": "T1", "formal_charge": 0, "multiplicity": 1, "stereo_status": "unspecified", "identity_status": "tautomer_conflict_unresolved"},
        {"microstate_id": "MS-SYN-D", "molecule_id": "MOL-SYN-D", "explicit_smiles": "[Na+].[Cl-]", "tautomer_id": "T0", "formal_charge": 0, "multiplicity": 1, "stereo_status": "unspecified", "identity_status": "resolved"},
        {"microstate_id": "MS-SYN-E", "molecule_id": "MOL-SYN-E", "explicit_smiles": "CCC", "tautomer_id": "T0", "formal_charge": 0, "multiplicity": 1, "stereo_status": "unspecified", "identity_status": "resolved"},
    ]
    source = []
    msmap = {"MOL-SYN-A": "MS-SYN-A", "MOL-SYN-B": "MS-SYN-B",
             "MOL-SYN-C": "MS-SYN-C-01", "MOL-SYN-D": "MS-SYN-D", "MOL-SYN-E": "MS-SYN-E"}
    for i, mid in enumerate(("MOL-SYN-A", "MOL-SYN-B", "MOL-SYN-C", "MOL-SYN-D", "MOL-SYN-E")):
        ms = msmap[mid]
        source.append({
            "source_dataset": "SYNTHETIC_DATASET", "source_record_id": f"SYN-{i+1}",
            "molecule_id": mid, "microstate_id": ms, "match_rule": "synthetic",
            "review_status": "synthetic", "source_sha256": SYN_SHA,
        })
    cat = [
        {"feature_id": "syn.dipole_D", "definition": "synthetic dipole", "unit": "D", "scope": "molecule", "requires_li": False, "requires_ensemble": False, "allowed_domain": "SYNTHETIC only", "depends_on": "[]", "available_before_decision": True, "uses_target": False},
        {"feature_id": "syn.gap_ev", "definition": "synthetic gap", "unit": "eV", "scope": "molecule", "requires_li": False, "requires_ensemble": False, "allowed_domain": "SYNTHETIC only", "depends_on": "[]", "available_before_decision": True, "uses_target": False},
        {"feature_id": "syn.li_shift_ev", "definition": "synthetic Li shift", "unit": "eV", "scope": "molecule", "requires_li": True, "requires_ensemble": False, "allowed_domain": "SYNTHETIC only", "depends_on": "[]", "available_before_decision": True, "uses_target": False},
        {"feature_id": "syn.ens_g_kcal", "definition": "synthetic ensemble free energy", "unit": "kcal/mol", "scope": "state", "requires_li": False, "requires_ensemble": True, "allowed_domain": "SYNTHETIC only", "depends_on": "[]", "available_before_decision": True, "uses_target": False},
        {"feature_id": "syn.d_ens_ev", "definition": "synthetic constructed-zero ensemble correction", "unit": "eV", "scope": "molecule", "requires_li": False, "requires_ensemble": True, "allowed_domain": "SYNTHETIC only", "depends_on": "[]", "available_before_decision": True, "uses_target": False},
    ]

    # (microstate, feature, value, origin, qc, eligible, missing_reason, observation_value, obs_origin)
    vals = []
    for ms, v in (("MS-SYN-A", {"syn.dipole_D": 1.5, "syn.gap_ev": 8.0, "syn.li_shift_ev": 3.0, "syn.ens_g_kcal": 0.5, "syn.d_ens_ev": 0.1}),
                  ("MS-SYN-B", {"syn.dipole_D": None, "syn.gap_ev": 9.0, "syn.li_shift_ev": 2.5, "syn.ens_g_kcal": 1.0, "syn.d_ens_ev": 0.0}),
                  ("MS-SYN-C-01", {"syn.dipole_D": 2.0, "syn.gap_ev": 7.0, "syn.li_shift_ev": 3.5, "syn.ens_g_kcal": 0.2, "syn.d_ens_ev": 0.05}),
                  ("MS-SYN-C-02", {"syn.dipole_D": 2.1, "syn.gap_ev": 7.1, "syn.li_shift_ev": 3.6, "syn.ens_g_kcal": 0.21, "syn.d_ens_ev": 0.06}),
                  ("MS-SYN-D", {"syn.dipole_D": 9.0, "syn.gap_ev": 10.0, "syn.li_shift_ev": 4.0, "syn.ens_g_kcal": 0.0, "syn.d_ens_ev": 0.0}),
                  ("MS-SYN-E", {"syn.dipole_D": 1.8, "syn.gap_ev": 8.5, "syn.li_shift_ev": None, "syn.ens_g_kcal": 0.3, "syn.d_ens_ev": 0.05})):
        for fid in ("syn.dipole_D", "syn.gap_ev", "syn.li_shift_ev", "syn.ens_g_kcal", "syn.d_ens_ev"):
            vals.append((ms, fid, v[fid]))

    obs_rows = []
    fv_rows = []
    oid = 0
    fidn = 0
    for i, (ms, fid, raw) in enumerate(vals, start=1):
        mol = next(m["molecule_id"] for m in micro if m["microstate_id"] == ms)
        unit = next(c["unit"] for c in cat if c["feature_id"] == fid)
        is_c = ms.startswith("MS-SYN-C")
        is_d = ms == "MS-SYN-D"
        is_e = ms == "MS-SYN-E"
        constructed = (ms == "MS-SYN-B" and fid == "syn.d_ens_ev")
        missing = raw is None
        # default rules
        if constructed:
            fv_val, qc, elig, reason, obs_val, obs_origin = None, "QC-B", False, "constructed_ensemble_zero_not_measured", 0.0, "constructed"
        elif is_c:
            fv_val, qc, elig, reason, obs_val, obs_origin = None, "QC-B", False, "tautomer_conflict_unresolved", raw, "computed"
        elif is_d:
            fv_val, qc, elig, reason, obs_val, obs_origin = raw, "QC-C", False, "", raw, "computed"
        elif is_e and fid == "syn.li_shift_ev":
            fv_val, qc, elig, reason, obs_val, obs_origin = None, "QC-D", False, "illegal_li_state", None, "missing"
        elif missing:
            fv_val, qc, elig, reason, obs_val, obs_origin = None, "QC-D", False, "missing_value", None, "missing"
        else:
            fv_val, qc, elig, reason, obs_val, obs_origin = raw, "QC-A", True, "", raw, "computed"
        oid += 1
        obs_id = f"SYN-OBS-{oid:04d}"
        obs_rows.append({
            "observation_id": obs_id, "calc_id": "SYN-CALC", "microstate_id": ms,
            "conformer_id": "synthetic", "geometry_sha256": None, "method": "synthetic",
            "basis": "synthetic", "software_version": "synthetic-1", "environment": "synthetic",
            "property": fid, "value": obs_val, "unit": unit, "value_origin": obs_origin,
            "qc_grade": qc, "reason": reason, "source_path": "SYNTHETIC.txt",
            "source_sha256": SYN_SHA,
        })
        fidn += 1
        fv_rows.append({
            "feature_value_id": f"SYN-FV-{fidn:04d}", "molecule_id": mol, "microstate_id": ms,
            "feature_id": fid, "context_id": "SYN-CTX", "value": fv_val, "unit": unit,
            "qc_grade": qc, "eligible": elig, "missing_reason": reason,
            "source_observation_ids": json.dumps([obs_id], ensure_ascii=False),
        })
    conflicts = [
        {"conflict_id": "SYN-CONF-01", "affected_ids": json.dumps(["MOL-SYN-C", "MS-SYN-C-01", "MS-SYN-C-02"]),
         "kind": "tautomer_conflict", "evidence": "synthetic two-SMILES conflict under one key",
         "disposition": "isolated; not eligible", "owner": "synthetic"},
        {"conflict_id": "SYN-CONF-02", "affected_ids": json.dumps(["MOL-SYN-D"]),
         "kind": "salt_or_ion_pair", "evidence": "synthetic salt", "disposition": "negative control only", "owner": "synthetic"},
        {"conflict_id": "SYN-CONF-03", "affected_ids": json.dumps(["MOL-SYN-E"]),
         "kind": "invalid_li_state", "evidence": "synthetic donor-free Li state", "disposition": "Li features null/QC-D", "owner": "synthetic"},
    ]
    qc = [
        {"step_id": "SYN.MOLECULES", "scope": "synthetic molecules", "unit": "molecule", "total": 5, "passed": 5, "excluded": 0, "reason": "none", "note": "synthetic"},
        {"step_id": "SYN.MICROSTATES", "scope": "synthetic microstates", "unit": "state", "total": 6, "passed": 6, "excluded": 0, "reason": "none", "note": "synthetic"},
        {"step_id": "SYN.FEATURE_VALUES", "scope": "synthetic feature values", "unit": "row", "total": len(fv_rows), "passed": sum(1 for r in fv_rows if r["eligible"]), "excluded": sum(1 for r in fv_rows if not r["eligible"]), "reason": "QC-B/C/D/constructed", "note": "synthetic"},
    ]
    common.write_csv(out / "MOLECULE_IDENTITY_MASTER.csv", master, schema["files"]["MOLECULE_IDENTITY_MASTER.csv"]["columns"])
    common.write_csv(out / "MICROSTATES.csv", micro, schema["files"]["MICROSTATES.csv"]["columns"])
    common.write_csv(out / "SOURCE_MAP.csv", source, schema["files"]["SOURCE_MAP.csv"]["columns"])
    common.write_csv(out / "COMPUTATIONAL_OBSERVATIONS.csv", obs_rows, schema["files"]["COMPUTATIONAL_OBSERVATIONS.csv"]["columns"])
    common.write_csv(out / "FEATURE_CATALOG.csv", cat, schema["files"]["FEATURE_CATALOG.csv"]["columns"])
    common.write_csv(out / "FEATURE_VALUES.csv", fv_rows, schema["files"]["FEATURE_VALUES.csv"]["columns"])
    common.write_csv(out / "CONFLICTS.csv", conflicts, schema["files"]["CONFLICTS.csv"]["columns"])
    common.write_csv(out / "QC_COUNTS.csv", qc, schema["files"]["QC_COUNTS.csv"]["columns"])
    (out / "CROSS_REPO_CONTRACT_v1.md").write_bytes(common.CONTRACT_PATH.read_bytes())
    common.write_text(out / "PACKAGE_STATUS.txt", "SYNTHETIC\nMinimal synthetic package for contract tests. NOT a scientific deliverable.\n")
    common.write_text(out / "SYNTHETIC.txt",
                      "SYNTHETIC — CROSS-REPO 1.0 A-side minimal synthetic package.\n"
                      "Values are invented for schema/contract tests only.\n"
                      "Never use for scientific analysis or as the formal A export.\n")
    # manifest
    files = []
    for fname, spec in schema["files"].items():
        p = out / fname
        with p.open(encoding="utf-8", newline="") as fh:
            n = sum(1 for _ in fh) - 1
        files.append({"path": fname, "bytes": p.stat().st_size, "rows": n,
                      "primary_key": spec["primary_key"], "sha256": common.sha256_file(p)})
    manifest = {
        "manifest_schema": "cross_repo_v1.manifest/1.0.0",
        "contract_version": schema["contract_version"],
        "contract_sha256": common.contract_sha(),
        "package_status": "SYNTHETIC",
        "synthetic": True,
        "date": DATE,
        "source_commit": "SYNTHETIC",
        "generation_code_commit": "SYNTHETIC",
        "environment": {"python": sys.version.split()[0]},
        "generation_command": "python -X utf8 scripts/cross_repo_v1/make_synthetic.py --out outputs/cross_repo_v1/synthetic",
        "files": files,
    }
    common.write_text(out / "manifest.json", json.dumps(manifest, ensure_ascii=False, indent=2) + "\n")
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(common.OUT / "synthetic"))
    args = ap.parse_args()
    out = build(Path(args.out))
    ok, issues, warnings, info = validate.validate_package(out)
    print(f"synthetic OK status={info.get('package_status')} validate={'OK' if ok else 'FAILED'} issues={len(issues)}")
    for x in issues:
        print("  ERROR:", x)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
