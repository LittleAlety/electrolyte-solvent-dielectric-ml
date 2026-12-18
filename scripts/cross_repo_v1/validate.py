#!/usr/bin/env python3
"""CROSS-REPO 1.0 (A side) export validator.

Usage:
    python -X utf8 scripts/cross_repo_v1/validate.py <package_dir> [--json]

Checks the contract v1.0.0 rules that apply to the A export: required files and
columns, primary/foreign keys, units, booleans, manifest hashes, synthetic
marker, target/leakage flags, dependency acyclicity, missing/null semantics,
constructed zeros, illegal-Li propagation and tautomer-conflict isolation.
Exit code 0 = valid; 1 = invalid.
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common  # noqa: E402


def _load(p: Path):
    with p.open(encoding="utf-8", newline="") as fh:
        r = csv.reader(fh)
        header = next(r)
        return header, list(csv.DictReader(p.open(encoding="utf-8", newline="")))


def _rows(p: Path):
    with p.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


def _is_null(v) -> bool:
    return v is None or str(v).strip() == ""


def _bool(v):
    s = str(v).strip().lower()
    if s == "true":
        return True
    if s == "false":
        return False
    return None


def validate_package(pkg: Path, schema: dict | None = None):
    pkg = Path(pkg)
    schema = schema or common.load_schema()
    issues: list[str] = []
    warnings: list[str] = []
    info: dict = {}

    def err(msg):
        issues.append(msg)

    # ---- package status / marker -------------------------------------------
    status_file = pkg / "PACKAGE_STATUS.txt"
    if not status_file.exists():
        err("PACKAGE_STATUS.txt missing")
        status = ""
    else:
        status = status_file.read_text(encoding="utf-8").strip().splitlines()[0].strip()
        if status not in ("FORMAL", "SYNTHETIC"):
            err(f"PACKAGE_STATUS.txt must start with FORMAL or SYNTHETIC, got {status!r}")
    info["package_status"] = status
    if status == "SYNTHETIC":
        # synthetic package must carry the explicit marker in its text
        if "SYNTHETIC" not in status_file.read_text(encoding="utf-8"):
            err("synthetic package marker missing")
        for name in ("SYNTHETIC", "SYNTHETIC.txt"):
            pass

    # ---- contract ----------------------------------------------------------
    contract_file = pkg / "CROSS_REPO_CONTRACT_v1.md"
    if not contract_file.exists():
        err("CROSS_REPO_CONTRACT_v1.md missing from package")
    else:
        csha = common.sha256_file(contract_file)
        if csha != schema.get("contract_sha256"):
            err("contract sha256 does not match schema contract_sha256")
        info["contract_sha256"] = csha

    # ---- required files and headers ---------------------------------------
    data = {}
    for fname, spec in schema["files"].items():
        p = pkg / fname
        if not p.exists():
            err(f"required file missing: {fname}")
            continue
        with p.open(encoding="utf-8", newline="") as fh:
            header = next(csv.reader(fh))
        missing_cols = [c for c in spec["columns"] if c not in header]
        if missing_cols:
            err(f"{fname} missing columns: {missing_cols}")
        data[fname] = _rows(p)
        if fname == "MOLECULE_IDENTITY_MASTER.csv":
            if any(c.startswith("target_") for c in header):
                err(f"{fname} contains target_* columns")
        if fname == "FEATURE_VALUES.csv":
            if any(c.startswith("target_") for c in header):
                err(f"{fname} contains target_* columns")

    # ---- primary keys, unique-together ------------------------------------
    for fname, spec in schema["files"].items():
        if fname not in data:
            continue
        pk = spec["primary_key"]
        seen = set()
        for i, r in enumerate(data[fname], start=2):
            key = tuple(r.get(k, "") for k in pk)
            if any(_is_null(x) for x in key):
                err(f"{fname}:{i} null primary key {pk}")
            if key in seen:
                err(f"{fname}:{i} duplicate primary key {key}")
            seen.add(key)
        for cols in spec.get("unique_together", []):
            seen2 = set()
            for i, r in enumerate(data[fname], start=2):
                k2 = tuple(r.get(c, "") for c in cols)
                if k2 in seen2:
                    err(f"{fname}:{i} duplicate unique key {cols}={k2}")
                seen2.add(k2)

    # ---- index for FK ------------------------------------------------------
    def ids(fname, col):
        return {r.get(col, "") for r in data.get(fname, [])}

    master_ids = ids("MOLECULE_IDENTITY_MASTER.csv", "molecule_id")
    micro_ids = ids("MICROSTATES.csv", "microstate_id")
    feature_ids = ids("FEATURE_CATALOG.csv", "feature_id")
    obs_ids = ids("COMPUTATIONAL_OBSERVATIONS.csv", "observation_id")

    for fk in schema["foreign_keys"]:
        (ft, fc), (tt, tc) = fk["from"], fk["to"]
        if ft not in data or tt not in data:
            continue
        target = ids(tt, tc)
        for i, r in enumerate(data[ft], start=2):
            v = r.get(fc, "")
            if not _is_null(v) and v not in target:
                # nullable microstate links are allowed only when explicitly
                # marked as isolated (review_status / missing_reason); default
                # is strict.
                err(f"{ft}:{i} orphan foreign key {fc}={v} -> {tt}.{tc}")

    # ---- units / qc / booleans --------------------------------------------
    allowed_units = set(schema["allowed_units"])
    qc_allowed = set(schema["qc_grades"])
    origins = set(schema["value_origins"])
    cat = {r["feature_id"]: r for r in data.get("FEATURE_CATALOG.csv", [])}
    for i, r in enumerate(data.get("FEATURE_CATALOG.csv", []), start=2):
        if r.get("unit") not in allowed_units:
            err(f"FEATURE_CATALOG:{i} unit {r.get('unit')!r} not allowed")
        if r.get("uses_target") != "false":
            err(f"FEATURE_CATALOG:{i} uses_target must be false")
        for bcol in ("requires_li", "requires_ensemble", "available_before_decision"):
            if _bool(r.get(bcol)) is None:
                err(f"FEATURE_CATALOG:{i} {bcol} must be true/false")
        for dep in json.loads(r.get("depends_on") or "[]"):
            if dep not in feature_ids:
                err(f"FEATURE_CATALOG:{i} depends_on unknown feature {dep}")

    # dependency acyclicity
    graph = {fid: json.loads(r.get("depends_on") or "[]")
             for fid, r in cat.items()}
    color = {}

    def dfs(u, stack):
        color[u] = 1
        for v in graph.get(u, []):
            if color.get(v) == 1:
                err(f"FEATURE_CATALOG dependency cycle: {' -> '.join(stack + [u, v])}")
                return False
            if color.get(v, 0) == 0:
                if not dfs(v, stack + [u]):
                    return False
        color[u] = 2
        return True

    for fid in graph:
        if color.get(fid, 0) == 0:
            dfs(fid, [])

    # per-feature unit consistency
    fv_units = {}
    for i, r in enumerate(data.get("FEATURE_VALUES.csv", []), start=2):
        fid = r.get("feature_id", "")
        if fid in cat and r.get("unit") != cat[fid].get("unit"):
            err(f"FEATURE_VALUES:{i} unit {r.get('unit')!r} != catalog unit {cat[fid].get('unit')!r} for {fid}")
        if r.get("qc_grade") not in qc_allowed:
            err(f"FEATURE_VALUES:{i} qc_grade {r.get('qc_grade')!r} invalid")
        if r.get("eligible") not in ("true", "false"):
            err(f"FEATURE_VALUES:{i} eligible must be true/false")

    # ---- observations ------------------------------------------------------
    obs = {}
    for i, r in enumerate(data.get("COMPUTATIONAL_OBSERVATIONS.csv", []), start=2):
        oid = r.get("observation_id", "")
        obs[oid] = r
        if r.get("qc_grade") not in qc_allowed:
            err(f"COMPUTATIONAL_OBSERVATIONS:{i} qc_grade invalid")
        if r.get("value_origin") not in origins:
            err(f"COMPUTATIONAL_OBSERVATIONS:{i} value_origin invalid")
        if _is_null(r.get("value")) and r.get("value_origin") != "missing":
            err(f"COMPUTATIONAL_OBSERVATIONS:{i} null value must have value_origin=missing")
        if (not _is_null(r.get("value"))) and r.get("value_origin") == "missing":
            err(f"COMPUTATIONAL_OBSERVATIONS:{i} missing value_origin with non-null value")
        if r.get("unit") not in allowed_units:
            err(f"COMPUTATIONAL_OBSERVATIONS:{i} unit invalid")
        sh = r.get("source_sha256", "")
        if r.get("source_path", "").startswith(("A/", "B/")) and not (len(sh) == 64 and all(c in "0123456789abcdef" for c in sh)):
            warnings.append(f"COMPUTATIONAL_OBSERVATIONS:{i} source_sha256 not a 64-hex hash")

    # ---- feature values semantics -----------------------------------------
    constructed_obs = {oid for oid, r in obs.items() if r.get("value_origin") == "constructed"}
    # transitive requires_li
    req_li = {fid: (_bool(cat[fid].get("requires_li")) is True) for fid in cat}

    def is_li(fid, seen=None):
        seen = seen or set()
        if fid in seen:
            return False
        seen.add(fid)
        if req_li.get(fid):
            return True
        return any(is_li(d, seen) for d in graph.get(fid, []))

    li_features = {fid for fid in cat if is_li(fid)}

    # invalid-Li conflicts
    invalid_li = set()
    for r in data.get("CONFLICTS.csv", []):
        if r.get("kind") == "invalid_li_state":
            try:
                ids_ = json.loads(r.get("affected_ids") or "[]")
            except Exception:
                ids_ = [x.strip() for x in (r.get("affected_ids") or "").split(";") if x.strip()]
            invalid_li.update(ids_)
    conf_micro = {r["microstate_id"] for r in data.get("MICROSTATES.csv", [])
                  if "tautomer_conflict" in r.get("identity_status", "") or "unresolved" in r.get("identity_status", "")}
    for i, r in enumerate(data.get("FEATURE_VALUES.csv", []), start=2):
        fid = r.get("feature_id", "")
        mol = r.get("molecule_id", "")
        ms = r.get("microstate_id", "")
        elig = _bool(r.get("eligible"))
        val = r.get("value", "")
        gc = r.get("qc_grade", "")
        try:
            reasons = json.loads(r.get("source_observation_ids") or "[]")
        except Exception:
            reasons = [x.strip() for x in (r.get("source_observation_ids") or "").strip("[]").split(",") if x.strip()]
        # eligible must be QC-A and non-null
        if elig and gc != "QC-A":
            err(f"FEATURE_VALUES:{i} eligible=true requires qc_grade=QC-A (got {gc})")
        if elig and _is_null(val):
            err(f"FEATURE_VALUES:{i} eligible=true with null value")
        if _is_null(val) and not r.get("missing_reason"):
            err(f"FEATURE_VALUES:{i} null value without missing_reason")
        if gc == "QC-D" and (not _is_null(val) or elig):
            err(f"FEATURE_VALUES:{i} QC-D must have null value and eligible=false")
        if (not _is_null(val)) and r.get("missing_reason"):
            err(f"FEATURE_VALUES:{i} non-null value with missing_reason")
        # source observations must exist and origin rules
        for oid in reasons:
            if oid not in obs:
                err(f"FEATURE_VALUES:{i} orphan source_observation {oid}")
                continue
            o = obs[oid]
            if o.get("value_origin") in ("missing",) or o.get("qc_grade") == "QC-D":
                if elig or not _is_null(val):
                    err(f"FEATURE_VALUES:{i} imputed/missing source observation {oid} cannot yield an eligible or non-null feature")
            if (not _is_null(val)) and (not _is_null(o.get("value"))) and str(o.get("value")) != str(val):
                err(f"FEATURE_VALUES:{i} value {val!r} differs from source observation {oid} value {o.get('value')!r}")
            if (not _is_null(val)) and r.get("unit") != o.get("unit"):
                err(f"FEATURE_VALUES:{i} unit differs from source observation {oid}")
        if any(oid in constructed_obs for oid in reasons):
            if elig:
                err(f"FEATURE_VALUES:{i} constructed observation must not be eligible")
            if not _is_null(val):
                err(f"FEATURE_VALUES:{i} constructed observation must not be a measured feature value (value must be null)")
        # illegal Li propagation
        if mol in invalid_li and (fid in li_features or _bool(cat.get(fid, {}).get("requires_li"))):
            if elig:
                err(f"FEATURE_VALUES:{i} illegal Li molecule {mol} has eligible=true Li feature {fid}")
            if not _is_null(val):
                err(f"FEATURE_VALUES:{i} illegal Li molecule {mol} has non-null Li feature {fid}")
        # tautomer/unresolved microstate isolation
        if ms in conf_micro and elig:
            err(f"FEATURE_VALUES:{i} conflict/unresolved microstate {ms} has eligible=true feature {fid}")

    # ---- same-key isomer ---------------------------------------------------
    master = {r["molecule_id"]: r for r in data.get("MOLECULE_IDENTITY_MASTER.csv", [])}
    ik_seen = {}
    for mid, r in master.items():
        ik = r.get("standard_inchikey", "")
        if ik in ik_seen:
            err(f"MOLECULE_IDENTITY_MASTER duplicate standard_inchikey {ik}: {ik_seen[ik]} and {mid}")
        ik_seen[ik] = mid
    per_mol = {}
    for r in data.get("MICROSTATES.csv", []):
        per_mol.setdefault(r["molecule_id"], []).append(r)
    for mid, mss in per_mol.items():
        smiles = {m.get("explicit_smiles", "") for m in mss if m.get("explicit_smiles", "")}
        if len(smiles) > 1:
            statuses = [m.get("identity_status", "") for m in mss]
            # allowed: (a) an explicit identity/tautomer conflict (features are
            # isolated), or (b) electronic/coordination-state microstates added
            # on top of exactly one resolved parent microstate.
            conflict_ok = any(("conflict" in s or "unresolved" in s) for s in statuses) or \
                "conflict" in master.get(mid, {}).get("identity_status", "")
            elec_ok = statuses.count("resolved") <= 1 and all(
                s in ("resolved", "resolved_electronic_state") for s in statuses)
            if not (conflict_ok or elec_ok):
                err(f"same parent {mid} has multiple SMILES microstates without conflict/electronic-state status")

    # ---- manifest ----------------------------------------------------------
    mpath = pkg / "manifest.json"
    if not mpath.exists():
        err("manifest.json missing")
    else:
        man = json.loads(mpath.read_text(encoding="utf-8"))
        info["manifest"] = man.get("manifest_schema")
        if man.get("contract_sha256") != schema.get("contract_sha256"):
            err("manifest contract_sha256 mismatch")
        if man.get("package_status") != status:
            err(f"manifest package_status {man.get('package_status')!r} != PACKAGE_STATUS {status!r}")
        listed = {}
        for f in man.get("files", []):
            listed[f.get("path")] = f
        for fname in schema["files"]:
            if fname not in listed:
                err(f"manifest missing file entry: {fname}")
                continue
            f = listed[fname]
            p = pkg / fname
            if not p.exists():
                continue
            if f.get("sha256") != common.sha256_file(p):
                err(f"manifest sha256 mismatch for {fname}")
            if int(f.get("bytes") or -1) != p.stat().st_size:
                err(f"manifest bytes mismatch for {fname}")
        for fname in listed:
            if not (pkg / fname).exists():
                err(f"manifest lists missing file {fname}")

    # ---- optional fold manifest (synthetic test of fold overlap) ----------
    fpath = pkg / "FOLD_MANIFEST.csv"
    if fpath.exists():
        rows = _rows(fpath)
        # inner fold key must include its outer fold; group cannot cross outer folds
        folds = set()
        outer_of_inner = {}
        for i, r in enumerate(rows, start=2):
            of, inf = r.get("outer_fold", ""), r.get("inner_fold", "")
            if _is_null(of) or _is_null(inf):
                err(f"FOLD_MANIFEST:{i} null fold id")
                continue
            if inf in outer_of_inner and outer_of_inner[inf] != of:
                err(f"FOLD_MANIFEST:{i} inner_fold {inf} appears under different outer folds")
            outer_of_inner[inf] = of
            folds.add((of, inf))
        # a group must not appear in more than one outer fold
        grp = {}
        for i, r in enumerate(rows, start=2):
            g = r.get("group_id", "")
            if g in grp and grp[g] != r.get("outer_fold"):
                err(f"FOLD_MANIFEST:{i} group {g} crosses outer folds")
            grp[g] = r.get("outer_fold")

    # ---- QC counts ---------------------------------------------------------
    if "QC_COUNTS.csv" in data and not data["QC_COUNTS.csv"]:
        err("QC_COUNTS.csv is empty")

    info["issues"] = issues
    info["warnings"] = warnings
    return (len(issues) == 0), issues, warnings, info


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("package_dir")
    ap.add_argument("--json", action="store_true")
    args = ap.parse_args()
    ok, issues, warnings, info = validate_package(Path(args.package_dir))
    if args.json:
        print(json.dumps({"ok": ok, "issues": issues, "warnings": warnings,
                          "package_status": info.get("package_status")}, ensure_ascii=False, indent=2))
    else:
        print(f"VALIDATE {'OK' if ok else 'FAILED'} status={info.get('package_status')} "
              f"issues={len(issues)} warnings={len(warnings)}")
        for x in issues:
            print("  ERROR:", x)
        for x in warnings:
            print("  WARN:", x)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
