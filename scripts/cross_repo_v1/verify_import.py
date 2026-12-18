#!/usr/bin/env python
"""CR73: verify-import A package (BLOCKED_INPUT if absent), synthetic contract tests."""
from __future__ import annotations

import json
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts/cross_repo_v1"))
from contract import OUT, CONTRACT, sha256_file, validate_package, make_synthetic_package, write_json, write_csv_lf  # noqa: E402

A_REPO = Path(r"E:\Claude Code\电解液溶剂-HB\电解液溶剂HB-Code")
A_WT_1A = Path(r"E:\Claude Code\电解液溶剂-HB\电解液溶剂HB-Code-cross-repo-1a")
IMP = OUT / "import"; IMP.mkdir(parents=True, exist_ok=True)


def git(args, cwd):
    p = subprocess.run(["git"] + args, cwd=cwd, capture_output=True, text=True)
    return p.stdout.strip() if p.returncode == 0 else ""


def check_a_repo():
    info = {"path": str(A_REPO), "exists": A_REPO.exists(), "head": None, "dirty": None, "branch": None,
            "cross_repo_branch": False, "export_dir": False, "export_files": []}
    if not A_REPO.exists():
        return info
    info["head"] = git(["rev-parse", "HEAD"], A_REPO)
    info["branch"] = git(["rev-parse", "--abbrev-ref", "HEAD"], A_REPO)
    st = git(["status", "--porcelain"], A_REPO)
    info["dirty"] = bool(st.strip())
    info["dirty_files_sample"] = [x for x in st.splitlines()[:12]]
    br = git(["branch", "-a", "--no-color"], A_REPO)
    info["cross_repo_branch"] = bool([x for x in br.splitlines() if "research/cross-repo-1a" in x])
    exp = A_REPO / "outputs/cross_repo_v1/export"
    info["export_dir"] = exp.exists()
    if exp.exists():
        info["export_files"] = sorted(p.name for p in exp.glob("*"))
    return info


def corrupt(base: Path, name: str, mutate):
    dst = IMP / "corrupt" / name
    if dst.exists():
        shutil.rmtree(dst)
    shutil.copytree(base, dst)
    mutate(dst)
    res = validate_package(dst)
    return res


def run_synthetic_tests():
    base = IMP / "synthetic_valid"
    if base.exists():
        shutil.rmtree(base)
    make_synthetic_package(base)
    valid = validate_package(base)
    cases = []

    def add_case(name, expected_substr, mutate):
        res = corrupt(base, name, mutate)
        errs = "; ".join(res["errors"])
        cases.append({"case": name, "expected_error_substring": expected_substr, "rejected": not res["ok"],
                      "found_expected": expected_substr.lower() in errs.lower(), "errors": errs[:600]})

    def dup_pk(d):
        p = d / "MOLECULE_IDENTITY_MASTER.csv"
        lines = p.read_text(encoding="utf-8").splitlines(); p.write_text("\n".join(lines + [lines[1]]) + "\n", encoding="utf-8")

    def orphan(d):
        p = d / "MICROSTATES.csv"; s = p.read_text(encoding="utf-8").replace("MS000002,M000002", "MS000002,M999999", 1); p.write_text(s, encoding="utf-8")

    def unit(d):
        p = d / "COMPUTATIONAL_OBSERVATIONS.csv"; s = p.read_text(encoding="utf-8").replace(",dipole_D,1.5,D,", ",dipole_D,1.5,,", 1); p.write_text(s, encoding="utf-8")

    def tamper(d):
        p = d / "FEATURE_VALUES.csv"; s = p.read_text(encoding="utf-8").replace('"FV1",', '"FV1",', 1)
        s = s.replace(",1.5,D,QC-A", ",1.6,D,QC-A", 1); p.write_text(s, encoding="utf-8")

    def illegal_li(d):
        p = d / "COMPUTATIONAL_OBSERVATIONS.csv"; s = p.read_text(encoding="utf-8")
        # O2 is source of F_LI_RESP; change to QC-C
        s = s.replace("O2,C2,MS000002,K2," + "3" * 64, "O2,C2,MS000002,K2," + "3" * 64)
        # replace last QC-A in O2 line
        lines = s.splitlines()
        for i, ln in enumerate(lines):
            if ln.startswith("O2,"):
                lines[i] = ln.replace("QC-A", "QC-C", 1)
        p.write_text("\n".join(lines) + "\n", encoding="utf-8")

    def imputed(d):
        p = d / "FEATURE_VALUES.csv"; lines = p.read_text(encoding="utf-8").splitlines()
        for i, ln in enumerate(lines):
            if ln.startswith("FV2,"):
                lines[i] = ln.replace(",-1.2,eV,QC-A,true,,", ",0,eV,QC-A,true,imputed zero,", 1)
        p.write_text("\n".join(lines) + "\n", encoding="utf-8")

    def fakebool(d):
        p = d / "FEATURE_VALUES.csv"; lines = p.read_text(encoding="utf-8").splitlines()
        for i, ln in enumerate(lines):
            if ln.startswith("FV1,"):
                lines[i] = ln.replace(",true,", ",False,", 1)
        p.write_text("\n".join(lines) + "\n", encoding="utf-8")

    def fold(d):
        rows = [{"task_id": "T1", "obs_id": "O1", "group_id": "G1", "outer_fold": "0", "inner_fold": "0:0", "split_version": "v"},
                {"task_id": "T2", "obs_id": "O2", "group_id": "G1", "outer_fold": "1", "inner_fold": "1:0", "split_version": "v"}]
        import csv
        with open(d / "FOLD_MANIFEST.csv", "w", encoding="utf-8", newline="\n") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), lineterminator="\n"); w.writeheader(); w.writerows(rows)

    def label(d):
        p = d / "FEATURE_CATALOG.csv"; lines = p.read_text(encoding="utf-8").splitlines()
        for i, ln in enumerate(lines):
            if ln.startswith("F_DIPOLE,"):
                parts = ln.split(","); parts[-1] = "true"; lines[i] = ",".join(parts)
        p.write_text(chr(10).join(lines) + chr(10), encoding="utf-8")

    add_case("duplicate_primary_key", "duplicate primary key", dup_pk)
    add_case("orphan_foreign_key", "orphan microstate", orphan)
    add_case("unit_conflict_missing_unit", "value without unit", unit)
    add_case("hash_tamper", "manifest hash mismatch", tamper)
    add_case("illegal_li_derived", "non-QC-A", illegal_li)
    add_case("structural_missing_imputed_zero", "fake zero", imputed)
    add_case("fake_boolean_False", "invalid boolean", fakebool)
    add_case("fold_leakage", "fold leakage", fold)
    add_case("label_target_feature", "uses_target", label)
    # same-key heterogeneous without duplicate: add two SOURCE_MAP rows same key, different microstate (duplicate PK)
    def same_key(d):
        p = d / "SOURCE_MAP.csv"; lines = p.read_text(encoding="utf-8").splitlines()
        lines.append("synthetic_exp,R1,M000001,MS000002,inchikey_parent,reviewed," + "0" * 64)
        p.write_text("\n".join(lines) + "\n", encoding="utf-8")
    add_case("same_key_heterogeneous", "duplicate primary key", same_key)
    write_csv_lf(IMP / "synthetic_contract_tests.csv", cases)
    write_json(IMP / "synthetic_valid_validation.json", valid)
    return {"valid_ok": valid["ok"], "valid_errors": valid["errors"], "n_cases": len(cases),
            "all_rejected": all(c["rejected"] for c in cases), "all_expected_found": all(c["found_expected"] for c in cases), "cases": cases}


def main():
    a = check_a_repo()
    synthetic = run_synthetic_tests()
    package = None
    if a.get("export_dir"):
        package = validate_package(A_REPO / "outputs/cross_repo_v1/export")
    # A's 1A branch worktree currently holds an UNCOMMITTED formal package; validate advisory only, never final acceptance
    prelim = {"found": False, "worktree": str(A_WT_1A), "status": None, "validation_ok": None, "manifest_sha256": None,
              "head": None, "dirty": None, "package_status_txt": None, "file_rows": {}}
    exp1a = A_WT_1A / "outputs/cross_repo_v1/export"
    if exp1a.exists():
        prelim["found"] = True
        prelim["head"] = git(["rev-parse", "HEAD"], A_WT_1A)
        prelim["dirty"] = bool(git(["status", "--porcelain"], A_WT_1A).strip())
        mp = exp1a / "manifest.json"
        if mp.exists():
            prelim["manifest_sha256"] = sha256_file(mp)
            prelim["status"] = json.loads(mp.read_text(encoding="utf-8")).get("package_status")
        stt = exp1a / "PACKAGE_STATUS.txt"
        if stt.exists():
            prelim["package_status_txt"] = stt.read_text(encoding="utf-8").strip().splitlines()[0] if stt.read_text(encoding="utf-8").strip() else None
        pv = validate_package(exp1a)
        prelim["validation_ok"] = pv["ok"]
        prelim["validation_errors"] = pv["errors"][:20]
        prelim["file_rows"] = {k: v.get("rows") for k, v in pv["file_checks"].items()}
        # committed package is only possible if files are tracked & clean; test git ls-files for manifest
        tracked = git(["ls-files", "outputs/cross_repo_v1/export/manifest.json"], A_WT_1A)
        prelim["manifest_tracked_in_git"] = bool(tracked.strip())
    # committed A 1A package: release commit + manifest hash from A_RECEIPT, verify git commit contains identical manifest/export
    a_receipt = None
    ar_path = A_WT_1A / "docs/cross_repo_v1/A_RECEIPT.json"
    committed = {"found": False}
    if ar_path.exists():
        a_receipt = json.loads(ar_path.read_text(encoding="utf-8"))
        rel = a_receipt.get("release_commit"); msha = a_receipt.get("manifest_sha256")
        committed = {"found": True, "release_commit": rel, "a_receipt_manifest_sha256": msha,
                     "export_path": a_receipt.get("export_path"), "package_status": a_receipt.get("package_status"),
                     "contract_sha256": a_receipt.get("contract_sha256")}
        # verify release commit exists and manifest bytes match at that commit
        rel_manifest = git(["show", f"{rel}:outputs/cross_repo_v1/export/manifest.json"], A_WT_1A)
        if rel_manifest:
            committed["release_commit_manifest_sha256"] = sha256_file.__self__ if False else __import__("hashlib").sha256(rel_manifest.encode("utf-8", errors="surrogateescape")).hexdigest()
        # use git show raw bytes via subprocess bytes to avoid text decoding
        p = subprocess.run(["git", "show", f"{rel}:outputs/cross_repo_v1/export/manifest.json"], cwd=A_WT_1A, capture_output=True)
        committed["release_commit_manifest_sha256_bytes"] = __import__("hashlib").sha256(p.stdout).hexdigest() if p.returncode == 0 else None
        committed["manifest_hash_matches"] = bool(committed.get("release_commit_manifest_sha256_bytes") == msha)
        committed["worktree_clean"] = not bool(git(["status", "--porcelain"], A_WT_1A).strip())
        committed["export_tracked"] = bool(git(["ls-files", "outputs/cross_repo_v1/export/manifest.json"], A_WT_1A).strip())
        committed["contract_matches"] = a_receipt.get("contract_sha256") == sha256_file(CONTRACT)
        # committed package validates from worktree at release files
        if exp1a.exists():
            committed["validation_ok"] = validate_package(exp1a)["ok"]
        committed["locked_ok"] = all([committed["manifest_hash_matches"], committed["export_tracked"], committed["contract_matches"], committed.get("validation_ok", False)])
    import_ok = bool(committed.get("locked_ok")) or bool(package and package.get("ok"))
    receipt = {
        "schema": "cross_repo_v1.import_receipt/v1",
        "contract_version": "1.0.0",
        "contract_sha256": sha256_file(CONTRACT),
        "b_audit_baseline": "6b13726cf9faa270be48edbec02a8454380bd963",
        "b_input_version": "research/cross-repo-1b working tree from 6b13726",
        "a_repo": a,
        "a_package_expected_commit": committed.get("release_commit") or "e245f91cb6e9ba9f8deef6dda48ecfcd68d9a9a5",
        "a_package_found": bool(import_ok),
        "a_package_manifest_sha256": committed.get("a_receipt_manifest_sha256") if committed.get("locked_ok") else None,
        "a_package_validation": package,
        "a_committed_1a_package": committed,
        "a_receipt_path": str(ar_path),
        "a_receipt": a_receipt,
        "a_uncommitted_worktree_package_preliminary": prelim,
        "status": "READY_IMPORT_VERIFIED" if import_ok else "BLOCKED_INPUT",
        "reject_reasons": [] if import_ok else [
            "A 1A package not locked; commit + manifest hash required",
            "A package validation failed or manifest mismatch",
        ],
        "synthetic_contract_tests": {"valid_ok": synthetic["valid_ok"], "n_cases": synthetic["n_cases"],
                                     "all_rejected": synthetic["all_rejected"], "all_expected_found": synthetic["all_expected_found"]},
        "note": "B imports A release commit + manifest SHA256 after B validation; release commit is pinned; synthetic tests are additional contract checks, not a substitute for A's real package.",
    }
    write_json(IMP / "IMPORT_RECEIPT.json", receipt)
    print(json.dumps({"a": a, "prelim": prelim, "synthetic": {k: synthetic[k] for k in ["valid_ok", "n_cases", "all_rejected", "all_expected_found"]}, "status": receipt["status"]}, indent=2))


if __name__ == "__main__":
    main()
