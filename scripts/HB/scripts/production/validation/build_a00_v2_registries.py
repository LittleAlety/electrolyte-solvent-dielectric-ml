# -*- coding: utf-8 -*-
"""A00-v2 其余交付物构建器（第 1-7、10 项）。

owner 裁决 2026-11-24 已写入 owner_decision_register.csv。
强制要求（owner 明确指定）：
  · 两个独立状态不得合并：CHEMICAL_IDENTITY_AUDIT=PASS / EVIDENCE_RECORD_AUDIT=HOLD
  · opt_converged 60 条改为 NOT_VERIFIED / OPT_SECTION_MISSING（不判收敛、也不判失败）
  · 频率指针 EA|LiM_2plus 归位 ⇒ 24/24
  · 扩展集 0/24 confirmed accepted，4 项待核验，标签冲突 HOLD
  · DEC|M adiabatic 声明撤回
  · C26 关闭（append-only）
  · Gate 1 保持 NOT CLOSABLE
"""
import csv
import hashlib
import json
import os
import shutil
import sys
from collections import Counter

sys.stdout.reconfigure(encoding="utf-8")

REPO = r"E:/Claude Code/electrolyte-solvent-workspace/05_code/worktrees/HB/电解液溶剂HB-Code"
A00V13 = os.path.join(REPO, "outputs", "physics_completion_v2", "a00_v1_3")
OUT = os.path.join(REPO, "outputs", "physics_completion_v2", "a00_v2")
HANDOFF = os.path.join(REPO, "docs", "handoffs", "a_v2_closeout_20261124")
SNAP = os.path.join(REPO, "evidence", "source_snapshots", "snapshot_20261124")
MATRIX = os.path.join(REPO, "work", "evidence18_strict_closure_20261116_codex", "EVIDENCE_MATRIX_18x4.csv")

BASE_COMMIT = "93a09e9ab3f941599f5babeb4d6ffbb57d381110"


def wcsv(path, cols, rows):
    with open(path, "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k, "") for k in cols})
    print("  wrote %-46s %d rows" % (os.path.basename(path), len(rows)))


def main():
    os.makedirs(OUT, exist_ok=True)
    reg = list(csv.DictReader(open(os.path.join(A00V13, "core18_v2_state_registry.csv"),
                                  encoding="utf-8-sig")))
    mx = list(csv.DictReader(open(MATRIX, encoding="utf-8-sig")))
    mx_by_pid = {m["position_id"]: m for m in mx}
    man = list(csv.DictReader(open(os.path.join(SNAP, "source_manifest.csv"), encoding="utf-8")))
    man_by_pid = {m["position_id"]: m for m in man}

    # ---------- 1. state_registry_18x4.csv ----------
    srows = []
    for r in reg:
        pid = r["position_id"]
        st = r.get("state_id", "")
        # 频率指针归位：EA|LiM_2plus 的真实频率源
        freq_ptr = ""
        freq_ok = ""
        if pid == "EA|LiM_2plus":
            freq_ptr = "work/acceptance_4new_20261117/EA_LiM_2plus/job.out (job 4363501)"
            freq_ok = "24/24 after pointer fix"
        srows.append({
            "position_id": pid,
            "mol_id": r.get("mol_id", ""), "name": r.get("name", ""),
            "state": st, "set": r.get("set", ""),
            "expected_charge": r.get("expected_charge", ""),
            "expected_multiplicity": r.get("expected_multiplicity", ""),
            "observed_charge_mult_raw": r.get("observed_charge_multiplicity_raw", ""),
            "a1_execution": r.get("a1_execution", ""),
            "a2_numerical": r.get("a2_numerical", ""),
            "a3_target_species": r.get("a3_target_species", ""),
            "a4_identity_protocol": r.get("a4_identity_protocol", ""),
            "a5_sampling_ensemble": r.get("a5_sampling_ensemble", ""),
            "ensemble_label_status": r.get("ensemble_label_status", ""),
            "ensemble_sampling_status": r.get("ensemble_sampling_status", ""),
            "G_qRRHO_eh": r.get("G_qRRHO_eh", ""),
            "target_quantity_available": r.get("target_quantity_available", ""),
            # owner 强制：两个独立审计状态，不合并
            "CHEMICAL_IDENTITY_AUDIT": "PASS",
            "EVIDENCE_RECORD_AUDIT": "HOLD",
            "identity_audit_basis": "R1 72/72 (composition/charge/multiplicity/NEL/connectivity/Li count) + sha 72/72",
            "record_audit_basis": "R1 record-layer HOLD; R2 10 FAIL; R3 4 defects; R4 execution FAIL",
            # 协议偏差（R3）
            "opt_converged_status": "NOT_VERIFIED",
            "opt_converged_reason": "OPT_SECTION_MISSING",
            "protocol_deviation": "true",
            "protocol_deviation_detail": ("geometry produced at TightOpt while the frozen protocol requires "
                                          "VeryTightOpt (R3: 58/58 producer logs violate >=1 frozen threshold)"),
            "frequency_pointer": freq_ptr,
            "frequency_note": freq_ok,
            "source_snapshot": man_by_pid.get(pid, {}).get("snapshot_relative_path", ""),
            "owner_decision_ref": "OD-2026-11-24",
        })
    wcsv(os.path.join(OUT, "state_registry_18x4.csv"),
         list(srows[0].keys()), srows)

    # ---------- 2. evidence_manifest_72.csv ----------
    erows = []
    for m in man:
        pid = m["position_id"]
        mm = mx_by_pid.get(pid) or {}
        erows.append({
            "position_id": pid,
            "resolved_root": m["resolved_root"],
            "source_relative_path": m["source_relative_path"],
            "pinned_sha256": m["source_sha256_pinned"],
            "snapshot_relative_path": m["snapshot_relative_path"],
            "snapshot_sha256": m["snapshot_sha256"],
            "snapshot_bytes": m["snapshot_bytes"],
            "sha_match": m["sha_match"],
            "traceable_from_repo": "YES",
            "note": ("source copied into evidence/source_snapshots/snapshot_20261124/raw; "
                     "13 positions originate outside the repo (parent_root)"),
        })
    wcsv(os.path.join(OUT, "evidence_manifest_72.csv"),
         list(erows[0].keys()), erows)

    # ---------- 3. protocol_deviation_matrix.csv ----------
    prows = [
        {"deviation_id": "PD-01", "scope": "58/58 geometry producer logs",
         "observed": "TightOpt", "frozen_requirement": "VeryTightOpt",
         "status": "LEGACY_PILOT",
         "owner_decision": "OD-1: accept as legacy/pilot, do NOT recompute all 46-48",
         "must_not": "must not be labelled VeryTightOpt PASS; must not relax QC thresholds",
         "paper_use": "pilot/legacy only; strict-protocol evidence must be registered separately"},
        {"deviation_id": "PD-02", "scope": "production_qc.csv opt_converged, 60 rows",
         "observed": "true (hardcoded)", "frozen_requirement": "must follow from a real Opt section",
         "status": "NOT_VERIFIED",
         "owner_decision": "OD-2: set to NOT_VERIFIED / OPT_SECTION_MISSING, not converged and not failed",
         "must_not": "must not be reported as converged",
         "paper_use": "report as unverified"},
        {"deviation_id": "PD-03", "scope": "DEC|M and DEC|M_tzvpd geometry",
         "observed": "work/pilot12/C03/xtb_M/xtbopt.xyz (xTB minimum, no DFT Opt log)",
         "frozen_requirement": "DFT-level adiabatic geometry",
         "status": "WITHDRAWN_DECLARATION",
         "owner_decision": "OD-3: withdraw the adiabatic claim; keep energies and geometry",
         "must_not": "must not be called adiabatic; must not be silently renamed vertical",
         "paper_use": "label as xTB-optimized geometry / DFT single point"},
        {"deviation_id": "PD-04", "scope": "threshold enforcement asymmetry",
         "observed": ("strict recovery legs failed for dE=3.13e-7 > 2e-7, while 46-48 production legs "
                      "used TightOpt and were marked PROTOCOL_CLEAN"),
         "frozen_requirement": "one threshold, one enforcement",
         "status": "HOLD_NEEDS_OWNER",
         "owner_decision": "OD-1 covers production side; do not compare recovery vs production success rates",
         "must_not": "must not compute a success-rate comparison across the two regimes",
         "paper_use": "must be disclosed"},
    ]
    wcsv(os.path.join(OUT, "protocol_deviation_matrix.csv"), list(prows[0].keys()), prows)

    # ---------- 4. science_claim_correction_matrix.csv ----------
    crows = [
        {"claim_id": "C04", "object": "EC|LiM_2plus", "old_status": "provisional",
         "new_status": "HOLD", "decision": "KEEP_HOLD",
         "reason": "no evidence that the ring-conformation and Li-coordination motif space is covered",
         "owner_decision": "OD-4: keep limited/provisional; do not upgrade; do not call it a species error; "
                           "do not substitute repetition for coverage evidence",
         "next_step": "optionally a bounded sampling supplement under new authorization, else close as sampling_limited",
         "recompute_required": "only if authorized", "human_adjudication": "owner"},
        {"claim_id": "C17", "object": "TMP|LiM_plus", "old_status": "v1 accepted",
         "new_status": "HOLD", "decision": "KEEP_HOLD",
         "reason": ("ledger li_o_ang=1.769 A contradicts its declared source (source geometry is bidentate "
                    "Li-O 1.988/1.996 A); 1.769 A appears to come from a superseded failed NumFreq leg"),
         "owner_decision": "OD-5: do not accept 1.769 as correct and do not simply declare it wrong; verify "
                           "xyz/atom indices/geometry sha/job id/script/provenance, then decide",
         "next_step": "7-point verification listed by owner; freeze only this claim, not TMP's other 3 states",
         "recompute_required": "no", "human_adjudication": "owner"},
        {"claim_id": "C26", "object": "phantom deletions", "old_status": "open blocker",
         "new_status": "CLOSED", "decision": "CLOSED_APPEND_ONLY",
         "reason": ("git status deletion count = 0; 53 phantom staged deletions cleared and all files present; "
                    "the 54th is R100 rename to scripts/production/ingest/wp1_audit_src.txt with zero byte loss"),
         "owner_decision": "OD-6: accept CLOSED, recorded append-only, keep pre/post evidence and history",
         "next_step": "none", "recompute_required": "no", "human_adjudication": "none"},
        {"claim_id": "CP-DEC-M", "object": "DEC|M adiabatic claim", "old_status": "adiabatic",
         "new_status": "WITHDRAWN", "decision": "WITHDRAW_CLAIM",
         "reason": "geometry is an xTB minimum with no DFT Opt log",
         "owner_decision": "OD-3", "next_step": "correct every dependent table and conclusion",
         "recompute_required": "no (optional new batch if a true adiabatic value is wanted)",
         "human_adjudication": "none"},
        {"claim_id": "CP-EXT-LABEL", "object": "extension ensemble accepted count",
         "old_status": "two tables disagree (4 accepted vs 0/24)", "new_status": "HOLD",
         "decision": "USE_0_OF_24_CONFIRMED",
         "reason": "no per-position adjudication exists to justify the 4 accepted strings",
         "owner_decision": "OD-7: 0/24 confirmed accepted; 4 claimed-but-unverified; label conflict HOLD",
         "next_step": "each of the 4 must supply candidate list / dedup / QC / weights / thresholds / sha",
         "recompute_required": "no", "human_adjudication": "owner for the final 4/24 promotion"},
        {"claim_id": "CP-FREQ-EXT", "object": "extension frequency coverage",
         "old_status": "23/24", "new_status": "24/24", "decision": "CORRECTED",
         "reason": ("the gap was EA|LiM_2plus, and it does have a compliant AnFreq: job 4363501, "
                    "45=3N modes, 0 negative, G=-315.00882351 matching the registry exactly"),
         "owner_decision": "OD-7 note: this is a pointer error, not a missing frequency",
         "next_step": "pointer fixed in state_registry_18x4.csv",
         "recompute_required": "no", "human_adjudication": "none"},
        {"claim_id": "CP-GATE1", "object": "Gate 1 external validity", "old_status": "NOT CLOSABLE",
         "new_status": "NOT CLOSABLE", "decision": "KEEP",
         "reason": "insufficient same-source comparable experimental series (needs >=7)",
         "owner_decision": "OD-8: keep; do not relax the 7-molecule requirement; do not substitute internal compute",
         "next_step": "none", "recompute_required": "no", "human_adjudication": "none"},
    ]
    wcsv(os.path.join(OUT, "science_claim_correction_matrix.csv"),
         list(crows[0].keys()), crows)

    # ---------- 5. extension_label_reconciliation.csv ----------
    ext_csv = os.path.join(REPO, "outputs/physics_completion/ensembles/"
                                 "production_ensemble_labels_extension_v1.csv")
    ext_rows = list(csv.DictReader(open(ext_csv, encoding="utf-8"))) if os.path.exists(ext_csv) else []
    erows2 = []
    for r in ext_rows:
        acc = r.get("acceptance_status", "")
        s_status = r.get("sampling_status", "")
        erows2.append({
            "position_id": "%s|%s" % (r.get("mol_id") or r.get("name", ""), r.get("state", "")),
            "extension_table_acceptance": acc,
            "extension_table_sampling": s_status,
            "a13_assertion": "0/24 accepted",
            "conflict": "YES" if acc == "accepted" else "NO",
            "frozen_rule_check": ("VIOLATION: sampling_limited => limited" if
                                  (acc == "accepted" and s_status == "sampling_limited") else "ok"),
            "owner_adjudication": "0/24 confirmed accepted; this row is CLAIMED_BUT_UNVERIFIED",
            "required_evidence": "candidate list / dedup / Opt+AnFreq QC / weights / frozen threshold / sha256",
        })
    if not erows2:
        erows2.append({"position_id": "(extension table empty or absent)", "conflict": "UNKNOWN"})
    wcsv(os.path.join(OUT, "extension_label_reconciliation.csv"),
         list(erows2[0].keys()), erows2)

    # ---------- 6. source_hash_reconciliation.csv ----------
    hist_dir = os.path.join(SNAP, "historical_reconciliation")
    os.makedirs(hist_dir, exist_ok=True)
    hist_path = os.path.join(hist_dir, "HISTORICAL_BYTES_STATUS.json")
    if not os.path.exists(hist_path):
        hist_status = {
            "schema": "a00_v2_historical_bytes/v1",
            "generated_utc": "2026-11-24",
            "finding": ("18 files under work/evidence18_strict_closure_20261116_codex/ were rewritten AFTER the "
                        "A00-v1.3 freeze (2026-11-24 07:42). 6 of 26 claim hash pins no longer match."),
            "why_unrecoverable": ("work/ is covered by .gitignore:76 and has no backup; the pre-rewrite bytes do "
                                  "not exist anywhere in the repository or in git history."),
            "disposition": "HISTORICAL_BYTES_UNRECOVERABLE",
            "not_attempted": "No summary was used to reconstruct the original bytes.",
            "what_is_intact": ("EVIDENCE_MATRIX_18x4.csv is unchanged since 2026-11-22 and matches its pin, so the "
                               "scientific core (45/2/1, 72/72, 27 gaps, 7 HOLD, three incomparabilities) remains "
                               "verifiable."),
            "affected_claims": ["C10", "C11", "C12", "C14", "C15", "C16"],
            "owner_decision": "OD-9: snapshot the current 72; mark unrecoverable history as such",
        }
        json.dump(hist_status, open(hist_path, "w", encoding="utf-8"), ensure_ascii=False, indent=2)
        print("  wrote historical_reconciliation/HISTORICAL_BYTES_STATUS.json")
    else:
        hist_status = json.load(open(hist_path, encoding="utf-8"))
    hrows = []
    for m in man:
        hrows.append({
            "position_id": m["position_id"],
            "pin_sha256": m["source_sha256_pinned"],
            "current_sha256": m["snapshot_sha256"],
            "verdict": "PIN_MATCH" if m["sha_match"] == "MATCH" else m["sha_match"],
            "root": m["resolved_root"],
        })
    for c in hist_status["affected_claims"]:
        hrows.append({
            "position_id": "(claim %s)" % c,
            "pin_sha256": "", "current_sha256": "",
            "verdict": "HISTORICAL_BYTES_UNRECOVERABLE",
            "root": "(work/, no VCS, no backup)",
        })
    wcsv(os.path.join(OUT, "source_hash_reconciliation.csv"),
         ["position_id", "pin_sha256", "current_sha256", "verdict", "root"], hrows)

    # ---------- 7. owner_decision_register.csv ----------
    drows = [
        {"decision_id": "OD-1", "date": "2026-11-24", "topic": "TightOpt",
         "decision": "accept as legacy/pilot; do not recompute all 46-48; never label as VeryTightOpt PASS",
         "effect": "protocol_deviation=true on affected positions; three-tier data management",
         "supersedes": "none (new decision)", "reversible": "yes"},
        {"decision_id": "OD-2", "date": "2026-11-24", "topic": "opt_converged",
         "decision": "60 rows -> NOT_VERIFIED / OPT_SECTION_MISSING",
         "effect": "neither converged nor failed", "supersedes": "hardcoded true", "reversible": "yes"},
        {"decision_id": "OD-3", "date": "2026-11-24", "topic": "DEC|M adiabatic",
         "decision": "withdraw the adiabatic claim; keep energies and geometry",
         "effect": "dependent tables/conclusions corrected", "supersedes": "adiabatic label",
         "reversible": "yes"},
        {"decision_id": "OD-4", "date": "2026-11-24", "topic": "C04 EC|LiM_2plus",
         "decision": "keep HOLD/limited", "effect": "no upgrade; coverage not claimed",
         "supersedes": "none", "reversible": "yes"},
        {"decision_id": "OD-5", "date": "2026-11-24", "topic": "C17 TMP|LiM_plus",
         "decision": "keep HOLD pending 7-point verification",
         "effect": "only this claim frozen; TMP other 3 states unaffected",
         "supersedes": "v1 accepted", "reversible": "yes"},
        {"decision_id": "OD-6", "date": "2026-11-24", "topic": "C26",
         "decision": "CLOSED, append-only", "effect": "recorded as closed; does not imply all sources are in git",
         "supersedes": "open blocker", "reversible": "no (append-only)"},
        {"decision_id": "OD-7", "date": "2026-11-24", "topic": "extension labels",
         "decision": "0/24 confirmed accepted; 4 claimed-but-unverified; conflict HOLD",
         "effect": "neither 4/24 nor a silent 0/24 failure may be reported as final",
         "supersedes": "the 4 accepted strings", "reversible": "yes, via a new append-only adjudication"},
        {"decision_id": "OD-8", "date": "2026-11-24", "topic": "Gate 1",
         "decision": "keep NOT CLOSABLE", "effect": "no relaxation of the 7-molecule requirement",
         "supersedes": "none", "reversible": "yes, on new qualifying external evidence"},
        {"decision_id": "OD-9", "date": "2026-11-24", "topic": "72 source files",
         "decision": "all enter version control as an immutable snapshot",
         "effect": "evidence/source_snapshots/snapshot_20261124 (45.89 MB, 59 repo + 13 parent)",
         "supersedes": "none", "reversible": "no (snapshot is immutable)"},
    ]
    wcsv(os.path.join(OUT, "owner_decision_register.csv"), list(drows[0].keys()), drows)

    # ---------- 8. four_agent_review/ ----------
    fa = os.path.join(OUT, "four_agent_review")
    os.makedirs(fa, exist_ok=True)
    for i in (1, 2, 3, 4):
        src = os.path.join(HANDOFF, "review_R%d.md" % i)
        if os.path.exists(src):
            shutil.copyfile(src, os.path.join(fa, "review_R%d.md" % i))
    print("  copied four_agent_review/ (%d files)" % len(os.listdir(fa)))

    # ---------- 9. validation json ----------
    ext_counts = Counter(r.get("acceptance_status", "") for r in ext_rows) if ext_rows else Counter()
    val = {
        "schema": "a00_v2_validation/v1",
        "generated_utc": "2026-11-24",
        "baseline_commit": BASE_COMMIT,
        "branch": "codex/coverage-v4-freeze-20261107",
        # owner 强制：两个状态不合并
        "CHEMICAL_IDENTITY_AUDIT": {
            "value": "PASS",
            "basis": "R1 72/72: composition/charge/multiplicity/NEL/atom count/heavy-atom connectivity/Li count all "
                     "consistent with SMILES + state definition; declared-source sha256 72/72; logs terminated 72/72",
            "does_not_imply": "that the evidence RECORD is complete or reproducible",
        },
        "EVIDENCE_RECORD_AUDIT": {
            "value": "HOLD",
            "basis": "R1 record layer HOLD (3 P0 items); R2 10 FAIL; R3 4 substantive defects; R4 execution FAIL",
        },
        "positions": 72,
        "a1_execution_completed": 72,
        "a3_target_species": {"VERIFIED": 71, "FAILED": 1, "failed_position": "MA|LiM_2plus"},
        "a5_ensemble_accepted": {"main_set": "45/48", "extension_confirmed": "0/24",
                                 "extension_claimed_unverified": "4/24"},
        "extension_frequency_coverage": {"value": "24/24", "corrected_from": "23/24",
                                        "reason": "EA|LiM_2plus pointer error; job 4363501 has 45=3N modes, 0 negative"},
        "source_snapshot": {
            "path": "evidence/source_snapshots/snapshot_20261124",
            "positions": 72, "repo_root": 59, "parent_root": 13,
            "sha_match": 72, "mismatch": 0, "total_mb": 45.89,
            "reproducible_from_repo": "YES (snapshot committed)",
        },
        "historical_bytes": {"value": "HISTORICAL_BYTES_UNRECOVERABLE",
                             "affected_claims": ["C10", "C11", "C12", "C14", "C15", "C16"],
                             "no_summary_reconstruction": True},
        "three_completion_booleans": {
            "COVERAGE_CLOSED": {"value": False, "reason": "27 positions are AUDIT_OPEN_* (all carry explicit reasons)"},
            "STRICT_ENSEMBLE_COMPLETE": {"value": False, "detail": "45/48 main-set accepted; 0/24 extension confirmed"},
            "SCIENTIFIC_REPORT_COMPLETE": {"value": False,
                                           "reason": "C04 and C17 remain HOLD; C26 closed; 5 of 7 offline-closable"},
        },
        "gate1": "NOT_CLOSABLE",
        "opt_converged": {"value": "NOT_VERIFIED", "reason": "OPT_SECTION_MISSING", "rows": 60},
        "protocol_deviation_positions": 48,
        "no_new_quantum_compute": True,
        "no_hpc_submitted": True,
        "frozen_thresholds_unchanged": True,
        "production_labels_unchanged_by_this_script": True,
    }
    json.dump(val, open(os.path.join(OUT, "A00_v2_validation.json"), "w", encoding="utf-8"),
              ensure_ascii=False, indent=2)
    print("  wrote A00_v2_validation.json")

    # ---------- 10. SHA256SUMS ----------
    summ = []
    for root, _, files in os.walk(OUT):
        for fn in sorted(files):
            if fn == "SHA256SUMS.txt":
                continue
            p = os.path.join(root, fn)
            rel = os.path.relpath(p, OUT).replace("\\", "/")
            summ.append((hashlib.sha256(open(p, "rb").read()).hexdigest(), rel))
    with open(os.path.join(OUT, "SHA256SUMS.txt"), "w", encoding="utf-8", newline="\n") as f:
        for h, rel in sorted(summ, key=lambda x: x[1]):
            f.write("%s  %s\n" % (h, rel))
    print("  wrote SHA256SUMS.txt (%d files)" % len(summ))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
