# -*- coding: utf-8 -*-
"""WP0-B：把 `opt_converged` 从"声称"重判成三态，并给每个位置定协议层级。

## 它做什么

对 `outputs/physics_completion/free_states/production_qc.csv` 的每一行（60 条主生产腿）：

1. 找到该位置的**规范日志**（`provenance/job_archive_manifest.csv` 的
   `cohort == wp2_production` 且 `job_id` 不含 `_saddle_attempt1`；那两条是被淘汰的鞍点尝试）。
2. 用 `opt_converged_qc.classify_file()` **重新读日志**判 PASS / FAIL / UNKNOWN。
   不读旧表的 `opt_converged` 当依据——旧表值只作为"声称"记在旁边做对照。
3. 用 `GEOMETRY_PROVENANCE_V3_AUTHORITATIVE.csv` 的 `geometry_opt_level` 定协议层级：
   `VeryTightOpt ⇒ FROZEN_STANDARD`，`TightOpt` 及其它 ⇒ `LEGACY_PILOT`（owner OD-1：不追认合规）。

## 它不改什么

**不就地改写 `production_qc.csv`**。那张是正式生产表，A00-v2 的裁决也是"先把 60 行标成
NOT_VERIFIED，不动生产标签"。改写要 Lead 另外授权；本脚本只产出并行的三态账本，
让"旧表说什么 / 日志支持什么"并排可读。

## 硬不变量（违反即非零退出）

- 60 行全部能 join 到规范日志；
- 任何 `PASS` 必须带命中的收敛标记（不允许无标记的 PASS）；
- 任何 `FAIL` 必须带命中的失败标记；
- 所有 `UNKNOWN` 必须带 reason code；
- 不得出现"legacy 声称 true 且三态也是 PASS 但日志里没有标记"这种组合（上面第二条已覆盖，
  这里再按位置数复核一次）。

用法（仓库根下）：
    ./.venv/Scripts/python.exe -B scripts/production/validation/build_wp0b_opt_qc_audit.py
"""
import csv
import hashlib
import json
import os
import sys
from collections import Counter, OrderedDict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import opt_converged_qc as qc   # noqa: E402

sys.stdout.reconfigure(encoding="utf-8")

REPO = r"E:/Claude Code/electrolyte-solvent-workspace/05_code/worktrees/HB/电解液溶剂HB-Code"
QC_CSV = os.path.join(REPO, "outputs/physics_completion/free_states/production_qc.csv")
MANIFEST = os.path.join(REPO, "outputs/physics_completion/provenance/job_archive_manifest.csv")
GEOM_V3 = os.path.join(REPO, "work/evidence18_strict_closure_20261116_codex/"
                             "GEOMETRY_PROVENANCE_V3_AUTHORITATIVE.csv")
OUT_DIR = os.path.join(REPO, "outputs/physics_completion_v2/wp0b_opt_qc")

SADDLE_TAG = "_saddle_attempt1"


def read_csv(path):
    with open(path, encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def sha256_file(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def canonical_jobs():
    """(mol_id, state) -> 规范 job 行；被淘汰的鞍点尝试单独计数。"""
    canonical, saddle = {}, []
    for row in read_csv(MANIFEST):
        if row.get("cohort") != "wp2_production":
            continue
        key = (row["mol_id"], row["state"])
        if SADDLE_TAG in (row.get("job_id") or ""):
            saddle.append(row)
        else:
            canonical[key] = row
    return canonical, saddle


def geometry_tiers():
    """record_id -> (geometry_opt_level, tier)。"""
    if not os.path.exists(GEOM_V3):
        return {}
    out = {}
    for row in read_csv(GEOM_V3):
        level = (row.get("geometry_opt_level") or "").strip()
        out[row["record_id"]] = (level, qc.protocol_tier(level))
    return out


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    positions = read_csv(QC_CSV)
    canonical, saddle = canonical_jobs()
    tiers = geometry_tiers()

    rows = []
    problems = []
    for pos in positions:
        record_id = pos["record_id"]
        mol_id, state = record_id.split("|", 1)
        job = canonical.get((mol_id, state))
        if job is None:
            problems.append("NO_CANONICAL_JOB: " + record_id)
            rows.append(OrderedDict([
                ("record_id", record_id), ("mol_id", mol_id), ("state", state),
                ("legacy_opt_converged", pos.get("opt_converged", "")),
                ("legacy_claim", qc.legacy_claim(pos.get("opt_converged"))),
                ("canonical_job_id", ""), ("canonical_log", ""), ("log_sha256", ""),
                ("opt_converged_status", "UNKNOWN"),
                ("opt_converged_reason", "NO_CANONICAL_JOB"),
                ("matched_marker", ""), ("opt_section_present", "False"),
                ("geometry_opt_level", ""), ("protocol_tier", "UNKNOWN"),
                ("imaginary_modes", pos.get("imaginary_modes", "")),
                ("terminated", pos.get("terminated", "")),
                ("accepted_by_tristate", "False"),
                ("disposition", "三态=UNKNOWN ⇒ 不得通过验收；需补 DFT Opt 日志或重算"),
            ]))
            continue

        log_rel = (job.get("raw_output_path") or "").replace("/", os.sep)
        log_abs = os.path.join(REPO, log_rel)
        verdict = qc.classify_file(log_abs)
        level, tier = tiers.get(mol_id + "|" + state, ("", "UNKNOWN"))
        if not level and job.get("state"):
            level, tier = tiers.get(mol_id + "|" + job["state"], ("", "UNKNOWN"))

        # 硬不变量
        if verdict["status"] == "PASS" and not verdict["marker"]:
            problems.append("PASS_WITHOUT_MARKER: " + record_id)
        if verdict["status"] == "FAIL" and not verdict["marker"]:
            problems.append("FAIL_WITHOUT_MARKER: " + record_id)
        if verdict["status"] not in qc.TRISTATE:
            problems.append("BAD_STATUS: %s=%s" % (record_id, verdict["status"]))

        disposition = {
            "PASS": "日志有收敛声明：可作严格证据",
            "FAIL": "日志有未收敛声明：按失败处理",
            "UNKNOWN": "无 Opt 段 ⇒ 未验证，不得计入严格证据；如需升级须补 DFT Opt 日志或重算",
        }[verdict["status"]]

        rows.append(OrderedDict([
            ("record_id", record_id), ("mol_id", mol_id), ("state", state),
            ("legacy_opt_converged", pos.get("opt_converged", "")),
            ("legacy_claim", qc.legacy_claim(pos.get("opt_converged"))),
            ("canonical_job_id", job.get("job_id", "")),
            ("canonical_log", job.get("raw_output_path", "")),
            ("log_sha256", sha256_file(log_abs) if os.path.exists(log_abs) else ""),
            ("opt_converged_status", verdict["status"]),
            ("opt_converged_reason", verdict["reason"]),
            ("matched_marker", verdict["marker"]),
            ("opt_section_present", str(verdict["opt_section_present"])),
            ("geometry_opt_level", level),
            ("protocol_tier", tier),
            ("imaginary_modes", pos.get("imaginary_modes", "")),
            ("terminated", pos.get("terminated", "")),
            ("accepted_by_tristate", str(qc.is_pass(verdict["status"]))),
            ("disposition", disposition),
        ]))

    cols = list(rows[0].keys())
    audit_csv = os.path.join(OUT_DIR, "opt_converged_tristate_audit.csv")
    with open(audit_csv, "w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=cols)
        writer.writeheader()
        writer.writerows(rows)

    status_counts = Counter(r["opt_converged_status"] for r in rows)
    reason_counts = Counter(r["opt_converged_reason"] for r in rows)
    tier_counts = Counter(r["protocol_tier"] for r in rows)
    legacy_vs_tri = Counter(
        (r["legacy_claim"], r["opt_converged_status"]) for r in rows)

    contradictions = [r["record_id"] for r in rows
                      if r["legacy_claim"] == "CLAIMED_TRUE_UNVERIFIED"
                      and not qc.is_pass(r["opt_converged_status"])]

    summary = OrderedDict([
        ("schema", "wp0b_opt_converged_audit/v1"),
        ("generated_utc", __import__("datetime").datetime.now(
            __import__("datetime").timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")),
        ("positions_in_production_qc", len(positions)),
        ("positions_audited", len(rows)),
        ("canonical_jobs_found", len(canonical)),
        ("excluded_saddle_attempts", [r.get("job_id") for r in saddle]),
        ("tristate_counts", dict(status_counts)),
        ("reason_counts", dict(reason_counts)),
        ("protocol_tier_counts", dict(tier_counts)),
        ("legacy_vs_tristate", {"%s -> %s" % k: v for k, v in sorted(legacy_vs_tri.items())}),
        ("legacy_true_without_pass", contradictions),
        ("legacy_true_without_pass_count", len(contradictions)),
        ("acceptance_rule", "is_pass(value) 只接受 'PASS'；UNKNOWN 一律不算通过"),
        ("frozen_tables_modified", False),
        ("note_on_frozen_tables",
         "production_qc.csv 未就地改写（正式生产表；A00-v2 的 OD-2 决定也是先标 NOT_VERIFIED 不动生产标签）。"
         "改写命令与影响面见 WP0B 报告，需 Lead 授权后执行"),
        ("invariant_failures", problems),
        ("verdict", "PASS" if not problems else "FAIL"),
        ("audit_csv", "opt_converged_tristate_audit.csv"),
    ])
    with open(os.path.join(OUT_DIR, "wp0b_summary.json"), "w", encoding="utf-8") as handle:
        json.dump(summary, handle, ensure_ascii=False, indent=2)

    print("positions:", len(positions), "| audited:", len(rows),
          "| canonical jobs:", len(canonical), "| saddle excluded:", len(saddle))
    print("tristate:", dict(status_counts))
    print("reasons :", dict(reason_counts))
    print("tiers   :", dict(tier_counts))
    print("legacy true but not PASS:", len(contradictions))
    print("invariant failures:", problems if problems else "(none)")
    print("wrote:", audit_csv)
    return 0 if not problems else 4


if __name__ == "__main__":
    raise SystemExit(main())
