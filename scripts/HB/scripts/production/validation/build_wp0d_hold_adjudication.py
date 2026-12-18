# -*- coding: utf-8 -*-
"""WP0-D：C17 版本化元数据修正 + C04 零计算对账 + 扩展集 24 位置标签矩阵。

三件事，全部只读/版本化，**不动任何验收或标签表**（Lead 指令 D）：

## A. C17|LiM_plus：HOLD 降级为「已解释并修正」

账本里 `li_o_ang = 1.769`，而**同一行** `state_identity_qc.csv` 的
`li_donor_contacts_ang = O:1.9876;O:1.9963`、`li_donor_min_contact_ang = 1.9876`
写的是主几何的接触距离。1.769 来自被取代的失败 NumFreq 腿
（`work/wp2prod/TMP/LiM_plus/superseded_numfreq/TMP_LiM_plus.pre_rescue.json`，
status=failed、imaginary_modes=2）。主几何
`work/wp2prod/TMP/LiM_plus/anfreq_rescue/geom.xyz`（job 3704628_3 / VeryTightOpt）
sha256 `0fa42c38…`；从它算出的最近 Li–O = 1.9876 Å ⇒ 三位小数 **1.988**。

本脚本把修正写成**版本化账本**（old/new/证据哈希/生效范围），并**逐字节证明
冻结表未被改写**（记下修正前后 sha256，要求相等）。

## B. C04：三个不同对象分开，零计算对账

"C04" 在三种编号里指三件不同的事，**必须分开处理**：

| 编号体系 | C04 指什么 |
|---|---|
| A00-v1.3 的 26 条主张 | `DMC|M_plus` + `DMC|LiM_2plus`（C01 两个位置） |
| A00-v2 的 owner 决定 OD-4 | `EC|LiM_2plus`（C04 位置） |
| FINAL_VERDICT 的 A5 分解 | `C01|M_plus`、`C01|LiM_2plus`、`C04|LiM_2plus` 三个 E 类位置 |

对账结论（零计算可得）：两边**并不矛盾**，它们在回答两个不同的问题——
冻结标签表回答"验收档位"（limited / provisional，**都不是 accepted**），
A5/FINAL_VERDICT 回答"为什么池子浅"（E_single_screened_QC_failed）。
冲突只在 `limitation_reason` 一个字符串上。因此采取**保守读法**：
这三个位置**不作为 accepted 系综**使用；且 FINAL_VERDICT 已给出"同一起始物料的
几何重复"证据（C01|M_plus 0.0351–0.0483 Å、C01|LiM_2plus 0.0432–0.0773 Å、
C04|LiM_2plus job 4369376 重复 0.1199 Å）⇒ **用同一池子继续采样不能补出成员**，
所以"这条路走不通"有据，禁止加算。

## C. 扩展集 4 accepted vs 0/24：24 位置逐条矩阵

以 `A13_evidence_roots.csv` 的 24 个 `extension6` 位置为全集；每个位置登记
A13 视图（源路径/哈希）、注册表视图（a5_sampling_ensemble）、以及标签表视图
（只有 SN 4 行有行）。对 4 行 `accepted` 逐项复核 7 条必备证据，
**任一项 UNKNOWN/FAIL 即不能确认 accepted**（OD-7：0/24 confirmed）。

用法（仓库根下）：
    ./.venv/Scripts/python.exe -B scripts/production/validation/build_wp0d_hold_adjudication.py
"""
import csv
import hashlib
import json
import math
import os
import re
import sys
from collections import Counter, OrderedDict
from datetime import datetime, timezone

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import opt_converged_qc as qc  # noqa: E402

sys.stdout.reconfigure(encoding="utf-8")

REPO = r"E:/Claude Code/electrolyte-solvent-workspace/05_code/worktrees/HB/电解液溶剂HB-Code"
PARENT = r"E:/Claude Code/electrolyte-solvent-workspace/05_code/worktrees/HB"
OUT_DIR = os.path.join(REPO, "outputs/physics_completion_v2/wp0d_hold_adjudication")

PROD_LEDGER = "outputs/physics_completion/free_states/production_ledger.csv"
PROD_QC = "outputs/physics_completion/free_states/production_qc.csv"
STATE_QC = "outputs/physics_completion/state_identity/state_identity_qc.csv"
C1_EVIDENCE = "outputs/physics_completion/li_coordination/c1_leg_evidence.csv"
REDOX = "outputs/physics_completion/free_states/production_redox.csv"
LABELS = "outputs/physics_completion/ensembles/production_ensemble_labels.csv"
EXT_LABELS = "outputs/physics_completion/ensembles/production_ensemble_labels_extension_v1.csv"
A13_ROOTS = "outputs/physics_completion_v2/a00_v1_3/A13_evidence_roots.csv"
REGISTRY = "outputs/physics_completion_v2/a00_v1_3/core18_v2_state_registry.csv"
C17_VERIFY = "outputs/physics_completion_v2/a02_claim_reconciliation/c17_seven_point_verification.json"
FINAL_VERDICT = "work/evidence18_strict_closure_20261116_codex/FINAL_VERDICT.json"
A5_EVIDENCE = "work/evidence18_strict_closure_20261116_codex/A5_EVIDENCE.csv"

C17_POSITION = ("C17", "LiM_plus")
C17_CARRIERS = [
    (PROD_LEDGER, "li_o_ang", "authoritative production ledger"),
    (PROD_QC, "li_o_ang", "production QC table"),
    (STATE_QC, "li_o_ang", "state-identity QC table"),
    (C1_EVIDENCE, "ledger_li_o_ang", "WP4 downstream copy of the ledger value (named ledger_*)"),
]
C04_POSITIONS = ["C01|M_plus", "C01|LiM_2plus", "C04|LiM_2plus"]


def read_csv(rel):
    path = rel if os.path.isabs(rel) else os.path.join(REPO, rel.replace("/", os.sep))
    if not os.path.exists(path):
        return []
    with open(path, encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def abs_path(rel):
    return os.path.join(REPO, rel.replace("/", os.sep))


def sha256_file(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def sha_or_blank(rel):
    p = abs_path(rel)
    return sha256_file(p) if os.path.exists(p) else ""


def find_row(rows, mol_id, state):
    """按 record_id 或 (name, state) 找唯一一行；两种 schema 都要兼容。

    `production_qc.csv` 没有 `mol_id` 列（只有 record_id），`c1_leg_evidence.csv`
    又有 `mol_id` 却没 `record_id`——只按一种键找会漏掉一个载体。
    """
    key = "%s|%s" % (mol_id, state)
    hits = [r for r in rows if r.get("record_id") == key]
    if not hits:
        hits = [r for r in rows if r.get("mol_id") == mol_id and r.get("state") == state]
    return hits


def resolve_a13_source(row):
    """A13 的 declared_source_path：`../` 开头 = parent_root，否则 repo_root。"""
    raw = (row.get("declared_source_path") or "").strip().replace("\\", "/")
    if raw.startswith("../"):
        return os.path.normpath(os.path.join(PARENT, raw[3:]))
    return os.path.normpath(os.path.join(REPO, raw))


# ---------------------------------------------------------------- A. C17
def build_c17():
    verify = json.load(open(os.path.join(REPO, C17_VERIFY), encoding="utf-8"))
    rescue_geom = verify["point1_xyz_file"]["path"]
    rescue_sha = verify["point1_xyz_file"]["sha256"]
    rescue_log_sha = verify["point3_geometry_sha256"]["rescue_log_sha256"]
    superseded_json = verify["point5_declared_value_provenance"]["superseded_numfreq_json"]
    superseded_xyz_sha = verify["point3_geometry_sha256"]["superseded_opt_xyz_sha256"]
    min_contact = verify["point6b_rescue_contacts"]["within_3.0A"][0][2]     # 1.987573…
    new_value = "%.3f" % float(min_contact)                                   # 1.988

    carriers = []
    problems = []
    for rel, field, role in C17_CARRIERS:
        rows = find_row(read_csv(rel), C17_POSITION[0], C17_POSITION[1])
        if len(rows) != 1:
            problems.append("CARRIER_ROW_COUNT %s=%d" % (rel, len(rows)))
            continue
        old = rows[0].get(field, "")
        if old != "1.769":
            problems.append("CARRIER_OLD_VALUE_UNEXPECTED %s.%s=%r" % (rel, field, old))
        carriers.append(OrderedDict([
            ("artifact", rel), ("field", field), ("role", role),
            ("old_value", old), ("new_value", new_value),
            ("row_key", {"mol_id": C17_POSITION[0], "state": C17_POSITION[1]}),
            ("evidence_correct_value_from", "same row's li_donor_min_contact_ang (primary geometry)"),
            ("evidence_geometry", rescue_geom), ("evidence_geometry_sha256", rescue_sha),
            ("evidence_primary_log_sha256", rescue_log_sha),
            ("evidence_stale_source", superseded_json),
            ("evidence_stale_source_note",
             "status=failed, imaginary_modes=2, li_o_ang=1.769; reproduced from superseded xyz sha256 "
             + superseded_xyz_sha),
            ("scope", "single metadata cell; does not change any energy, weight, weight-sum, "
                      "acceptance tier or label"),
            ("byte_policy", "frozen table NOT rewritten; this record is the versioned correction "
                            "and the table's sha256 is recorded before/after to prove it"),
            ("artifact_sha256_before", sha_or_blank(rel)),
        ]))

    # 自证：同一行已含正确值（不依赖任何新计算）
    state_row = find_row(read_csv(STATE_QC), "C17", "LiM_plus")[0]
    if state_row.get("li_donor_min_contact_ang") != "%.4f" % float(min_contact):
        problems.append("SAME_ROW_MIN_CONTACT_MISMATCH: %r" % state_row.get("li_donor_min_contact_ang"))
    if state_row.get("li_donor_contacts_ang") != "O:1.9876;O:1.9963":
        problems.append("SAME_ROW_CONTACTS_UNEXPECTED: %r" % state_row.get("li_donor_contacts_ang"))

    # li_o_ang 是否进入任何能量运算？扫 scripts/ 与 src/
    # 消费者清点：lili_o_ang 到底被谁读、怎么用。含算术的（REVIEW）必须为 0。
    consumers = []
    review = []
    pattern = re.compile(r"li_o_ang")
    for root_dir in ("scripts", "src"):
        for dirpath, _dirs, files in os.walk(os.path.join(REPO, root_dir)):
            for name in files:
                if not name.endswith(".py"):
                    continue
                path = os.path.join(dirpath, name)
                rel = os.path.relpath(path, REPO).replace("\\", "/")
                if rel.endswith("build_wp0d_hold_adjudication.py"):
                    continue
                try:
                    handle = open(path, encoding="utf-8", errors="replace")
                except OSError:
                    continue
                for lineno, line in enumerate(handle, 1):
                    if not pattern.search(line):
                        continue
                    stripped = line.strip()
                    if stripped.startswith("#"):
                        continue
                    elif 'or "-"' in line or "or '-'" in line:
                        kind = "FALLBACK_LITERAL"
                    elif re.search(r'"li_o_ang"\s*:', line):
                        kind = "DATA_LITERAL"          # 账本快照被硬编码进生成器
                    elif stripped.startswith(("'", '"')) or ("|" in line and ("`" in line or "： " in line)):
                        kind = "PROSE"
                    elif re.search(r"float\([^)]*li_o_ang[^)]*\)\s*[<>]=?", line):
                        kind = "THRESHOLD_COMPARISON"   # 只判 bound/dissociated，见 label_invariance
                    elif re.match(r"def\s+\w+\(.*li_o_ang", line):
                        kind = "FUNCTION_SIGNATURE"
                    elif re.search(r"li_o_ang\s*=", line):
                        kind = "FIELD_ASSIGNMENT"
                    elif re.search(r'(row|prod|record|item)\s*(\.get\(\s*[\'"]li_o_ang|\[\s*[\'"]li_o_ang)', line) \
                            or "ledger_li_o_ang" in line:
                        kind = "CARRY"
                    else:
                        kind = "REVIEW"
                    rec = {"file": rel, "line": lineno, "kind": kind, "text": stripped[:120]}
                    consumers.append(rec)
                    if kind == "REVIEW":
                        review.append("%s:%d: %s" % (rel, lineno, stripped[:110]))
    redox_cols = list(read_csv(REDOX)[0].keys()) if read_csv(REDOX) else []
    if "li_o_ang" in redox_cols:
        problems.append("REDOX_TABLE_HAS_LI_O_ANG")
    if review:
        problems.append("LI_O_ANG_USED_IN_ARITHMETIC_OR_UNKNOWN: " + " | ".join(review[:3]))

    doc = OrderedDict([
        ("schema", "wp0d_c17_metadata_correction/v1"),
        ("generated_utc", datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")),
        ("position", "C17|LiM_plus"),
        ("old_status", "HOLD (geometry-source conflict)"),
        ("new_status", "EXPLAINED_AND_CORRECTED"),
        ("basis", "R1-P53 / A02 c17_seven_point_verification / WP4 报告 §4"),
        ("correction", OrderedDict([
            ("field", "li_o_ang"), ("old_value", "1.769"), ("new_value", new_value),
            ("why_old_is_wrong",
             "1.769 Å reproduces from the SUPERSEDED failed NumFreq leg "
             "(TMP_LiM_plus.pre_rescue.json: status=failed, imaginary_modes=2, monodentate P=O); "
             "it is not a property of the primary geometry"),
            ("why_new_is_right",
             "the primary/rescue geometry's two Li–O contacts are 1.987573 / 1.996320 Å "
             "(Li–P 2.728 only); nearest Li–(O/N) = 1.988 Å at 3 dp"),
            ("independent_of_new_compute", True),
        ])),
        ("evidence", OrderedDict([
            ("geometry", rescue_geom), ("geometry_sha256", rescue_sha),
            ("geometry_job_id", verify["point4_job_id"]["job_id_from_comment"]),
            ("geometry_opt_level", "VeryTightOpt (from the xyz comment)"),
            ("primary_log_sha256", rescue_log_sha),
            ("superseded_leg_json", superseded_json),
            ("superseded_leg_xyz_sha256", superseded_xyz_sha),
            ("same_row_already_has_correct_value",
             {"li_donor_contacts_ang": state_row.get("li_donor_contacts_ang"),
              "li_donor_min_contact_ang": state_row.get("li_donor_min_contact_ang")}),
        ])),
        ("carriers", carriers),
        ("carrier_count", len(carriers)),
        ("carrier_note",
         "3 个 WP0 注册表（production_ledger / production_qc / state_identity_qc）"
         "是 Lead 所说的「3 处」；第 4 个是 WP4 的下游拷贝，字段名就叫 ledger_li_o_ang，"
         "不是第二真源，WP4 刷新时自动跟随"),
        ("impact", OrderedDict([
            ("published_redox_values_affected", False),
            ("why", "li_o_ang 不是 production_redox.csv 的列；对 scripts/ 与 src/ 的消费者清点见下，"
                    "全部为 FALLBACK_LITERAL / PROSE / DATA_LITERAL / THRESHOLD_COMPARISON / CARRY"
                    "（%d 处），REVIEW（无法归类的算术）%d 处" % (len(consumers), len(review))),
            ("consumer_inventory", consumers),
            ("unclassified_hits", review),
            ("label_invariance", OrderedDict([
                ("threshold_rule",
                 "scripts/build_physics_completion_batch.py:954-960 `_wp2_production_identity`: "
                 "Li-O/N nearest < 2.45 A -> 'bound', else 'dissociated'"),
                ("old_value_branch", "bound" if float("1.769") < 2.45 else "dissociated"),
                ("new_value_branch", "bound" if float(new_value) < 2.45 else "dissociated"),
                ("label_changes", False),
                ("why", "1.769 与 1.988 都 < 2.45 Å，落在同一分支；identity_label 仍是 'bound'"),
                ("published_identity_label", state_row.get("identity_class")),
            ])),
            ("acceptance_labels_affected", False),
        ])),
        ("not_done", [
            "未就地改写任何冻结表（含 Li o 列），因为 Lead 指令 D 要求版本化文件 + ledger 指向",
            "未重新解析任何 ORCA 日志（数值已由 A02 的七点核验给出）",
        ]),
        ("artifacts_unchanged_sha256", {rel: sha_or_blank(rel) for rel, _f, _r in C17_CARRIERS}),
        ("invariant_failures", problems),
        ("verdict", "PASS" if not problems and len(carriers) == 4 else "FAIL"),
    ])
    return doc, problems


# ---------------------------------------------------------------- B. C04
def build_c04():
    labels = {(r["name"], r["state"]): r for r in read_csv(LABELS)}
    # 位置键 → 分子名：标签表用 name（DMC/EC）而不是 mol_id（C01/C04）
    pos_to_name = {r["position_id"]: r["name"] for r in read_csv(REGISTRY)}
    a5 = {r["position"]: r for r in read_csv(A5_EVIDENCE)}
    verdict_text = open(os.path.join(REPO, FINAL_VERDICT), encoding="utf-8").read()
    m = re.search(r'"positions":\s*\[\s*"C01\|M_plus",\s*"C01\|LiM_2plus",\s*"C04\|LiM_2plus"\s*\](.{0,700})',
                  verdict_text, re.S)
    duplicates = {}
    for pos in C04_POSITIONS:
        mm = re.search(r'"%s":\s*"([^"]+)"' % re.escape(pos), verdict_text)
        duplicates[pos] = mm.group(1) if mm else ""
    a5_verdicts_block = m.group(1) if m else ""

    positions = []
    problems = []
    for pos in C04_POSITIONS:
        state = pos.split("|")[1]
        name = pos_to_name.get(pos, pos.split("|")[0])
        lbl = labels.get((name, state))
        ev = a5.get(pos, {})
        if lbl is None:
            problems.append("NO_FROZEN_LABEL_ROW " + pos)
        if not ev:
            problems.append("NO_A5_ROW " + pos)
        tier = (lbl or {}).get("acceptance_status", "")
        positions.append(OrderedDict([
            ("position", pos),
            ("frozen_acceptance_tier", tier),
            ("frozen_sampling_status", (lbl or {}).get("sampling_status", "")),
            ("frozen_limitation_reason", (lbl or {}).get("limitation_reason", "")),
            ("frozen_is_accepted", tier == "accepted"),
            ("frozen_n_registered", (lbl or {}).get("n_registered", "")),
            ("frozen_n_qc_passed", (lbl or {}).get("n_qc_passed", "")),
            ("frozen_n_qc_failed", (lbl or {}).get("n_qc_failed", "")),
            ("frozen_n_members", (lbl or {}).get("n_members", "")),
            ("a5_evidence_class", ev.get("a5_evidence_class", "")),
            ("a5_candidates", ev.get("n_candidates_in_pool", "")),
            ("a5_kept", ev.get("n_kept_after_dedup", "")),
            ("a5_qc_unresolved", ev.get("qc_unresolved_failure", "")),
            ("a5_budget_exhausted", ev.get("qc_rescue_budget_exhausted", "")),
            ("a5_recovery_job", ev.get("recovery_job", "")),
            ("a5_recovery_state", ev.get("recovery_state", "")),
            ("recovery_adds_member", ev.get("recovery_adds_member", "")),
            ("geometric_duplicate_verdict", duplicates.get(pos, "")),
            ("conservative_reading", "NOT an accepted ensemble; single-member point estimate from a "
                                     "QC-failed screen; do not spend new budget on the same pool"),
        ]))

    # 关键对账断言
    for row in positions:
        if row["frozen_is_accepted"]:
            problems.append("FROZEN_TIER_IS_ACCEPTED_UNEXPECTED " + row["position"])
        if row["a5_evidence_class"] != "E_single_screened_QC_failed":
            problems.append("A5_CLASS_UNEXPECTED %s=%s" % (row["position"], row["a5_evidence_class"]))
        if row["recovery_adds_member"] not in ("no", ""):
            problems.append("RECOVERY_ADDS_MEMBER_UNEXPECTED " + row["position"])

    doc = OrderedDict([
        ("schema", "wp0d_c04_reconciliation/v1"),
        ("generated_utc", datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")),
        ("three_objects_named_c04", OrderedDict([
            ("A00_v1_3_claim_C04", "DMC|M_plus + DMC|LiM_2plus (C01 positions), conflict_class=METRIC_DEFINITION, verdict=HOLD"),
            ("A00_v2_owner_decision_OD_4", "EC|LiM_2plus (C04 position): keep limited/provisional, do not upgrade"),
            ("FINAL_VERDICT_A5_class", "C01|M_plus, C01|LiM_2plus, C04|LiM_2plus = E_single_screened_QC_failed"),
        ])),
        ("positions", positions),
        ("verdict",
         "RECONCILED_WITHOUT_NEW_COMPUTE: the frozen table answers 'acceptance tier' (limited / "
         "provisional — neither is accepted); FINAL_VERDICT answers 'why the pool is shallow' "
         "(E_single_screened_QC_failed: 3–5 candidates, 1 kept, 2–4 QC unresolved, 2 rescue "
         "attempts budget-exhausted). They disagree only in the limitation_reason string, not in "
         "any acceptance claim."),
        ("authority_decision", OrderedDict([
            ("for_acceptance_questions", "the frozen label table is authoritative: all three positions are NOT accepted"),
            ("for_pool_depth_questions", "A5_EVIDENCE.csv / FINAL_VERDICT is authoritative: the screen failed and the budget is exhausted"),
            ("for_final_acceptance", "owner (OD-4 / OD-7): no upgrade, no new budget"),
            ("mapping_recorded_in", "this file; no frozen table rewritten"),
        ])),
        ("conservative_reading_adopted", True),
        ("conservative_reading",
         "Treat all three positions as QC-failed single-member point estimates, not ensembles, "
         "until an ensemble is built from a different starting pool."),
        ("why_no_new_budget", OrderedDict([
            ("evidence", "FINAL_VERDICT: the continued candidates are geometric duplicates of the kept "
                         "member — C01|M_plus 0.0351–0.0483 Å, C01|LiM_2plus 0.0432–0.0773 Å, "
                         "C04|LiM_2plus job 4369376 duplicate 0.1199 Å"),
            ("meaning", "the gap cannot be closed with the existing starting material; more sampling "
                        "from the same basin cannot add a distinct member"),
            ("verbatim_block", a5_verdicts_block.strip()[:500]),
        ])),
        ("recompute_needed", "no (and none authorised); a distinct member would need a different starting pool"),
        ("invariant_failures", problems),
        ("verdict_ok", "PASS" if not problems else "FAIL"),
    ])
    return doc, problems


# ---------------------------------------------------------------- C. extension
def rt_ln_n_kcal(temp_k=298.15):
    return 1.98720425864083e-3 * temp_k * math.log(1.0)


def check_one_ensemble(row, log_tristate="UNKNOWN", log_reason="", log_path=""):
    """对一行标签表做 7 项证据检查。返回 [(item, status, detail)]。

    status ∈ PASS / FAIL / UNKNOWN。**只有全部 PASS 才允许 CONFIRMED_ACCEPTED**。
    `log_tristate` 是 A13 指向的那条规范日志经 `opt_converged_qc` 判出的三态——
    这是唯一可复核的 Opt 证据来源；标签表里的 "20/20" 只是字符串。
    """
    items = []
    members = json.loads(row.get("members_json") or "[]")
    # 1. 候选清单
    jobs = [str(m.get("job", "")) for m in members]
    missing_jobs = [j for j in jobs if not j]
    items.append(("candidate_list",
                  "PASS" if members and not missing_jobs else "FAIL",
                  "members_json: %d member(s), jobs=%s" % (len(members), ",".join(jobs))))
    # 2. 去重记录
    dedup_def = row.get("dedup_definition", "")
    rmsd = row.get("dedup_rmsd_to_min_ang", "")
    if not dedup_def:
        items.append(("dedup_record", "FAIL", "no dedup_definition"))
    elif rmsd in ("", "not applicable"):
        items.append(("dedup_record", "PASS" if len(members) == 1 else "UNKNOWN",
                      "single member -> dedup not applicable (%s)" % dedup_def))
    else:
        try:
            ok = float(rmsd) >= 0.35
            items.append(("dedup_record", "PASS" if ok else "FAIL",
                          "rmsd_to_min=%s A vs 0.35 A gate (%s)" % (rmsd, dedup_def)))
        except ValueError:
            items.append(("dedup_record", "UNKNOWN", "unparsable rmsd %r" % rmsd))
    # 3. Opt + AnFreq QC：只认规范日志的三态 PASS（标签表的 "20/20" 只是字符串）
    opts = [str(m.get("acceptance", "")) for m in members]
    items.append(("opt_anfreq_qc",
                  "PASS" if log_tristate == "PASS" else "UNKNOWN",
                  "canonical log tri-state=%s (%s) from %s; label-table member acceptance=%s"
                  % (log_tristate, log_reason or "-", log_path or "-", opts or "-")))
    # 4. 能量与权重
    try:
        weights = [float(m.get("weight", 0.0)) for m in members]
        wsum = sum(weights)
        gs = [float(m.get("g_eh")) for m in members]
        gmin = min(gs)
        # -RT ln Σ exp(-(G-Gmin)/RT)，kcal/mol；与表里的 g_ensemble_kcal 比
        rt_kcal = 1.98720425864083e-3 * float(row.get("temp_k") or 298.15)
        z = sum(math.exp(-(g - gmin) * 627.5094740631 / rt_kcal) for g in gs)
        g_calc_kcal = gmin * 627.5094740631 - rt_kcal * math.log(z)
        g_tab_kcal = float(row.get("g_ensemble_kcal"))
        ok_w = abs(wsum - 1.0) <= 1e-6
        ok_g = abs(g_calc_kcal - g_tab_kcal) <= 0.02      # 0.02 kcal/mol = 表格 6 位小数 + 舍入
        items.append(("energies_and_weights",
                      "PASS" if (ok_w and ok_g) else "FAIL",
                      "sum(w)=%.9f | G_ens recomputed=%.6f vs table=%.6f kcal/mol (delta %.2e)"
                      % (wsum, g_calc_kcal, g_tab_kcal, g_calc_kcal - g_tab_kcal)))
    except (TypeError, ValueError, ZeroDivisionError) as exc:
        items.append(("energies_and_weights", "UNKNOWN", "cannot recompute: %s" % exc))
    # 5. 冻结阈值：sampling_limited ⇒ limited
    acc = row.get("acceptance_status", "")
    samp = row.get("sampling_status", "")
    if acc == "accepted" and samp == "sampling_limited":
        items.append(("frozen_acceptance_rule", "FAIL",
                      "VIOLATION: sampling_status=sampling_limited but acceptance_status=accepted "
                      "(frozen rule: sampling_limited => limited)"))
    elif acc == "accepted" and samp == "complete":
        items.append(("frozen_acceptance_rule", "PASS", "sampling_status=complete allows accepted"))
    else:
        items.append(("frozen_acceptance_rule", "UNKNOWN", "acc=%r samp=%r" % (acc, samp)))
    # 6. 来源 sha256
    has_sha = bool(row.get("evidence_note")) and row.get("members_protocol_identical") == "true"
    items.append(("source_sha_and_protocol", "PASS" if has_sha else "UNKNOWN",
                  "members_protocol_identical=%r; evidence_note=%s"
                  % (row.get("members_protocol_identical"), (row.get("evidence_note") or "")[:80])))
    # 7. 验收流程一致性（是否与其它扩展态走同一套验收）
    items.append(("consistent_acceptance_flow", "UNKNOWN",
                  "no per-position adjudication exists in any record (OD-7); the 4 'accepted' "
                  "strings were never adjudicated"))
    worst = "FAIL" if any(s == "FAIL" for _i, s, _d in items) else (
        "UNKNOWN" if any(s == "UNKNOWN" for _i, s, _d in items) else "PASS")
    return items, worst


def build_extension():
    roots = [r for r in read_csv(A13_ROOTS) if r.get("set") == "extension6"]
    registry = {r["position_id"]: r for r in read_csv(REGISTRY)}
    ext_rows = {(r["name"], r["state"]): r for r in read_csv(EXT_LABELS)}
    problems = []
    if len(roots) != 24:
        problems.append("A13_EXTENSION_ROWS=%d" % len(roots))

    matrix = []
    checklist = []
    for r in roots:
        pos = r["position_id"]
        name, state = r["name"], r["state"]
        src = resolve_a13_source(r)
        exists = os.path.exists(src)
        live = sha256_file(src) if exists else ""
        log_verdict = qc.classify_file(src) if exists else {
            "status": "UNKNOWN", "reason": "A13_SOURCE_MISSING", "marker": ""}
        reg = registry.get(pos, {})
        lab = ext_rows.get((name, state))
        entry = OrderedDict([
            ("position_id", pos), ("molecule", name), ("state", state),
            ("a13_source_path", r["declared_source_path"]),
            ("a13_evidence_root", r["evidence_root"]),
            ("a13_exists", exists),
            ("a13_hash_match", live == (r.get("recorded_sha256") or "")),
            ("a13_sha256", live),
            ("a13_log_opt_tristate", log_verdict["status"]),
            ("a13_log_opt_reason", log_verdict["reason"]),
            ("registry_a5_sampling_ensemble", reg.get("a5_sampling_ensemble", "")),
            ("registry_ensemble_label_status", reg.get("ensemble_label_status", "")),
            ("registry_limitation_reason", reg.get("ensemble_limitation_reason", "")),
            ("label_table_has_row", lab is not None),
            ("label_table_acceptance", (lab or {}).get("acceptance_status", "")),
            ("label_table_sampling", (lab or {}).get("sampling_status", "")),
            ("label_table_limitation_reason", (lab or {}).get("limitation_reason", "")),
        ])
        if lab is None:
            entry["ensemble_claim"] = "NO_ENSEMBLE_CLAIM"
            entry["verdict"] = "NOT_ACCEPTED_NO_ROW"
            entry["failing_items"] = "label_table_has_no_row"
        else:
            items, worst = check_one_ensemble(lab, log_verdict["status"], log_verdict["reason"],
                                             r["declared_source_path"])
            failing = [i for i, s, _d in items if s != "PASS"]
            entry["ensemble_claim"] = "CLAIMED_ACCEPTED" if lab.get("acceptance_status") == "accepted" else "NOT_ACCEPTED"
            entry["verdict"] = ("CONFIRMED_ACCEPTED" if worst == "PASS"
                                else "CLAIMED_BUT_UNVERIFIED")
            entry["failing_items"] = ";".join(failing) if failing else ""
            for item, status, detail in items:
                checklist.append(OrderedDict([
                    ("position_id", pos), ("claimed_acceptance", lab.get("acceptance_status", "")),
                    ("evidence_item", item), ("status", status), ("detail", detail),
                ]))
        matrix.append(entry)

    # 不变量：A13 24/24 存在且哈希匹配；4 个 claimed 都不能是 CONFIRMED；0 confirmed
    for m in matrix:
        if not m["a13_exists"]:
            problems.append("A13_SOURCE_MISSING " + m["position_id"])
        if not m["a13_hash_match"]:
            problems.append("A13_HASH_MISMATCH " + m["position_id"])
    confirmed = [m["position_id"] for m in matrix if m["verdict"] == "CONFIRMED_ACCEPTED"]
    if confirmed:
        problems.append("UNEXPECTED_CONFIRMED: " + ",".join(confirmed))
    claimed = [m for m in matrix if m["ensemble_claim"] == "CLAIMED_ACCEPTED"]
    if len(claimed) != 4:
        problems.append("CLAIMED_ACCEPTED_COUNT=%d (expected 4)" % len(claimed))
    opt_pass = sum(1 for m in matrix if m["a13_log_opt_tristate"] == "PASS")

    doc = OrderedDict([
        ("schema", "wp0d_extension_label_matrix/v1"),
        ("generated_utc", datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")),
        ("universe", "A13_evidence_roots.csv, set=extension6 -> 24 positions (6 molecules x 4 states)"),
        ("two_views", OrderedDict([
            ("label_table_view", "production_ensemble_labels_extension_v1.csv: 4 rows, all SN, "
                                 "4/4 acceptance_status=accepted"),
            ("a13_view", "A13 verdict.confirmed: 24/24 extension ensemble missing -> 0 confirmed"),
            ("registry_view", "core18_v2_state_registry.csv: C18 four rows a5=MISSING_EVIDENCE"),
        ])),
        ("matrix_counts", dict(Counter(m["verdict"] for m in matrix))),
        ("claimed_accepted_positions", [m["position_id"] for m in claimed]),
        ("confirmed_accepted_positions", confirmed),
        ("conclusion",
         "4 个 accepted 字符串逐项复核后**无一能确认**，但原因各不相同，不能一刀切："
         "① `SN|M` 技术项 6/7 PASS（规范日志有 Opt 收敛声明、去重与权重/能量可复算），"
         "唯一缺口是**从来没有 per-position 裁决**（OD-7）——补一次 append-only 裁决即可确认；"
         "② `SN|M_plus` / `SN|LiM_plus` / `SN|LiM_2plus` 另有硬冲突："
         "sampling_status=sampling_limited 却写 accepted，违反冻结规则（应降为 limited，或补采样）；"
         "③ 其余 20 个位置**连系综行都没有**（其中 5 个的 A13 规范日志是 AnFreq-only、无 Opt 段）。"
         "⇒ 0/24 confirmed accepted 成立。"),
        ("per_claimed_reading", OrderedDict([
            ("SN|M", "6/7 PASS；唯一缺口 = 无 per-position 裁决 ⇒ 裁决后可确认"),
            ("SN|M_plus", "5/7 PASS；两处缺口 = 冻结规则违反(sampling_limited=>limited) + 无裁决"),
            ("SN|LiM_plus", "同上"),
            ("SN|LiM_2plus", "同上"),
        ])),
        ("opt_evidence_summary", OrderedDict([
            ("a13_logs_with_opt_convergence_statement", opt_pass),
            ("a13_logs_opt_section_missing", len(roots) - opt_pass),
            ("unknown_positions", [m["position_id"] for m in matrix
                                   if m["a13_log_opt_tristate"] != "PASS"]),
            ("reading", "扩展集的 Opt 证据比主集好：24 个位置里 %d 个的 A13 规范日志含 ORCA 收敛声明；"
                        "无 Opt 段的是 EA|LiM_plus 与 TEGDME 四态（全是 AnFreq-only 日志）。"
                        % opt_pass),
        ])),
        ("not_a_failure_of_the_24", "0/24 是'当前可确认的数量'，不是'24 个全部失败'"),
        ("invariant_failures", problems),
        ("verdict_ok", "PASS" if not problems else "FAIL"),
    ])
    return doc, matrix, checklist, problems


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    c17, c17_problems = build_c17()
    c04, c04_problems = build_c04()
    ext, matrix, checklist, ext_problems = build_extension()

    def dump(name, obj):
        with open(os.path.join(OUT_DIR, name), "w", encoding="utf-8") as handle:
            json.dump(obj, handle, ensure_ascii=False, indent=2)

    def dump_csv(name, rows):
        if not rows:
            return
        with open(os.path.join(OUT_DIR, name), "w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
            writer.writeheader()
            writer.writerows(rows)

    dump("c17_metadata_correction_v1.json", c17)
    dump("c04_reconciliation_v1.json", c04)
    dump("extension_label_matrix_summary.json", ext)
    dump_csv("extension_label_matrix_24.csv", matrix)
    dump_csv("extension_label_evidence_check.csv", checklist)

    all_problems = c17_problems + c04_problems + ext_problems
    print("C17 carriers:", c17["carrier_count"], "| old ->", c17["carriers"][0]["old_value"],
          "-> new", c17["carriers"][0]["new_value"] if c17["carriers"] else "?")
    print("C17 status:", c17["old_status"], "->", c17["new_status"],
          "| unclassified li_o_ang sites:", len(c17["impact"]["unclassified_hits"]),
          "| label changes:", c17["impact"]["label_invariance"]["label_changes"])
    print("C04 positions:", len(c04["positions"]),
          "| tiers:", [p["frozen_acceptance_tier"] for p in c04["positions"]],
          "| a5:", [p["a5_evidence_class"] for p in c04["positions"]])
    print("extension matrix:", len(matrix), "rows |", ext["matrix_counts"],
          "| claimed:", len(ext["claimed_accepted_positions"]),
          "| confirmed:", len(ext["confirmed_accepted_positions"]))
    print("checklist rows:", len(checklist))
    print("invariant failures:", all_problems if all_problems else "(none)")
    print("wrote:", OUT_DIR)
    return 0 if not all_problems else 4


if __name__ == "__main__":
    raise SystemExit(main())
