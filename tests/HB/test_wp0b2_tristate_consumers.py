# -*- coding: utf-8 -*-
"""WP0-B2（t14 第 2/3 项）：三态写入端与生成器缺键 fail-closed 的回归测试。

这里钉住四件事：

1. **单一真源**：三态判据只来自 ``opt_converged_qc``；两个写入端
   （``run_t2_opt_freq``、``build_compute_provenance``）与生成器都只消费它。
2. **不许把 UNKNOWN 折成 False/"false"**（反向同类错误）：缺日志、缺 Opt 段、
   缺键都必须是 ``UNKNOWN``。
3. **legacy 声称不升级**：legacy ``true`` 折算为 ``UNKNOWN``，不是 ``PASS``。
4. **生成器显式声明两列并带缺键默认值**：``production_qc.csv`` 的
   ``opt_converged_status/_reason`` 在补丁块里被声明，``csv_text(defaults=...)``
   缺键写 ``UNKNOWN``；补丁块自身携带 import，所以"从基线重打补丁"不会丢写入端。
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import pytest

REPO_ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
for _directory in (REPO_ROOT / "scripts",
                   REPO_ROOT / "scripts" / "production" / "analysis",
                   REPO_ROOT / "scripts" / "production" / "ingest",
                   REPO_ROOT / "scripts" / "production" / "validation"):
    if str(_directory) not in sys.path:
        sys.path.insert(0, str(_directory))

import opt_converged_qc as qc  # noqa: E402

TRI = ("PASS", "FAIL", "UNKNOWN")


# --------------------------------------------------------------------------- #
# 1. 单一真源：qc_fields / qc_row 的 fail-closed 语义
# --------------------------------------------------------------------------- #
def test_qc_fields_missing_key_is_unknown_not_false():
    assert qc.qc_fields({}) == ("UNKNOWN", "FIELD_MISSING")
    assert qc.qc_fields({"opt_converged": ""}) == ("UNKNOWN", "FIELD_MISSING")
    assert qc.qc_fields({"opt_converged": None}) == ("UNKNOWN", "FIELD_MISSING")


def test_qc_fields_never_upgrades_a_legacy_true_claim():
    status, reason = qc.qc_fields({"opt_converged": "true"})
    assert status == "UNKNOWN", "legacy true 是一句声称，不得升为 PASS"
    assert reason == "DERIVED_FROM_LEGACY_CLAIM"


def test_qc_fields_maps_a_legacy_false_claim_to_fail():
    assert qc.qc_fields({"opt_converged": "false"})[0] == "FAIL"
    assert qc.qc_fields({"opt_converged_status": "FAIL"})[0] == "FAIL"


def test_qc_fields_prefers_an_explicit_tristate():
    evidence = {"opt_converged_log_path": "x.log",
                "opt_converged_log_sha256": "deadbeef",
                "opt_converged_marker": "THE OPTIMIZATION HAS CONVERGED"}
    assert qc.qc_fields(dict(evidence, opt_converged_status="PASS",
                             opt_converged_reason="x")) == ("PASS", "x")
    # 小写 'pass' 不是规范 token；没有证据的 PASS 也不得升级（t30/F1/F7）。
    assert qc.qc_fields({"opt_converged_status": "pass"}) == ("UNKNOWN", "FIELD_MISSING")
    assert qc.qc_fields({"opt_converged_status": "PASS"}) == ("UNKNOWN", "EVIDENCE_MISSING")


def test_qc_row_derives_the_legacy_claim_column_consistently():
    evidence = {"opt_converged_log_path": "x.log",
                "opt_converged_log_sha256": "deadbeef",
                "opt_converged_marker": "THE OPTIMIZATION HAS CONVERGED"}
    assert qc.qc_row(dict(evidence, opt_converged_status="PASS"))["opt_converged"] == "true"
    assert qc.qc_row({"opt_converged_status": "FAIL"})["opt_converged"] == "false"
    assert qc.qc_row({"opt_converged": "true"})["opt_converged"] == ""
    assert qc.qc_row({})["opt_converged"] == ""
    # t30/F7：无证据的显式 PASS 只能落成 UNKNOWN，legacy 列留空
    assert qc.qc_row({"opt_converged_status": "PASS"})["opt_converged"] == ""
    for row in ({}, {"opt_converged": "true"}, {"opt_converged_status": "PASS"}):
        fields = qc.qc_row(row)
        assert fields["opt_converged_status"] in TRI


def test_frozen_accepted_requires_explicit_terminated():
    """t30/F3：terminated 缺键不得默认成真。"""
    from wp2_progress import _frozen_accepted

    base = {"status": "computed", "imaginary_modes": "0", "opt_converged_status": "PASS"}
    assert _frozen_accepted(dict(base)) is False
    assert _frozen_accepted(dict(base, terminated="true")) is True
    assert _frozen_accepted(dict(base, terminated="false")) is False


def test_closure_gate_rejects_empty_set_empty_imaginary_and_unfrozen_tier():
    """t30/F2/F4/F6：空集、空虚频、非冻结层级都不得通过产出门。"""
    import build_wp2_closure as closure

    base = {"register_status": "produced_single_conformer", "state": "M",
            "terminated": "true", "opt_converged_status": "PASS",
            "imaginary_modes": "0", "level": "VeryTightOpt"}
    assert closure.produced_qc_ok([dict(base)])[0] is True
    assert closure.produced_qc_ok([])[0] is False                          # F4
    assert closure.produced_qc_ok([dict(base, imaginary_modes="")])[0] is False  # F2
    assert closure.produced_qc_ok([dict(base, level="TightOpt")])[0] is False    # F6
    assert closure.produced_qc_ok([dict(base, terminated="")])[0] is False


def test_closure_li_identity_requires_label_and_distance_consistency():
    """t30/F6：身份标签必须与 Li-O 距离一致，不能只要求非空。"""
    import build_wp2_closure as closure

    def row(**kw):
        payload = {"state": "LiM_plus", "register_status": "produced_single_conformer",
                   "identity_label": "bound", "li_o_ang": "1.9", "nonli_components": "1"}
        payload.update(kw)
        return payload

    assert closure.li_identity_ok([row()])[0] is True
    assert closure.li_identity_ok([row(identity_label="")])[0] is False
    assert closure.li_identity_ok([row(identity_label="bound", li_o_ang="2.5")])[0] is False
    assert closure.li_identity_ok([row(nonli_components="")])[0] is False
    assert closure.li_identity_ok([])[0] is False


def test_emit_checks_guard_empty_set_and_require_frozen_tier():
    """t30/F4/F6：生成器验收门也必须有非空守卫与冻结层级要求。"""
    import emit_wp2

    block = emit_wp2.CHECKS_BLOCK
    assert "len(all_production) > 0" in block
    assert "wp2_production_legs_use_frozen_protocol_tier" in block
    assert 'protocol_tier(r.get("level", "")) == "FROZEN_STANDARD"' in block


# --------------------------------------------------------------------------- #
# 2. 写入端 A：run_t2_opt_freq
# --------------------------------------------------------------------------- #
def test_run_t2_opt_freq_never_writes_false_for_a_missing_log():
    import run_t2_opt_freq as t2

    state = t2.opt_converged_state(None)
    assert state["status"] == "UNKNOWN"
    assert t2.legacy_opt_claim(state) == "", "缺日志必须留空，不能写 false"
    assert t2.opt_converged(None) is False          # 兼容布尔视图只表达 not-PASS


def test_run_t2_opt_freq_maps_the_two_statements():
    import run_t2_opt_freq as t2

    passed = t2.opt_converged_state("THE OPTIMIZATION HAS CONVERGED")
    failed = t2.opt_converged_state("GEOMETRY OPTIMIZATION DID NOT CONVERGE")
    none = t2.opt_converged_state("AnFreq only, no Opt section")
    assert (passed["status"], t2.legacy_opt_claim(passed)) == ("PASS", "true")
    assert (failed["status"], t2.legacy_opt_claim(failed)) == ("FAIL", "false")
    assert (none["status"], t2.legacy_opt_claim(none)) == ("UNKNOWN", "")


def test_run_t2_opt_freq_payload_falls_back_fail_closed():
    import run_t2_opt_freq as t2

    assert t2.payload_opt_state({"opt_converged": True})[0] == "UNKNOWN"
    assert t2.payload_opt_state({"opt_converged": False})[0] == "FAIL"
    assert t2.payload_opt_state({})[0] == "UNKNOWN"
    assert t2.payload_opt_state({
        "opt_converged_status": "PASS",
        "opt_converged_reason": "OPT_CONVERGED_STATEMENT"}) == (
            "PASS", "OPT_CONVERGED_STATEMENT")


# --------------------------------------------------------------------------- #
# 3. 写入端 B：build_compute_provenance（三种作业形态）
# --------------------------------------------------------------------------- #
def test_compute_provenance_opt_fields_cover_the_three_job_shapes():
    import build_compute_provenance as prov

    orca_ok = prov.opt_fields("THE OPTIMIZATION HAS CONVERGED")
    assert (orca_ok["opt_converged_status"], orca_ok["opt_converged"]) == ("PASS", "true")

    no_section = prov.opt_fields("AnFreq only -- no optimisation section")
    assert (no_section["opt_converged_status"], no_section["opt_converged"]) == (
        "UNKNOWN", "")
    assert no_section["opt_converged_reason"] == "OPT_SECTION_MISSING"

    single_point = prov.opt_fields("", no_opt_stage=True)
    assert single_point["opt_converged_status"] == "UNKNOWN"
    assert single_point["opt_converged_reason"] == "NO_OPT_STAGE"

    xtb = prov.opt_fields("", marker_present=True)
    assert (xtb["opt_converged_status"], xtb["opt_converged_reason"]) == (
        "PASS", "XTB_OPTOK_MARKER")


def test_compute_provenance_fail_statement_outranks_the_xtb_marker():
    import build_compute_provenance as prov

    verdict = prov.opt_fields("GEOMETRY OPTIMIZATION DID NOT CONVERGE",
                              marker_present=True)
    assert verdict["opt_converged_status"] == "FAIL"
    assert verdict["opt_converged"] == "false"


# --------------------------------------------------------------------------- #
# 4. 生成器：显式声明 + 缺键 fail-closed + 补丁自带 import
# --------------------------------------------------------------------------- #
def test_generator_csv_text_writes_unknown_for_a_missing_status_column():
    import build_physics_completion_batch as gen

    text = gen.csv_text(["record_id", "opt_converged_status", "opt_converged_reason"],
                        [{"record_id": "C01|M"}], defaults=gen.QC_COLUMN_DEFAULTS)
    lines = text.strip().splitlines()
    assert lines[0] == "record_id,opt_converged_status,opt_converged_reason"
    assert lines[1] == "C01|M,UNKNOWN,FIELD_MISSING"


def test_generator_csv_text_is_byte_identical_without_defaults():
    """不加 defaults 的调用必须与旧实现逐字节一致（不改变既有列行为）。"""
    import io
    import build_physics_completion_batch as gen

    fields = ["a", "b"]
    rows = [{"a": "x", "b": "y,z"}, {"a": "", "b": None}]
    out = io.StringIO()
    out.write(",".join(fields) + "\n")
    for row in rows:
        cells = []
        for key in fields:
            value = row.get(key, "")
            value = "" if value is None else str(value)
            if "," in value or "\"" in value or "\n" in value:
                value = "\"" + value.replace("\"", "\"\"") + "\""
            cells.append(value)
        out.write(",".join(cells) + "\n")
    assert gen.csv_text(fields, rows) == out.getvalue()


def test_generator_declares_both_columns_with_fail_closed_defaults():
    import build_physics_completion_batch  # noqa: F401  (导入即验证运行期可用)
    import emit_wp2

    assert '"opt_converged_status"' in emit_wp2.OUTPUTS_BLOCK
    assert '"opt_converged_reason"' in emit_wp2.OUTPUTS_BLOCK
    assert "defaults=QC_COLUMN_DEFAULTS" in emit_wp2.OUTPUTS_BLOCK
    # 生成器只**加判决列**，legacy 声称列原样转述（t3 的 hold：不改写历史声称）
    assert "**qc_verdict_fields(prod)" in emit_wp2.PRODUCTION_BLOCK
    assert '"opt_converged": prod["opt_converged"]' in emit_wp2.PRODUCTION_BLOCK
    assert "qc_fields(r)" in emit_wp2.CHECKS_BLOCK
    # 当前树里的生成器（上一次补丁的结果）也必须声明两列，否则运行它会丢列
    source = (REPO_ROOT / "scripts" / "build_physics_completion_batch.py").read_text(
        encoding="utf-8")
    assert '"opt_converged_status", "opt_converged_reason"' in source
    assert "defaults=QC_COLUMN_DEFAULTS" in source


def test_patch_block_carries_the_import_so_repatching_keeps_the_writer():
    import emit_wp2

    rendered = emit_wp2.CONST_PREFIX % ("[]", "[]", "[]")
    assert "from opt_converged_qc import" in rendered
    assert "qc_row" in rendered


# --------------------------------------------------------------------------- #
# 5. 状态机仍是单一真源（口径一致）
# --------------------------------------------------------------------------- #
def test_state_machine_json_lists_the_two_new_reason_codes_and_producers():
    path = REPO_ROOT / "config" / "qc_state_machine_v1.json"
    machine = json.loads(path.read_text(encoding="utf-8"))
    for code in ("XTB_OPTOK_MARKER", "NO_OPT_STAGE"):
        assert code in machine["reason_codes"], code
        assert code in machine["reason_code_notes"], code
    producers = machine["producers"]["registered"]
    for script in ("scripts/run_t2_opt_freq.py",
                   "scripts/production/analysis/build_compute_provenance.py",
                   "scripts/build_physics_completion_batch.py"):
        assert script in producers, script
    # 全部合法状态与 JSON 一致；TRISTATE 保留给旧三态读端。
    assert set(qc.STATES) == set(machine["states"].keys())
    assert qc.TRISTATE == ("PASS", "FAIL", "UNKNOWN")


def test_wp2_explicit_status_cannot_be_overridden_by_legacy_true():
    from wp2_progress import _strict, _frozen_accepted

    base = {"status": "computed", "terminated": "true", "imaginary_modes": "0",
            "opt_converged": "true"}
    for check in (_strict, _frozen_accepted):
        assert check(base) is True  # 未提供新字段的历史读路径保持兼容。
        for status in ("UNKNOWN", "FAIL", qc.STRICT_TABLE_UNMET, None, "", "true", True):
            assert check(dict(base, opt_converged_status=status)) is False, status
        assert check(dict(base, opt_converged_status="PASS", opt_converged="false")) is True


def test_is_pass_still_rejects_everything_but_pass():
    assert qc.is_pass("PASS") is True
    for value in ("true", True, "", None, "UNKNOWN", "FAIL"):
        assert qc.is_pass(value) is False, value
