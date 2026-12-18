# -*- coding: utf-8 -*-
"""WP0-B 回归测试：`opt_converged` 的三态 QC 必须 fail-closed。

这组测试盯的是 2026-11-24 审查里的 R3-C08（"空值转真值"）。要守住的性质只有四条：

1. 读不到收敛声明 ⇒ `UNKNOWN`，**不是** `PASS`、也不是 `FAIL`；
2. 只有 `PASS` 能通过验收谓词；`"true"`/`""`/`None`/`"UNKNOWN"` 一律不通过；
3. 失败声明优先于收敛声明（同时出现判 FAIL，宁可严）；
4. `TightOpt` 只能被标成 `LEGACY_PILOT`，`VeryTightOpt` 才是 `FROZEN_STANDARD`。

另外钉住两条"读端 fail-open"的历史形态：
- `wp2_progress._frozen_accepted` 曾经 `row.get("opt_converged", "true")`（缺键即真）；
- `verify_archive.derive` 曾经把"没有 Opt 段"写成 `"false"`（断言失败而不是未验证）。
"""
import json
import sys
from pathlib import Path

import pytest

REPO = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
sys.path.insert(0, str(REPO / "scripts" / "production" / "validation"))

import opt_converged_qc as qc  # noqa: E402


ORCA_CONVERGED = "****THE OPTIMIZATION HAS CONVERGED****\n"
ORCA_FAILED = "GEOMETRY OPTIMIZATION DID NOT CONVERGE\n"
ANFREQ_ONLY = ("! wB97X-D4 def2-TZVPD AnFreq SMD(acetonitrile)\n"
               "ORCA TERMINATED NORMALLY\n"
               "Vibrational frequencies\n")


def test_converged_log_is_pass():
    verdict = qc.classify(ORCA_CONVERGED)
    assert verdict["status"] == "PASS"
    assert verdict["reason"] == "OPT_CONVERGED_STATEMENT"
    assert verdict["marker"]


def test_failed_log_is_fail():
    assert qc.classify(ORCA_FAILED)["status"] == "FAIL"


def test_anfreq_only_log_is_unknown_not_false():
    """R3-C08 的现场：60 条规范日志是 AnFreq-only，没有 Opt 段。"""
    verdict = qc.classify(ANFREQ_ONLY)
    assert verdict["status"] == "UNKNOWN"
    assert verdict["reason"] == "OPT_SECTION_MISSING"
    assert verdict["opt_section_present"] is False


def test_empty_and_missing_text_are_unknown():
    assert qc.classify("")["status"] == "UNKNOWN"
    assert qc.classify(None)["status"] == "UNKNOWN"
    assert qc.classify("   \n\t ")["reason"] == "EMPTY_LOG"


def test_failure_marker_wins_over_convergence_marker():
    text = ORCA_CONVERGED + ORCA_FAILED
    assert qc.classify(text)["status"] == "FAIL"


def test_opt_section_without_verdict_is_unknown():
    verdict = qc.classify("----------------------  GEOMETRY OPTIMIZATION  ----------------------\n")
    assert verdict["status"] == "UNKNOWN"
    assert verdict["reason"] == "OPT_SECTION_WITHOUT_VERDICT"


def test_unreadable_file_is_unknown_not_pass(tmp_path):
    verdict = qc.classify_file(tmp_path / "does_not_exist.log")
    assert verdict["status"] == "UNKNOWN"
    assert verdict["reason"].startswith("LOG_UNREADABLE")


@pytest.mark.parametrize("value", ["true", True, "", None, "UNKNOWN", "FAIL", "false", "pass"])
def test_only_pass_satisfies_acceptance(value):
    """验收门：只有字符串 "PASS" 通过。这是本模块最容易被"顺手放宽"的地方。"""
    assert qc.is_pass(value) is False


def test_pass_satisfies_acceptance():
    assert qc.is_pass("PASS") is True


@pytest.mark.parametrize("value", ["PASS", "true", True, False, "", None, "UNKNOWN"])
def test_legacy_claim_is_never_authoritative(value):
    """legacy 列的值只是"声称"，不许被当成三态结论。"""
    assert qc.legacy_claim(value) != "PASS"


def test_compatible_predicate_accepts_legacy_marker_evidence():
    """读历史账本的兼容谓词：新三态 PASS 与旧 marker 派生 "true" 都算通过。"""
    assert qc.is_pass_compatible("PASS") is True
    assert qc.is_pass_compatible("true") is True
    assert qc.is_pass_compatible("UNKNOWN") is False
    assert qc.is_pass_compatible("FAIL") is False
    assert qc.is_pass_compatible(None) is False


@pytest.mark.parametrize("level,tier", [
    ("! wB97X-D4 def2-TZVPD Opt VeryTightOpt TightSCF", "FROZEN_STANDARD"),
    ("! wB97X-D4 def2-TZVPD Opt TightOpt TightSCF SlowConv", "LEGACY_PILOT"),
    ("! wB97X-D4 def2-TZVPD Opt LooseOpt", "LEGACY_PILOT"),
    ("", "UNKNOWN"),
])
def test_protocol_tier(level, tier):
    assert qc.protocol_tier(level) == tier


def test_segments_merge_local_opt_with_hpc_continuation():
    """HPC 续算的规范日志是拼接的：收敛证据只在本地段里。"""
    verdict = qc.classify_segments([("local_opt", ORCA_CONVERGED + ANFREQ_ONLY),
                                    ("hpc_continuation", ANFREQ_ONLY)])
    assert verdict["status"] == "PASS"
    assert verdict["segment"] == "local_opt"


def test_segments_with_no_opt_anywhere_are_unknown():
    verdict = qc.classify_segments([("hpc_continuation", ANFREQ_ONLY)])
    assert verdict["status"] == "UNKNOWN"
    assert verdict["reason"] == "OPT_SECTION_MISSING"


def test_legacy_pass_word_is_never_upgraded():
    """t30/F1：legacy 声称词 'pass' 不得被大写后命中 PASS。"""
    assert qc.coerce_status("pass") == "UNKNOWN"
    assert qc.qc_fields({"opt_converged": "pass"})[0] == "UNKNOWN"
    assert qc.qc_fields({"opt_converged": "PASS"})[0] == "UNKNOWN"


def test_explicit_pass_requires_evidence():
    """t30/F7：显式 PASS 必须绑定 log path / sha256 / marker。"""
    assert qc.qc_fields({"opt_converged_status": "PASS"}) == ("UNKNOWN", "EVIDENCE_MISSING")
    evidence = {"opt_converged_status": "PASS",
                "opt_converged_log_path": "x.log",
                "opt_converged_log_sha256": "deadbeef",
                "opt_converged_marker": "THE OPTIMIZATION HAS CONVERGED"}
    assert qc.qc_fields(evidence)[0] == "PASS"


def test_segment_failure_is_not_masked_by_earlier_pass():
    """t30/F8：后段 FAIL 不得被前段 PASS 掩盖。"""
    verdict = qc.classify_segments([("local_opt", ORCA_CONVERGED),
                                    ("hpc_retry", ORCA_FAILED)])
    assert verdict["status"] == "FAIL"


def test_is_pass_and_coerce_status_agree_on_whitespace():
    """t30/F9：两个函数对同一值的规范化必须一致。"""
    assert qc.is_pass("PASS ") is True
    assert qc.coerce_status("PASS ") == "PASS"
    assert qc.is_pass("pass") is False
    assert qc.coerce_status("pass") == "UNKNOWN"


def test_wp2_progress_missing_key_is_not_a_pass():
    """旧代码 `row.get("opt_converged", "true")` 缺键即真；现在必须不通过。"""
    from wp2_progress import _frozen_accepted, _strict

    base = {"status": "computed", "terminated": "true", "imaginary_modes": "0"}
    assert _frozen_accepted(dict(base)) is False
    assert _strict(dict(base)) is False
    # 显式三态才能通过
    assert _frozen_accepted(dict(base, opt_converged="PASS")) is True
    # 历史 marker 派生值仍兼容（否则 45 条冻结腿会被翻成未验证）
    assert _strict(dict(base, opt_converged="true")) is True
    # UNKNOWN 不通过
    assert _strict(dict(base, opt_converged="UNKNOWN")) is False


def test_verify_archive_derivation_is_tristate(tmp_path):
    """没有 Opt 段的日志必须重算成 UNKNOWN，而不是断言失败 false。"""
    sys.path.insert(0, str(REPO / "scripts" / "production" / "release"))
    import verify_archive as va

    derived = va.derive({"cohort": "wp2_production"},
                        {"raw_output_path": ANFREQ_ONLY.encode("utf-8")})
    assert derived["opt_converged"] == "UNKNOWN"

    derived = va.derive({"cohort": "wp2_production"},
                        {"raw_output_path": (ORCA_CONVERGED + ANFREQ_ONLY).encode("utf-8")})
    assert derived["opt_converged"] == "PASS"


def test_verify_archive_keeps_legacy_registration_comparable():
    """登记列仍是 legacy 布尔；三态重算值必须能与它比对，否则会误报回归。"""
    sys.path.insert(0, str(REPO / "scripts" / "production" / "release"))
    import verify_archive as va

    assert va.same_value("true", "PASS", "opt_converged") is True
    assert va.same_value("false", "FAIL", "opt_converged") is True
    assert va.same_value("true", "UNKNOWN", "opt_converged") is False


# ---------------------------------------------------------------------------
# 第四态：ORCA 已 HURRAY，但冻结五判据至少一条未过（2026-11-28）
# ---------------------------------------------------------------------------
WITHIN_FROZEN_TABLE = {
    "energy_change_eh": 1e-8,
    "max_gradient_eh_bohr": 1e-5,
    "rms_gradient_eh_bohr": 1e-6,
    "max_step_bohr": 1e-4,
    "rms_step_bohr": 5e-5,
}


def test_converged_hurray_strict_table_unmet_is_never_a_pass():
    """HURRAY + ΔE 1.05e-6 Eh > 冻结 2e-7 ⇒ 新状态；逐条记录未过项；绝不算通过。"""
    limits = qc.strict_table_thresholds()
    measured = dict(WITHIN_FROZEN_TABLE, energy_change_eh=1.05e-6)
    verdict = qc.evaluate_strict_table(measured)

    assert verdict["status"] == qc.STRICT_TABLE_UNMET
    assert verdict["reason"] == "STRICT_TABLE_ITEM_UNMET"
    assert [item["item"] for item in verdict["unmet"]] == ["energy_change_eh"]
    assert verdict["unmet"][0]["threshold"] == float(limits["TolE_Eh"])
    assert verdict["unmet"][0]["measured"] == 1.05e-6
    assert verdict["unmet"][0]["unit"] == "Eh"
    # 状态与通过性：与 FAIL 同效，不得通过
    assert qc.is_pass(verdict["status"]) is False
    assert qc.coerce_status(qc.STRICT_TABLE_UNMET) == qc.STRICT_TABLE_UNMET
    assert qc.strict_table_flag(verdict["status"]) is True


def test_strict_table_met_passes_and_unmeasured_is_unknown():
    """五项全在阈值内才 PASS；缺项一律 UNKNOWN（不得把 HURRAY 当通过）。"""
    assert qc.evaluate_strict_table(WITHIN_FROZEN_TABLE)["status"] == "PASS"
    assert qc.evaluate_strict_table(WITHIN_FROZEN_TABLE)["reason"] == "STRICT_TABLE_MET"

    partial = qc.evaluate_strict_table({"energy_change_eh": 1e-8})
    assert partial["status"] == "UNKNOWN"
    assert partial["reason"] == "STRICT_TABLE_NOT_EVALUATED"
    assert qc.is_pass(partial["status"]) is False


def test_state_machine_config_and_module_agree_and_only_pass_passes():
    """config 的 states/reason_codes 与模块实现一致；四个状态里只有 PASS 能过验收门。"""
    config = json.loads((REPO / "config" / "qc_state_machine_v1.json").read_text(encoding="utf-8"))
    assert set(config["states"]) == set(qc.STATES)
    assert qc.STRICT_TABLE_UNMET in config["states"]
    for status in qc.STATES:
        assert qc.is_pass(status) is (status == "PASS"), status
    for code in ("HURRAY_STRICT_TABLE_UNMET", "HURRAY_ALL_CRITERIA_MET", "HURRAY_HARD_ITEM_FAILED",
                 "HURRAY_UNMET_OUTSIDE_ALLOWED_SET", "HURRAY_MARKER_MISSING",
                 "HURRAY_FIELDS_MISSING", "THRESHOLD_RELAXED"):
        assert code in config["reason_codes"], code
    # 新状态没有 legacy 投影（不得压回 true/false/空），且有阶段迁移表
    legacy = config["legacy_migration"]["converged_hurray_strict_table_unmet"]
    assert legacy["has_legacy_projection"] is False
    assert legacy["migration_table"], "缺少迁移表"
    # 下游标记规则在位
    assert "strict_table_unmet" in config["consumer_rules"]["downstream_flags"]
    assert "THRESHOLD_SENSITIVE" in config["consumer_rules"]["downstream_flags"]


# ---------------------------------------------------------------------------
# Lead 2026-11-28 四条件判定（HURRAY + 硬项全过 + 未过项 ⊆ {ΔE, MAX step}）
# ---------------------------------------------------------------------------
PILOT_QC = REPO / "outputs/physics_completion/production/wp3_pilot_qc_v1.json"


def _pilot_leg(name):
    if not PILOT_QC.is_file():
        pytest.skip("WP3 pilot QC artifact absent in this checkout")
    payload = json.loads(PILOT_QC.read_text(encoding="utf-8"))
    for leg in payload["legs"]:
        if leg["leg"] == name:
            return json.loads(json.dumps(leg))       # 深拷贝，测试里随便改
    raise AssertionError("leg not found: " + name)


def test_hurray_leg_with_only_energy_change_unmet_is_the_new_state():
    verdict = qc.evaluate_hurray_strict_table(_pilot_leg("DMC_gas_M_opt_freq"))
    assert verdict["status"] == qc.STRICT_TABLE_UNMET
    assert verdict["reason"] == qc.HURRAY_STRICT_TABLE_UNMET
    assert [item["criterion"] for item in verdict["unmet"]] == ["Energy change"]
    assert verdict["unmet"][0]["tolerance"] == 2e-7
    assert verdict["strict_table_unmet_flag"] is True
    assert qc.is_pass(verdict["status"]) is False


def test_hurray_leg_with_gradient_unmet_is_fail():
    leg = _pilot_leg("DMC_gas_M_opt_freq")
    leg["criteria"]["RMS gradient"] = {"value": 2.0e-5, "tolerance": 8e-6, "converged": False}
    verdict = qc.evaluate_hurray_strict_table(leg)
    assert verdict["status"] == "FAIL"
    assert verdict["reason"] == qc.HURRAY_UNMET_OUTSIDE_ALLOWED_SET


def test_hurray_leg_with_hard_item_failure_is_fail():
    leg = _pilot_leg("DMC_gas_M_opt_freq")
    leg["imaginary_modes"] = 2
    verdict = qc.evaluate_hurray_strict_table(leg)
    assert verdict["status"] == "FAIL"
    assert verdict["reason"] == qc.HURRAY_HARD_ITEM_FAILED


def test_hurray_leg_without_run_done_marker_is_fail():
    leg = _pilot_leg("DMC_smd_M_minus_opt_freq")       # pilot 里就是 MaxIter 用尽的那类
    verdict = qc.evaluate_hurray_strict_table(leg)
    assert verdict["status"] == "FAIL"
    assert verdict["reason"] == qc.HURRAY_MARKER_MISSING


def test_hurray_leg_with_relaxed_tolerance_is_fail():
    leg = _pilot_leg("DMC_gas_M_opt_freq")
    leg["criteria"]["Energy change"]["tolerance"] = 2e-6      # 放宽 10 倍
    verdict = qc.evaluate_hurray_strict_table(leg)
    assert verdict["status"] == "FAIL"
    assert verdict["reason"] == qc.THRESHOLD_RELAXED


def test_hurray_leg_with_missing_evidence_is_unknown():
    leg = _pilot_leg("DMC_gas_M_opt_freq")
    leg["gibbs_eh"] = None
    verdict = qc.evaluate_hurray_strict_table(leg)
    assert verdict["status"] == "UNKNOWN"
    assert verdict["reason"] == qc.HURRAY_FIELDS_MISSING
    assert qc.is_pass(verdict["status"]) is False


def test_hurray_leg_with_all_criteria_met_is_pass():
    leg = _pilot_leg("DMC_gas_M_opt_freq")
    leg["criteria"]["Energy change"] = {"value": -1.0e-7, "tolerance": 2e-7, "converged": True}
    verdict = qc.evaluate_hurray_strict_table(leg)
    assert verdict["status"] == "PASS"
    assert verdict["reason"] == qc.HURRAY_ALL_CRITERIA_MET


def test_wp3_pilot_artifact_states_are_reproduced_by_the_evaluator():
    """WP3 已重标的 4 条腿（0 PASS / 2 本状态 / 2 FAIL）必须能被本实现逐条复现。"""
    if not PILOT_QC.is_file():
        pytest.skip("WP3 pilot QC artifact absent in this checkout")
    payload = json.loads(PILOT_QC.read_text(encoding="utf-8"))
    got = {}
    for leg in payload["legs"]:
        got[leg["leg"]] = qc.evaluate_hurray_strict_table(leg)["status"]
    assert got == {leg["leg"]: leg["verdict"] for leg in payload["legs"]}, got
    counts = {}
    for status in got.values():
        counts[status] = counts.get(status, 0) + 1
    assert counts.get(qc.STRICT_TABLE_UNMET, 0) == 2
    assert counts.get("PASS", 0) == 0
    assert counts.get("FAIL", 0) == 2


def _valid_hurray_leg():
    """不依赖生产产物的最小有效输入；变异测试不得靠缺失产物跳过。"""
    limits = qc.strict_table_thresholds()
    return {
        "hurray": True, "optimization_run_done": True, "max_cycle_warning": False,
        "orca_terminated_normally": True, "scf_converged": True,
        "n_atoms": 2, "imaginary_modes": 0, "gibbs_eh": -10.0,
        "connectivity_ok": True, "frequency": {"mode_count": 6},
        "criteria": {name: {"value": 0.0,
                            "tolerance": limits[qc.CRITERIA_THRESHOLD_KEYS[name]],
                            "converged": True} for name in qc.HURRAY_CRITERIA},
    }


def test_strict_table_rejects_invalid_measurements():
    for key in WITHIN_FROZEN_TABLE:
        for bad in (float("nan"), float("inf"), -float("inf"), True, [], {}, "bad", None):
            verdict = qc.evaluate_strict_table(dict(WITHIN_FROZEN_TABLE, **{key: bad}))
            assert verdict["status"] == "UNKNOWN", (key, bad, verdict)


def test_strict_table_rejects_invalid_or_missing_limits():
    for key in qc.strict_table_thresholds():
        for bad in (float("nan"), float("inf"), True, -1, 0, [], "bad", None):
            limits = qc.strict_table_thresholds()
            limits[key] = bad
            assert qc.evaluate_strict_table(WITHIN_FROZEN_TABLE, limits)["status"] == "UNKNOWN"
    assert qc.evaluate_strict_table(WITHIN_FROZEN_TABLE, {})["status"] == "UNKNOWN"


def test_hurray_markers_require_real_booleans():
    for key in ("hurray", "optimization_run_done", "max_cycle_warning",
                "orca_terminated_normally", "scf_converged"):
        for bad in ("false", "true", 0, 1, [], None):
            leg = _valid_hurray_leg()
            leg[key] = bad
            assert qc.evaluate_hurray_strict_table(leg)["status"] == "UNKNOWN", (key, bad)


def test_hurray_leg_with_abnormal_termination_is_fail():
    """t30/F5：异常终止的第四态不得进入 Tier 1。"""
    leg = _valid_hurray_leg()
    leg["orca_terminated_normally"] = False
    verdict = qc.evaluate_hurray_strict_table(leg)
    assert verdict["status"] == "FAIL"
    assert verdict["reason"] == qc.HURRAY_ABNORMAL_TERMINATION


def test_hurray_leg_with_unconverged_scf_is_fail():
    """t30/F5：SCF 未收敛的第四态不得进入 Tier 1。"""
    leg = _valid_hurray_leg()
    leg["scf_converged"] = False
    verdict = qc.evaluate_hurray_strict_table(leg)
    assert verdict["status"] == "FAIL"
    assert verdict["reason"] == qc.HURRAY_SCF_NOT_CONVERGED


def test_hurray_leg_with_missing_termination_or_scf_is_unknown():
    for key in ("orca_terminated_normally", "scf_converged"):
        leg = _valid_hurray_leg()
        leg.pop(key)
        verdict = qc.evaluate_hurray_strict_table(leg)
        assert verdict["status"] == "UNKNOWN", key
        assert verdict["reason"] == qc.HURRAY_FIELDS_MISSING


def test_hurray_rejects_invalid_thermochemistry_and_counts():
    for key, bad_values in {
        "gibbs_eh": (float("nan"), float("inf"), True, [], "bad"),
        "n_atoms": (0, -2, 2.1, float("nan"), True, []),
        "imaginary_modes": (-1, 0.5, float("nan"), False, []),
    }.items():
        for bad in bad_values:
            leg = _valid_hurray_leg()
            leg[key] = bad
            assert qc.evaluate_hurray_strict_table(leg)["status"] == "UNKNOWN", (key, bad)
    for bad in (-6, 6.1, float("inf"), True, []):
        leg = _valid_hurray_leg()
        leg["frequency"]["mode_count"] = bad
        assert qc.evaluate_hurray_strict_table(leg)["status"] == "UNKNOWN", bad


def test_hurray_rejects_invalid_or_missing_criterion_values():
    for name in qc.HURRAY_CRITERIA:
        for bad in (float("nan"), float("inf"), True, [], {}, "bad", None):
            leg = _valid_hurray_leg()
            leg["criteria"][name]["value"] = bad
            assert qc.evaluate_hurray_strict_table(leg)["status"] == "UNKNOWN", (name, bad)
        leg = _valid_hurray_leg()
        del leg["criteria"][name]["value"]
        assert qc.evaluate_hurray_strict_table(leg)["status"] == "UNKNOWN"


def test_hurray_rejects_invalid_reported_and_frozen_tolerances():
    for name in qc.HURRAY_CRITERIA:
        for bad in (float("nan"), float("inf"), True, -1, 0, [], "bad", None):
            leg = _valid_hurray_leg()
            leg["criteria"][name]["tolerance"] = bad
            assert qc.evaluate_hurray_strict_table(leg)["status"] != "PASS", (name, bad)
            limits = qc.strict_table_thresholds()
            limits[qc.CRITERIA_THRESHOLD_KEYS[name]] = bad
            assert qc.evaluate_hurray_strict_table(_valid_hurray_leg(), limits)["status"] != "PASS"
    assert qc.evaluate_hurray_strict_table(_valid_hurray_leg(), {})["status"] != "PASS"


def test_hurray_preserves_hard_failures_and_allowed_unmet_state():
    for key, value in (("connectivity_ok", False), ("imaginary_modes", 1)):
        leg = _valid_hurray_leg()
        leg[key] = value
        assert qc.evaluate_hurray_strict_table(leg)["status"] == "FAIL"
    leg = _valid_hurray_leg()
    assert qc.evaluate_hurray_strict_table(leg)["status"] == "PASS"
    leg["criteria"]["Energy change"]["value"] = 1e-6
    assert qc.evaluate_hurray_strict_table(leg)["status"] == qc.STRICT_TABLE_UNMET
    leg["criteria"]["RMS gradient"]["value"] = 1e-3
    assert qc.evaluate_hurray_strict_table(leg)["status"] == "FAIL"
