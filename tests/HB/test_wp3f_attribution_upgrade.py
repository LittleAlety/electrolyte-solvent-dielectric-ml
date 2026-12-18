# -*- coding: utf-8 -*-
"""t22 回归测试：t13 的 `producer_opt_evidence.csv` 升级是否**可审计**。

钉四件事：
1. 升级后的 tier 是 `RECOVERABLE_FROM_PRODUCER_LOG` 且 `attributable=yes`（48/48）；
2. t13 的旧档位仍在 `t13_previous_tier` 里且分布是 **44 PARTIAL / 4 UNRECOVERABLE**
   （升级可逐行审计，不是把证据洗掉）；
3. 归属四条件逐行成立：生产者在 `superseded_numfreq/`、含收敛声明、`!` 行一致、双向 rmsd 闭合；
4. 例外**恰好**一条 `C17|LiM_plus`（规范 AnFreq 输入与标签几何 1.48 Å），且 summary 里
   同时登记了 DEC 的来源区分与 headline。

产物缺失时 skip（先跑 builder）。
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

import pytest

REPO_ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
PROD = REPO_ROOT / "outputs" / "physics_completion" / "production"
CSV_PATH = PROD / "producer_opt_evidence.csv"
SUMMARY_PATH = PROD / "wp3f_summary.json"

SAME = ("IDENTICAL", "SAME_STRUCTURE_NUMERICAL_DIFF")


def _rows():
    if not CSV_PATH.is_file():
        pytest.skip("run build_wp3f_geometry_backfill.py first")
    with CSV_PATH.open(encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def _summary():
    if not SUMMARY_PATH.is_file():
        pytest.skip("run build_wp3f_geometry_backfill.py first")
    return json.loads(SUMMARY_PATH.read_text(encoding="utf-8"))


def test_every_row_is_upgraded_and_attributable():
    rows = _rows()
    assert len(rows) == 48
    for row in rows:
        assert row["recoverability_tier"] == "RECOVERABLE_FROM_PRODUCER_LOG", row["record_id"]
        assert row["attributable"] == "yes", row["record_id"]


def test_the_previous_t3_tiers_survive_as_an_auditable_column():
    rows = _rows()
    previous = [r["t13_previous_tier"] for r in rows]
    assert previous.count("PARTIAL") == 44
    assert previous.count("UNRECOVERABLE") == 4


def test_the_producer_is_the_superseded_opt_log_with_four_closures():
    for row in _rows():
        assert "superseded_numfreq/" in row["producer_log"], row["record_id"]
        assert row["producer_log_stage"] == "LABEL_GEOMETRY_SUPERSEDED_OPT"
        assert row["producer_converged_marker"] == "yes", row["record_id"]
        assert row["log_input_keyword_matches"] == "yes", row["record_id"]
        assert row["sup_final_vs_label_verdict"] in SAME, row["record_id"]
        assert row["sup_first_vs_start_verdict"] in SAME, row["record_id"]
        # 五项数值必须来自生产者日志（存在即非空）
        for column in ("energy_change_eh", "max_gradient_eh_bohr", "rms_gradient_eh_bohr",
                       "max_step_bohr", "rms_step_bohr"):
            assert row[column] != "", (row["record_id"], column)


def test_the_source_split_is_reclassified_as_a_stage_mismatch():
    rows = _rows()
    splits = {r["record_id"]: r["source_split_classification"] for r in rows}
    assert sum(1 for v in splits.values() if v == "STAGE_MISMATCH_START_VS_LABEL") == 44
    # DEC 没有 week4 日志（不在 week4 的 12 分子子集里）⇒ 记 SINGLE_STAGE_OR_UNKNOWN
    assert {v for k, v in splits.items() if k.startswith("C03|")} == {"SINGLE_STAGE_OR_UNKNOWN"}
    # 旧 token 不再作为 flag 出现
    for row in rows:
        assert "LOG_INPUT_SOURCE_SPLIT" not in row["level_flags"].split(";"), row["record_id"]


def test_exactly_one_exception_and_it_is_tmp_limplus():
    rows = _rows()
    exceptions = [r for r in rows if r["exception"]]
    assert [r["record_id"] for r in exceptions] == ["C17|LiM_plus"]
    row = exceptions[0]
    assert float(row["canonical_anfreq_input_vs_label_rmsd"]) > 1.0
    # 例外只在规范 AnFreq 输入；标签阶段本身仍闭合
    assert row["sup_final_vs_label_verdict"] in SAME
    assert row["attributable"] == "yes"


def test_the_level_verdict_did_not_change():
    rows = _rows()
    assert all(r["protocol_tier"] == "LEGACY_PILOT" for r in rows)
    assert all("OPT_TIER_MISMATCH" in r["level_flags"].split(";") for r in rows)
    assert sum(1 for r in rows if "BASIS_MISMATCH" in r["level_flags"].split(";")) == 12


def test_the_documented_json_paths_all_resolve():
    """下游按报告 §8.10 的路径取数必须取到东西——少写一层 `producer_opt_evidence` 就是 null。

    这条是 Lead 2026-11-26 的实测反馈：他按顶层 `summary.exceptions` 取到 None，
    按嵌套才取到。路径写错不会报错，只会静默取空，所以用测试钉住。
    """
    root = _summary()
    block = root["producer_opt_evidence"]
    paths = block["json_paths"]
    assert paths["note"], "json_paths 必须带说明"
    for name, path in paths.items():
        if name == "note":
            continue
        node = root
        for part in path.split("."):
            assert isinstance(node, dict) and part in node, (name, path)
            node = node[part]
        assert node is not None and node != "", (name, path)
    # 顶层确实没有这两个键（报告明确说了），防止将来有人"顺手"提到顶层造成双份真相
    assert "exceptions" not in root
    assert "dec_source_distinction" not in root


def test_the_summary_headline_and_caveats_are_registered():
    summary = _summary()
    block = summary["producer_opt_evidence"]
    assert block["tiers"] == {"RECOVERABLE_FROM_PRODUCER_LOG": 48}
    assert block["t13_previous_tiers"] == {"PARTIAL": 44, "UNRECOVERABLE": 4}
    assert block["attributable_count"] == 48
    assert "60/60" in block["headline"]
    assert "RECOVERABLE_FROM_PRODUCER_LOG" in block["headline"]
    assert "TMP|LiM_plus" in block["headline"]
    assert [e["record_id"] for e in block["exceptions"]] == ["C17|LiM_plus"]
    assert "exceptions" in block and block["exceptions"][0]["possible_causes"]
    # DEC 的来源区分必须写清（SMD 生产腿 vs pilot12 free-state）
    dec = block["dec_source_distinction"]
    assert "pilot12" in json.dumps(dec, ensure_ascii=False)
    assert "SMD" in json.dumps(dec, ensure_ascii=False)
    # 表外 12 条也要验过，否则"60/60"是空话
    outside = block["legs_outside_table"]
    assert outside["checked"] == 12 and len(outside["verified"]) == 12 and not outside["failed"]
