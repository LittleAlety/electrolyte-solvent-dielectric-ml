# -*- coding: utf-8 -*-
"""t18-A 回归测试：C17|LiM_plus 的 `li_o_ang` 必须来自几何，不能写回常量 1.769。

背景：旧账本把这个格子硬编码成 1.769 Å（来自被取代的失败 NumFreq 腿，单齿 P=O）。
主/rescue 几何 `work/wp2prod/TMP/LiM_plus/anfreq_rescue/geom.xyz`（sha 0fa42c38…）的
Li–O 是 1.987573 / 1.996320 Å ⇒ 3 位小数 1.988。

这三条断言一起把"常量回退"钉死：
1. 派生函数跟着**输入**走（O:2.1;O:2.2 -> 2.100），不是跟着字面量走；
2. 生成器里该腿的值来自几何、且不等于旧常量；
3. 派生的 1.988 与旧 1.769 在 2.45 Å 阈值同侧 ⇒ `identity_label` 不变（迁移零标签变化）。
"""
from __future__ import annotations

import csv
import importlib.util
import re
import sys
from pathlib import Path

import pytest

REPO = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
GENERATOR = REPO / "scripts" / "build_physics_completion_batch.py"
RESCUE_GEOMETRY = REPO / "work/wp2prod/TMP/LiM_plus/anfreq_rescue/geom.xyz"


def _load_generator():
    spec = importlib.util.spec_from_file_location("build_physics_completion_batch_t18", GENERATOR)
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


module = _load_generator()


def test_donor_contacts_function_follows_its_input():
    """构造 donors=O:2.1;O:2.2 ⇒ 2.100。若有人把派生写回常量，这条会立刻红。"""
    assert module.li_o_min_from_donor_contacts("O:2.1;O:2.2") == "2.100"
    assert module.li_o_min_from_donor_contacts("N:1.9000;O:2.4000") == "1.900"
    assert module.li_o_min_from_donor_contacts("O:1.9876;O:1.9963") == "1.988"


@pytest.mark.parametrize("contacts", ["", "S:1.8", "O:not-a-number", "garbage"])
def test_donor_contacts_fail_closed(contacts):
    """无可用 O/N 给体时必须返回空串（fail-closed），不得回退任何常量。"""
    assert module.li_o_min_from_donor_contacts(contacts) == ""


def test_missing_geometry_fails_closed_end_to_end(tmp_path):
    """几何不存在 ⇒ 整条派生链返回 ""（而不是抛异常、更不是回退 1.769）。"""
    missing = tmp_path / "does_not_exist.xyz"
    assert module.li_o_contacts_from_geometry(missing) == ""
    assert module.li_o_min_from_donor_contacts(
        module.li_o_contacts_from_geometry(missing)) == ""


def test_c17_value_comes_from_geometry_not_a_literal():
    row = [r for r in module.WP2_PRODUCTION_LEDGER if r["record_id"] == "C17|LiM_plus"]
    assert len(row) == 1
    value = row[0]["li_o_ang"]
    assert value == "1.988", value
    assert value != "1.769", "旧常量又回来了"
    # 该腿确实登记了派生几何，且就是 t5 定位的那份
    assert module.DERIVED_LI_O_GEOMETRY["C17|LiM_plus"].endswith("anfreq_rescue/geom.xyz")


def test_geometry_parser_reproduces_the_two_li_o_contacts():
    """几何解析必须给出 1.9876 / 1.9963 这两个接触（读不到 work/ 时按仓库惯例 skip）。"""
    if not RESCUE_GEOMETRY.is_file():
        pytest.skip("machine-local work/ evidence layer is absent in this checkout")
    contacts = module.li_o_contacts_from_geometry(RESCUE_GEOMETRY)
    distances = sorted(float(part.split(":")[1]) for part in contacts.split(";") if part.startswith("O:"))
    assert distances[0] == pytest.approx(1.9876, abs=5e-4)
    assert distances[1] == pytest.approx(1.9963, abs=5e-4)


@pytest.mark.parametrize("state", ["LiM_plus", "LiM_2plus"])
def test_identity_label_is_invariant_across_the_migration(state):
    """1.769 与 1.988 都在 2.45 Å 同侧 ⇒ identity_label 必须相同。"""
    before = module._wp2_production_identity(state, "1.769")
    after = module._wp2_production_identity(state, "1.988")
    assert before == after == "bound"


def test_c17_li_o_ang_is_only_written_through_the_derived_geometry():
    """守卫（2026-11-28）：该格只能由 DERIVED_LI_O_GEOMETRY 派生写入。

    三层都钉住，任何一层被"复制旧代码"破坏都会红：
    1. 生成器源码里那条记录的字面量必须是空的，且不得出现 1.769；
    2. 派生登记表只能有这个位置，且指向 t5 定位的 rescue 几何；
    3. 生产表 `production_qc.csv` 里该格必须等于从该几何复算出来的值。
    """
    source = GENERATOR.read_text(encoding="utf-8")
    lines = source.splitlines()
    # 只看 WP2_PRODUCTION_LEDGER 这一段：同样 id 在 PILOT_LI_STATE_ENERGIES 里也有
    # 一条（那是 pilot 量，不是生产账本），不能混为一谈
    start = next(i for i, line in enumerate(lines) if line.startswith("WP2_PRODUCTION_LEDGER = ["))
    end = next(i for i in range(start, len(lines)) if lines[i].strip() == "]")
    ledger_lines = [line for line in lines[start:end]
                    if '"record_id": "C17|LiM_plus"' in line]
    assert len(ledger_lines) == 1, "账本里 C17|LiM_plus 记录数 = %d" % len(ledger_lines)
    literal = re.search(r'"li_o_ang": "([^"]*)"', ledger_lines[0])
    assert literal is not None, "记录里没有 li_o_ang 字段"
    assert literal.group(1) == "", "C17|LiM_plus 的 li_o_ang 又被写成了字面量"
    assert "1.769" not in ledger_lines[0], "旧常量 1.769 回到了账本记录里"

    assert set(module.DERIVED_LI_O_GEOMETRY) == {"C17|LiM_plus"}
    assert module.DERIVED_LI_O_GEOMETRY["C17|LiM_plus"].endswith("anfreq_rescue/geom.xyz")

    derived = module.li_o_min_from_donor_contacts(
        module.li_o_contacts_from_geometry(RESCUE_GEOMETRY))
    if not derived:
        pytest.skip("machine-local work/ evidence layer is absent in this checkout")
    assert derived == "1.988"

    qc_csv = REPO / "outputs/physics_completion/free_states/production_qc.csv"
    with qc_csv.open(encoding="utf-8-sig", newline="") as handle:
        rows = {row["record_id"]: row for row in csv.DictReader(handle)}
    assert rows["C17|LiM_plus"]["li_o_ang"] == derived, "生产表的值与该几何的派生值不一致"
