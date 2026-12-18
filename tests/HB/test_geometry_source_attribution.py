# -*- coding: utf-8 -*-
"""几何来源归属（t14 第 1 项续篇）的回归测试。

钉住的是**证据链**而不是数字美观：60 腿的标签几何都能归属到一份真实 Opt 日志，
且那条链的每一环都被几何坐标验证过（不是文件名配对）。任何一环退化都要红。
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import pytest

REPO_ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
sys.path.insert(0, str(REPO_ROOT / "scripts" / "production" / "validation"))

import build_geometry_source_attribution as attrib  # noqa: E402

OUT = REPO_ROOT / "config" / "geometry_source_attribution_v1.json"
RECON = REPO_ROOT / "config" / "geometry_provenance_reconciliation_v1.json"


def _payload():
    if not OUT.is_file():
        pytest.skip("run build_geometry_source_attribution.py first")
    return json.loads(OUT.read_text(encoding="utf-8"))


def test_every_leg_has_a_superseded_opt_log_with_a_converged_marker():
    p = _payload()
    s = p["summary"]
    assert s["n_legs"] == 60
    assert s["superseded_opt_log_present"] == 60
    assert s["superseded_opt_log_with_converged_marker"] == 60


def test_the_two_stage_chain_closes_at_both_ends():
    """终点：superseded 末几何 == 标签几何；起点：superseded 首几何 == 腿 geom.xyz。

    只闭合一端不算归属——这正是把"在同一目录里找到一份日志"当成"产出该几何"的错误。
    """
    p = _payload()
    s = p["summary"]
    assert s["superseded_final_equals_label_within_tol"] == 60
    assert s["superseded_first_equals_start_within_tol"] == 60
    for leg in p["legs"]:
        assert leg["compare_sup_final_vs_label"]["rmsd_best"] <= attrib.RMSD_SAME_STRUCTURE
        assert leg["compare_sup_first_vs_start"]["rmsd_best"] <= attrib.RMSD_SAME_STRUCTURE
        assert leg["label_geometry_attributable"] is True


def test_the_level_echo_matches_the_input_file():
    """日志回显的 `!` 行必须等于输入文件的 `!` 行（否则级别归属不可信）。"""
    p = _payload()
    assert p["summary"]["level_keyword_matches_input"] == 60


def test_protocol_tier_census_is_58_legacy_plus_2_frozen():
    """t13/t3 的口径必须与本文件一致：58 TightOpt + 2 VeryTightOpt。"""
    p = _payload()
    assert p["summary"]["level_tokens"] == {"TightOpt": 58, "VeryTightOpt": 2}
    assert p["summary"]["protocol_tiers"] == {"LEGACY_PILOT": 58, "FROZEN_STANDARD": 2}


def test_the_tmp_limplus_exception_is_reported_not_silently_dropped():
    """TMP|LiM_plus 的规范 AnFreq 起点既不是 geom.xyz 也不是标签几何——必须显式列出。"""
    p = _payload()
    assert p["summary"]["exceptions"] == ["TMP|LiM_plus"]
    leg = next(r for r in p["legs"] if r["leg"] == "TMP|LiM_plus")
    assert leg["compare_canon_first_vs_label"]["verdict"] not in (
        "IDENTICAL", "SAME_STRUCTURE_NUMERICAL_DIFF")


def test_t13_crosswalk_maps_by_name_and_state_not_by_mol_id():
    """t13 的 record_id 是 mol_id|state；用错键会让 upgrades 静默变成 0。"""
    p = _payload()
    assert p["summary"]["t13_rows"] == 48
    assert p["summary"]["t13_upgrades_proposed"] == 48
    assert all(c["proposed"] == "UPGRADE_TO_ATTRIBUTABLE" for c in p["crosswalk"])
    assert all(c["measured_sup_final_vs_label_rmsd"] is not None for c in p["crosswalk"])


def test_reconciliation_points_at_this_artifact_with_its_hash():
    """对账件里的摘要必须指向本文件且哈希一致（两件不能各说各话）。"""
    if not RECON.is_file():
        pytest.skip("run build_geometry_provenance_reconciliation.py first")
    recon = json.loads(RECON.read_text(encoding="utf-8"))
    related = recon["related_attribution"]
    assert related["status"] == "built"
    assert related["schema"] == attrib.SCHEMA
    assert related["sha256"] == attrib.sha256_file(OUT)
    assert related["digest"]["n_legs"] == 60
