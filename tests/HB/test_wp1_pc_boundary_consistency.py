# -*- coding: utf-8 -*-
"""t28 / t24-F1 回归：WP1 PC 边界裁决必须"method 闭合但 geometry 未估 ⇒ 仍 unresolved"。

背景：t24 审计的 HIGH 级 F1——`pc_method_band.csv/json` 曾写 `boundary_verdict=DECIDABLE`，
与 Lead 2026-11-26 裁决（docs/67 §9.1）、`audit_registry.pc_boundary_status.status`（method 闭合、
geometry 未估 ⇒ 仍 UNRESOLVED）矛盾，且 registry 内部自相矛盾。

本测试守三件事：
1. `pc_method_band` 的 verdict 必须是 `UNRESOLVED_METHOD_CLOSED_GEOMETRY_UNESTIMATED`，
   不得回到 `DECIDABLE`；
2. registry 里嵌的那份 `pc_method_band` 必须与文件一致（重跑 assemble_evidence 的必要性）；
3. registry 的 `pc_boundary_status` 两轴必须与 verdict 语义一致：method=closed、geometry 未估。
"""
import csv
import json
import sys
from pathlib import Path

import pytest

REPO = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
AUDIT = REPO / "outputs" / "physics_completion" / "method_audit" / "wp1_audit_2026"
PC_CSV = AUDIT / "pc_method_band" / "pc_method_band.csv"
PC_JSON = AUDIT / "pc_method_band" / "pc_method_band.json"
REGISTRY = AUDIT / "audit_registry.json"
SUMS = AUDIT / "SHA256SUMS.txt"

EXPECTED_VERDICT = "UNRESOLVED_METHOD_CLOSED_GEOMETRY_UNESTIMATED"

pytestmark = pytest.mark.skipif(not AUDIT.is_dir(),
                                reason="WP1 audit evidence layer is absent in this checkout")


def _json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def test_pc_method_band_verdict_is_unresolved_not_decidable():
    csv_row = next(csv.DictReader(PC_CSV.open(encoding="utf-8", newline="")))
    payload = _json(PC_JSON)
    assert csv_row["boundary_verdict"] == EXPECTED_VERDICT
    assert payload["boundary_verdict"] == EXPECTED_VERDICT
    assert "DECIDABLE" not in payload["boundary_verdict"]
    # 方法轴确实闭合（数字必须还在），reason 必须说明 geometry 轴未估
    assert payload["max_measured_d_coord_band_ev"] == pytest.approx(0.008884, abs=1e-9)
    assert payload["top34_boundary_gap_ev"] == pytest.approx(0.194, abs=1e-12)
    assert payload["max_measured_d_coord_band_ev"] < payload["top34_boundary_gap_ev"]
    assert "geometry 轴未估" in payload["boundary_reason"]


def test_registry_embeds_the_same_verdict_as_the_files():
    registry = _json(REGISTRY)
    payload = _json(PC_JSON)
    assert registry["pc_method_band"]["boundary_verdict"] == payload["boundary_verdict"]
    assert registry["pc_method_band"]["boundary_reason"] == payload["boundary_reason"]


def test_registry_boundary_axes_agree_with_the_verdict_semantics():
    registry = _json(REGISTRY)
    status = registry["pc_boundary_status"]
    assert status["method_axis"]["status"] == "closed"
    assert status["geometry_axis"]["status"] == "not estimated"
    # method 闭合 + geometry 未估 不得读成 DECIDABLE
    assert "DECIDABLE" not in registry["pc_method_band"]["boundary_verdict"]
    assert "UNRESOLVED" in status["status"]


def test_sha256sums_covers_the_corrected_files():
    lines = [line for line in SUMS.read_text(encoding="utf-8").splitlines() if line.strip()]
    entries = {line.split("  ", 1)[1]: line.split("  ", 1)[0] for line in lines}
    assert "pc_method_band/pc_method_band.csv" in entries
    assert "pc_method_band/pc_method_band.json" in entries
    assert "audit_registry.json" in entries
    # 34 条（33 个复制文件 + registry）
    assert len(entries) == 34
    # pin 不能是修正前的旧哈希
    assert entries["pc_method_band/pc_method_band.json"] != (
        "6fef80fbb6628d64f513cc6f3a54f5e87aa9fd59c1ef0227828f756efaf9a4bf")
