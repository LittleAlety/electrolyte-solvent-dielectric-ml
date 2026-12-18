# -*- coding: utf-8 -*-
"""build_wp3_pilot_qc 的单元测试：解析、连通性、fail-closed 判定。

用合成文本钉住解析口径，不依赖集群产物；真实产物的一致性由 build_wp3_pilot_qc.py --check 覆盖。
"""

from __future__ import annotations

import importlib.util
from pathlib import Path

import pytest

REPO = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
SCRIPT = REPO / "scripts" / "production" / "wp3" / "build_wp3_pilot_qc.py"


@pytest.fixture(scope="module")
def qc():
    spec = importlib.util.spec_from_file_location("wp3_pilot_qc", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


SYNTHETIC = """
          ----------------------|Geometry convergence|-------------------------
          Item                value                   Tolerance       Converged
          ---------------------------------------------------------------------
          Energy change       0.0000090000            0.0000002000      NO
          RMS gradient        0.0000020000            0.0000080000      YES
          MAX gradient        0.0000090000            0.0000300000      YES
          RMS step            0.0000900000            0.0001000000      YES
          MAX step            0.0001900000            0.0002000000      YES
          ---------------------------------------------------------------------
*** OPTIMIZATION RUN DONE ***
"""


def test_last_convergence_block_wins(qc) -> None:
    second = SYNTHETIC.replace("0.0000090000", "0.0000001000").replace("      NO", "     YES")
    text = SYNTHETIC + second  # 第二块（最后一块）全 YES
    criteria = qc.last_convergence(text)
    assert list(criteria) == ["Energy change", "RMS gradient", "MAX gradient", "RMS step", "MAX step"]
    assert criteria["Energy change"]["value"] == pytest.approx(1e-7)
    assert criteria["Energy change"]["converged"] is True
    assert qc.last_convergence(SYNTHETIC)["Energy change"]["converged"] is False


def test_modes_counts_and_lowest(qc, tmp_path) -> None:
    lines = ["VIBRATIONAL FREQUENCIES", "-----------------------"]
    lines += ["   %d:      0.00 cm**-1" % i for i in range(6)]
    lines += ["   %d:    120.67 cm**-1" % i for i in range(6, 9)]
    text = "\n".join(lines)
    result = qc.modes(text)
    assert result["block_present"] is True
    assert result["mode_count"] == 9
    assert result["lowest_nonzero_cm1"] == pytest.approx(120.67)
    assert qc.modes("no frequencies here")["block_present"] is False


def test_connectivity_keeps_bonds_and_fragments(qc, tmp_path) -> None:
    water = [("O", 0.0, 0.0, 0.0), ("H", 0.0, 0.757, 0.586), ("H", 0.0, -0.757, 0.586)]
    bonds, fragments = qc.connectivity(water)
    assert len(bonds) == 2 and fragments == 1
    # 拉开一个 H 到 3 Å -> 断一根键、分成两段
    broken = [water[0], ("H", 0.0, 3.0, 0.0), water[2]]
    bonds2, fragments2 = qc.connectivity(broken)
    assert len(bonds2) == 1 and fragments2 == 2


def test_parse_xyz_accepts_both_layouts(qc, tmp_path) -> None:
    with_header = tmp_path / "with.xyz"
    with_header.write_text("2\ncomment\nH 0.0 0.0 0.0\nH 0.0 0.0 0.74\n", encoding="utf-8")
    without_header = tmp_path / "without.xyz"
    without_header.write_text("H 0.0 0.0 0.0\nH 0.0 0.0 0.74\n", encoding="utf-8")
    assert qc.parse_xyz(with_header) == qc.parse_xyz(without_header)


def test_hms_to_hours(qc) -> None:
    assert qc.hms_to_hours("00:16:51") == pytest.approx(0.280833, abs=1e-5)
    assert qc.hms_to_hours("1-00:00:00") == pytest.approx(24.0)


def _passing_record(qc):
    return {
        "orca_terminated_normally": True,
        "optimization_run_done": True,
        "hurray": True,
        "max_cycle_warning": False,
        "criteria": {name: {"value": tol / 2, "tolerance": tol, "converged": True}
                     for name, tol in qc.THRESHOLDS.items()},
        "frequency": {"block_present": True, "mode_count": 36, "lowest_nonzero_cm1": 120.0,
                      "imaginary_cm1": [], "n_imaginary": 0},
        "n_atoms": 12,
        "cpscf_failure": False,
        "gibbs_eh": -343.78,
        "connectivity_ok": True,
    }


def test_verdict_pass_requires_everything(qc) -> None:
    state, reason, failures, unmet = qc.verdict(_passing_record(qc))
    assert state == "PASS" and reason == "PASS" and not failures and not unmet


def test_verdict_hurray_absorbs_only_energy_change_and_max_step(qc) -> None:
    """Lead 2026-11-28：HURRAY + 硬项全过时，ΔE/MAX step 可吸收为条件态，其它一律 FAIL。"""

    record = _passing_record(qc)
    record["criteria"]["Energy change"] = {"value": 1e-6, "tolerance": 2e-7, "converged": False}
    state, reason, failures, unmet = qc.verdict(record)
    assert state == "CONVERGED_HURRAY_STRICT_TABLE_UNMET"
    assert reason == "HURRAY_STRICT_TABLE_UNMET"
    assert not failures
    assert [item["criterion"] for item in unmet] == ["Energy change"]

    both = _passing_record(qc)
    both["criteria"]["Energy change"] = {"value": 7e-6, "tolerance": 2e-7, "converged": False}
    both["criteria"]["MAX step"] = {"value": 3e-4, "tolerance": 2e-4, "converged": False}
    assert qc.verdict(both)[0] == "CONVERGED_HURRAY_STRICT_TABLE_UNMET"

    # 梯度类未过不能被吸收
    grad = _passing_record(qc)
    grad["criteria"]["MAX gradient"] = {"value": 5e-5, "tolerance": 3e-5, "converged": False}
    state, reason, failures, _ = qc.verdict(grad)
    assert state == "FAIL" and "MAX gradient" in failures[0]

    # 没有 HURRAY 就不能吸收
    no_hurray = _passing_record(qc)
    no_hurray["hurray"] = False
    no_hurray["criteria"]["Energy change"] = {"value": 1e-6, "tolerance": 2e-7, "converged": False}
    assert qc.verdict(no_hurray)[0] == "FAIL"


def test_verdict_is_fail_closed(qc) -> None:
    for mutate, needle in (
        (lambda r: r.__setitem__("optimization_run_done", False), "OPTIMIZATION RUN DONE"),
        (lambda r: r["frequency"].__setitem__("n_imaginary", 1), "虚频"),
        (lambda r: r.__setitem__("gibbs_eh", None), "热化学"),
        (lambda r: r.__setitem__("connectivity_ok", False), "连通性"),
        (lambda r: r["frequency"].__setitem__("mode_count", 30), "3N"),
        (lambda r: r.__setitem__("max_cycle_warning", True), "上限"),
    ):
        broken = _passing_record(qc)
        mutate(broken)
        state, _, failures, _ = qc.verdict(broken)
        assert state == "FAIL", (needle, state)
        assert any(needle in failure for failure in failures), (needle, failures)


def test_modes_reads_the_frequency_table_not_the_perturbation_counter(qc) -> None:
    """ORCA 的 imaginary perturbations 行可能印 0，但频率表里有负频（2026-11-28 实测）。"""

    lines = ["VIBRATIONAL FREQUENCIES"]
    lines += ["   %d:      0.00 cm**-1" % i for i in range(6)]
    lines += ["   6:     -41.02 cm**-1  ***imaginary mode***"]
    lines += ["   7:     120.67 cm**-1" for _ in range(1)]
    result = qc.modes("\n".join(lines))
    assert result["mode_count"] == 8
    assert result["n_imaginary"] == 1
    assert result["imaginary_cm1"] == [pytest.approx(-41.02)]
    assert result["lowest_nonzero_cm1"] == pytest.approx(120.67)


def test_verdict_fails_on_imaginary_mode_from_table(qc) -> None:
    record = _passing_record(qc)
    record["frequency"] = {"block_present": True, "mode_count": 36, "lowest_nonzero_cm1": 100.0,
                           "imaginary_cm1": [-41.02], "n_imaginary": 1}
    record["imaginary_modes"] = 1
    state, _, failures, _ = qc.verdict(record)
    assert state == "FAIL"
    assert any("虚频" in failure for failure in failures)


def test_verdict_flags_cpscf_failure(qc) -> None:
    record = _passing_record(qc)
    record["cpscf_failure"] = True
    state, reason, failures, _ = qc.verdict(record)
    assert state == "FAIL"
    assert any("CP-SCF" in failure for failure in failures)
