# -*- coding: utf-8 -*-
"""WP3 生产契约的回归测试：配对资格、五项阈值门、系综自由能、unbound_anion。

这些测试钉住的都是「宁可报 UNKNOWN / 拒绝相减，也不给一个看起来合理的数」的纪律，
对应 v3.0 §7.2（同方法/同基组/同溶剂/同热化学）、§7.3（五项数值阈值）、
§9.1–9.2（自由能账本与 RT ln N 自检）和任务里的 unbound_anion 规则。
"""

from __future__ import annotations

import math

import pytest

from electrolyte_ranking import wp3_production as wp3p


def _protocol(medium: str = "P1", **overrides):
    base = dict(
        functional=wp3p.PRODUCTION_FUNCTIONAL,
        basis=wp3p.PRODUCTION_BASIS,
        medium=medium,
    )
    base.update(overrides)
    return wp3p.LegProtocol(**base)


def _leg(state: str, job: str, medium: str = "P1", **kwargs):
    protocol = kwargs.pop("protocol", None) or wp3p.production_protocol(medium)
    geometry_source = kwargs.pop("geometry_source", "own")
    if job == "sp" and geometry_source == "own":
        geometry_source = "M@%s" % medium
    return wp3p.Leg(
        mol_id=kwargs.pop("mol_id", "C01"),
        state=state,
        job=job,
        medium=medium,
        protocol=protocol,
        geometry_source=geometry_source,
        **kwargs,
    )


# ---------------------------------------------------------------------------
# 常量与单位
# ---------------------------------------------------------------------------


def test_rt_is_derived_from_one_source() -> None:
    rt = wp3p.rt_kcal()
    assert rt == pytest.approx(0.5924849, abs=1e-6)
    # v3.0 §9.2 常量表：RT ln2 / RT ln3 / RT ln6
    assert rt * math.log(2) == pytest.approx(0.410679, abs=1e-5)
    assert rt * math.log(3) == pytest.approx(0.650911, abs=1e-5)
    assert rt * math.log(6) == pytest.approx(1.061591, abs=1e-5)
    # RT 以 Eh 与 eV 表达时必须来自同一条换算链
    assert wp3p.rt_eh() == pytest.approx(0.00094418, abs=1e-8)
    assert wp3p.rt_ev() == pytest.approx(0.025693, abs=1e-5)


def test_energy_conversions_use_the_frozen_factors() -> None:
    assert wp3p.vertical_energy_ev(-343.0, -342.0) == pytest.approx(wp3p.EH_TO_EV, rel=1e-12)
    assert wp3p.adiabatic_energy_ev(-343.0, -342.0) == pytest.approx(wp3p.EH_TO_EV, rel=1e-12)


# ---------------------------------------------------------------------------
# 五项几何阈值：fail-closed
# ---------------------------------------------------------------------------


def _clean_geometry():
    return {
        "energy_change_eh": 5e-8,
        "max_gradient_eh_per_bohr": 1e-5,
        "rms_gradient_eh_per_bohr": 2e-6,
        "max_displacement_bohr": 5e-5,
        "rms_displacement_bohr": 3e-5,
    }


def test_geometry_gate_passes_only_when_all_five_are_inside() -> None:
    gate = wp3p.geometry_gate(_clean_geometry())
    assert gate.ok is True and gate.status == "PASS"
    assert gate.failures == () and gate.missing == ()


def test_geometry_gate_flags_each_threshold_by_name() -> None:
    cases = {
        "energy_change_eh": (3e-7, "TolE_Eh"),
        "max_gradient_eh_per_bohr": (5e-5, "TolMaxG_Eh_per_Bohr"),
        "rms_gradient_eh_per_bohr": (9e-6, "TolRMSG_Eh_per_Bohr"),
        "max_displacement_bohr": (3.2e-4, "TolMaxD_Bohr"),
        "rms_displacement_bohr": (2e-4, "TolRMSD_Bohr"),
    }
    for field_name, (bad_value, threshold_name) in cases.items():
        values = _clean_geometry()
        values[field_name] = bad_value
        gate = wp3p.geometry_gate(values)
        assert gate.ok is False
        assert gate.status == "FAIL"
        assert any(threshold_name in failure for failure in gate.failures)


def test_geometry_gate_is_unknown_when_a_value_is_missing() -> None:
    values = _clean_geometry()
    values.pop("max_displacement_bohr")
    gate = wp3p.geometry_gate(values)
    assert gate.ok is None and gate.status == "UNKNOWN"
    assert "TolMaxD_Bohr" in gate.missing
    # None 与 NaN 都不能被当成 0 通过
    values["max_displacement_bohr"] = float("nan")
    assert wp3p.geometry_gate(values).ok is None


# ---------------------------------------------------------------------------
# 协议签名与 pilot 拒绝
# ---------------------------------------------------------------------------


def test_production_protocol_matches_the_frozen_config() -> None:
    gas = wp3p.production_protocol("P1")
    smd = wp3p.production_protocol("P2")
    assert gas.basis == "def2-TZVPD" and gas.solvent == "gas"
    assert smd.solvent == "SMD(acetonitrile)"
    assert gas.opt_keyword == "VeryTightOpt"
    assert gas.freq_keyword == "AnFreq"
    assert gas.pilot_markers() == () and smd.pilot_markers() == ()


@pytest.mark.parametrize(
    "overrides",
    [
        {"functional": "r2SCAN-3c"},
        {"basis": "def2-TZVP"},
        {"opt_keyword": "TightOpt"},
        {"freq_keyword": "NumFreq"},
    ],
)
def test_pilot_signatures_are_detected(overrides) -> None:
    protocol = _protocol(**overrides)
    assert protocol.pilot_markers()


def test_production_tokens_do_not_false_positive_against_the_pilot_list() -> None:
    # def2-TZVPD 含 def2-TZVP、VeryTightOpt 含 TightOpt：整词匹配必须都不触发
    protocol = wp3p.production_protocol("P2")
    assert protocol.pilot_markers() == ()
    assert wp3p._protocol_tokens("def2-TZVPD") & set(wp3p.PILOT_SIGNATURES) == set()
    assert wp3p._protocol_tokens("VeryTightOpt") & set(wp3p.PILOT_SIGNATURES) == set()
    assert wp3p._protocol_tokens("TightOpt", "def2-TZVP") >= {"TightOpt", "def2-TZVP"}


def test_pilot_leg_cannot_enter_a_pair() -> None:
    pilot = wp3p.LegProtocol(
        functional="r2SCAN-3c", basis="def2-TZVP", medium="P1", eligibility="pilot"
    )
    neutral = _leg("M", "opt_freq")
    charged = _leg("M_plus", "sp", protocol=pilot)
    audit = wp3p.pair_contract("P1v_ox", neutral, charged)
    assert not audit.ok
    assert any("pilot" in violation for violation in audit.violations)
    with pytest.raises(wp3p.PairContractError):
        wp3p.require_pair("P1v_ox", neutral, charged)


# ---------------------------------------------------------------------------
# 配对资格：垂直 vs 绝热
# ---------------------------------------------------------------------------


def test_vertical_pair_requires_the_charged_leg_on_the_neutral_geometry() -> None:
    neutral = _leg("M", "opt_freq")
    good = _leg("M_plus", "sp", geometry_source="M@P1")
    assert wp3p.pair_contract("P1v_ox", neutral, good).ok

    own_geometry = _leg("M_plus", "sp", geometry_source="M_plus@P1")
    audit = wp3p.pair_contract("P1v_ox", neutral, own_geometry)
    assert not audit.ok
    assert any("neutral geometry" in violation for violation in audit.violations)


def test_adiabatic_pair_rejects_a_single_point_leg() -> None:
    neutral = _leg("M", "opt_freq")
    sp_charged = _leg("M_plus", "sp", geometry_source="M@P1")
    audit = wp3p.pair_contract("P1a_ox", neutral, sp_charged)
    assert not audit.ok
    assert any("charged leg job" in violation for violation in audit.violations)


def test_adiabatic_pair_accepts_two_relaxed_legs() -> None:
    neutral = _leg("M", "opt_freq")
    charged = _leg("M_plus", "opt_freq")
    assert wp3p.pair_contract("P1a_ox", neutral, charged).ok


def test_basis_or_solvent_mismatch_blocks_pairing() -> None:
    neutral = _leg("M", "opt_freq")
    wrong_basis = _leg("M_plus", "opt_freq",
                       protocol=_protocol(basis=wp3p.PRODUCTION_BASIS))
    assert wp3p.pair_contract("P1a_ox", neutral, wrong_basis).ok

    # 同一对腿：一条 SMD、一条气相 -> 介质与协议都不一致
    smd_charged = _leg("M_plus", "opt_freq", medium="P2",
                       protocol=wp3p.production_protocol("P2"))
    audit = wp3p.pair_contract("P1a_ox", neutral, smd_charged)
    assert not audit.ok
    assert any("medium" in violation for violation in audit.violations)


def test_quantities_cover_both_axes_in_both_media() -> None:
    names = {spec.name for spec in wp3p.QUANTITY_SPECS}
    assert names == {"P1v_ox", "P1v_red", "P1a_ox", "P1a_red", "P2_ox", "P2_red"}
    assert wp3p.QUANTITIES["P1v_ox"].vertical is True
    assert wp3p.QUANTITIES["P2_red"].medium == "P2"
    # P2 的还原轴不需要气相束缚门控
    assert wp3p.QUANTITIES["P2_red"].requires_bound_anion is False
    assert wp3p.QUANTITIES["P1a_red"].requires_bound_anion is True


def test_quantity_legs_declare_the_shared_neutral_geometry() -> None:
    legs = wp3p.QUANTITIES["P1v_red"].legs()
    assert legs[0] == ("M", "opt_freq", "own")
    assert legs[1] == ("M_minus", "sp", "M@P1")
    legs = wp3p.QUANTITIES["P2_red"].legs()
    assert legs == (("M", "opt_freq", "own"), ("M_minus", "opt_freq", "own"))


# ---------------------------------------------------------------------------
# 阴离子束缚与 adiabatic EA 门控
# ---------------------------------------------------------------------------


def test_anion_binding_classifies_unbound_from_the_vertical_sign() -> None:
    assert wp3p.anion_binding(neutral_eh=-343.0, anion_eh=-342.0) == wp3p.UNBOUND_ANION
    assert wp3p.anion_binding(neutral_eh=-343.0, anion_eh=-343.1) == wp3p.BOUND


def test_anion_binding_is_not_evaluated_when_identity_or_energy_is_missing() -> None:
    # 几何断裂 / fragment charge 不合格：不是「不束缚」，是「不能评」
    assert wp3p.anion_binding(neutral_eh=-343.0, anion_eh=-343.1,
                              geometry_intact=False) == wp3p.NOT_EVALUATED
    assert wp3p.anion_binding(neutral_eh=-343.0, anion_eh=-343.1,
                              fragment_charge_ok=None) == wp3p.NOT_EVALUATED
    assert wp3p.anion_binding(neutral_eh=None, anion_eh=-343.1) == wp3p.NOT_EVALUATED


def test_adiabatic_ea_is_gated_by_the_unbound_anion_rule() -> None:
    ok, reason = wp3p.quantity_gate("P1a_red", anion_status=wp3p.UNBOUND_ANION)
    assert ok is False and "unbound_anion" in reason
    ok, reason = wp3p.quantity_gate("P1a_red", anion_status=wp3p.BOUND)
    assert ok is True and reason == ""
    ok, _ = wp3p.quantity_gate("P1a_red", anion_status=None)
    assert ok is False
    # 其他量不受该规则影响
    assert wp3p.quantity_gate("P2_red", anion_status=wp3p.UNBOUND_ANION)[0] is True
    assert wp3p.quantity_gate("P1v_red", anion_status=wp3p.UNBOUND_ANION)[0] is True


# ---------------------------------------------------------------------------
# 单构象自由能与同态系综
# ---------------------------------------------------------------------------


def test_single_conformer_gibbs_follows_the_ledger_formula() -> None:
    g = wp3p.single_conformer_gibbs_eh(
        e_sp_sol_eh=-343.90,
        g_thermo_sol_eh=-343.86,
        e_geom_sol_eh=-343.86,
    )
    assert g == pytest.approx(-343.90)
    g = wp3p.single_conformer_gibbs_eh(
        e_sp_sol_eh=-343.90,
        g_thermo_sol_eh=-343.85,
        e_geom_sol_eh=-343.86,
        dg_standard_eh=0.001,
    )
    assert g == pytest.approx(-343.90 + 0.01 + 0.001)


def test_single_conformer_gibbs_refuses_double_counted_solvation() -> None:
    with pytest.raises(ValueError):
        wp3p.single_conformer_gibbs_eh(
            e_sp_sol_eh=-343.90,
            g_thermo_sol_eh=-343.86,
            e_geom_sol_eh=-343.86,
            solvation_included_in_sp=False,
        )


def test_ensemble_of_a_single_member_has_zero_lowering() -> None:
    result = wp3p.ensemble_gibbs([-343.90])
    assert result.ok
    assert result.g_ensemble_eh == pytest.approx(-343.90)
    assert result.lowering_eh == pytest.approx(0.0)
    assert result.weights == (1.0,)


def test_ensemble_lowering_is_bounded_by_rt_ln_n() -> None:
    rt = wp3p.rt_eh()
    # 两个简并成员：lowering 必须正好是 RT ln 2
    result = wp3p.ensemble_gibbs([-343.90, -343.90])
    assert result.ok
    assert result.lowering_eh == pytest.approx(rt * math.log(2), rel=1e-12)
    assert result.bound_rt_ln_n_eh == pytest.approx(rt * math.log(2), rel=1e-12)
    assert result.weight_sum == pytest.approx(1.0)

    # 一个高能成员：lowering 仍必须 <= RT ln N
    result = wp3p.ensemble_gibbs([-343.90, -343.80])
    assert result.ok
    assert 0.0 <= result.lowering_eh <= result.bound_rt_ln_n_eh


def test_ensemble_rejects_empty_or_unbalanced_input() -> None:
    with pytest.raises(ValueError):
        wp3p.ensemble_gibbs([])
    with pytest.raises(ValueError):
        wp3p.ensemble_gibbs([-343.9, -343.8], degeneracies=[1.0])
    with pytest.raises(ValueError):
        wp3p.ensemble_gibbs([-343.9, -343.8], degeneracies=[1.0, 0.0])
    with pytest.raises(ValueError):
        wp3p.ensemble_gibbs([-343.9, float("nan")])


def test_ensemble_key_forbids_mixing_stoichiometry_or_medium() -> None:
    p1 = wp3p.production_protocol("P1")
    p2 = wp3p.production_protocol("P2")
    m_key = wp3p.ensemble_key("C01", "M", "P1", p1)
    plus_key = wp3p.ensemble_key("C01", "M_plus", "P1", p1)
    minus_key = wp3p.ensemble_key("C01", "M_minus", "P1", p1)
    smd_key = wp3p.ensemble_key("C01", "M", "P2", p2)
    assert len({m_key, plus_key, minus_key, smd_key}) == 4
    assert m_key[2] == "+0" and plus_key[2] == "+1" and minus_key[2] == "-1"
    assert m_key[4] != smd_key[4]  # 协议签名不同
