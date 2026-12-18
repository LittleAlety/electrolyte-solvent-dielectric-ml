# -*- coding: utf-8 -*-
"""WP3 redox 生产量契约：P1v / P1a / P2 三条 redox 腿的定义、配对资格与系综自由能。

为什么需要这个模块
------------------
v3.0 §4 把 redox 目标量拆成 ``Eox_vertical`` / ``Eox_adiabatic`` / ``Gox_ensemble``，
并把「气相 P1」与「固定连续介质 P2」明确区分；§7.2/§9 又规定同一 redox 差的两条腿
必须同方法、同基团、同溶剂、同热化学协议，且旧的 M/def2-TZVP pilot 不得与带电
def2-TZVPD 腿相减。历史仓库里这些纪律散落在多个脚本里（R13 的 P1v/P1a 审计、
``scripts/analyze_p1_core_set.py``、``scripts/production/ensembles/*``），没有一份
可被 import 的机器契约，导致：

* ``outputs/phase2_p1a`` 的 r2SCAN-3c 气相 Opt 结果看起来像 P1a，实际没有频率、
  没有热化学、没有阴离子腿；
* 「垂直」与「绝热」只靠脚本注释区分，几何策略没有被校验；
* 阴离子不束缚（``unbound_anion``）只在文档里，没有函数阻止强行给 adiabatic EA。

本模块只做三件事，且全部是纯函数（stdlib，无 numpy）：

1. 登记三条 redox 量的腿结构（哪个电荷态、什么任务、什么几何、什么介质）；
2. 给出配对资格检查（``pair_contract``）：方法/基组/溶剂/温度/热化学/频率算法/
   生产资格必须一致，垂直量的带电荷腿必须真在同一中性几何上；
3. 给出 §9.1 单构象自由能、§9.2 同态系综自由能（含 ``0 <= G_min-G_ens <= RT lnN``
   自检）与五项几何阈值门的 fail-closed 判定。

约定
----
* 所有电子结构能量在模块内一律用 **Eh** 传递，输出量用 eV（``EH_TO_EV`` 单一来源）。
* ``None`` 表示「没有证据」，不是 0：五项阈值缺一项即 UNKNOWN，不写 PASS。
* 阴离子不束缚是**结论**不是异常：``anion_binding`` 返回 ``unbound_anion`` 时，
  调用方必须把该分子的 adiabatic EA 记为 None，而不是硬算一个数。
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Iterable, Mapping, Sequence

# ---------------------------------------------------------------------------
# 数值常量（单一来源，禁止在脚本里各自硬编码 RT / 转换因子）
# ---------------------------------------------------------------------------

#: 1 Eh 的 eV 与 kcal/mol 当量（v3.0 §9.2 常量表）
EH_TO_EV = 27.211386245988
EH_TO_KCAL = 627.5094740631
#: 理想气体常数，kcal mol^-1 K^-1（CODATA 2018）
R_KCAL_PER_MOL_K = 0.00198720425864083
#: 标准温度（本项目冻结值）
T_STANDARD_K = 298.15


def rt_kcal(t_k: float = T_STANDARD_K) -> float:
    """RT，kcal/mol。"""

    return R_KCAL_PER_MOL_K * t_k


def rt_ev(t_k: float = T_STANDARD_K) -> float:
    """RT，eV（经 kcal/mol 中转，避免独立硬编码）。"""

    return rt_kcal(t_k) / EH_TO_KCAL * EH_TO_EV


def rt_eh(t_k: float = T_STANDARD_K) -> float:
    """RT，Eh。"""

    return rt_kcal(t_k) / EH_TO_KCAL


# ---------------------------------------------------------------------------
# 电荷态与介质
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class ChargeState:
    """一个被独立优化的电荷态。

    ``n_electrons_delta`` 是相对中性母体的电子数变化（阳离子 -1，阴离子 +1）。
    多重度按闭壳层母体的一电子氧化/还原来登记；开壳层母体必须在腿记录里
    显式覆盖，不能沿用这里的默认值。
    """

    name: str
    charge: int
    multiplicity: int
    role: str
    n_electrons_delta: int


STATE_M = ChargeState("M", 0, 1, "neutral", 0)
STATE_M_PLUS = ChargeState("M_plus", 1, 2, "cation", -1)
STATE_M_MINUS = ChargeState("M_minus", -1, 2, "anion", 1)

CHARGE_STATES: Mapping[str, ChargeState] = {
    state.name: state for state in (STATE_M, STATE_M_PLUS, STATE_M_MINUS)
}

#: 介质代号 -> 冻结的溶剂写法。``P1`` 为气相（不存在 SMD 修正），``P2`` 为 SMD 乙腈。
MEDIA: Mapping[str, str] = {
    "P1": "gas",
    "P2": "SMD(acetonitrile)",
}


# ---------------------------------------------------------------------------
# 五项几何阈值（冻结上限，v3.0 §7.3 / config/production_method_freeze_v1.json）
# ---------------------------------------------------------------------------

#: 冻结的五项收敛上限；键名与 ORCA 收敛表逐项对应。
GEOMETRY_THRESHOLDS: Mapping[str, float] = {
    "TolE_Eh": 2e-7,
    "TolMaxG_Eh_per_Bohr": 3e-5,
    "TolRMSG_Eh_per_Bohr": 8e-6,
    "TolMaxD_Bohr": 2e-4,
    "TolRMSD_Bohr": 1e-4,
}

#: 五项阈值在腿记录里的字段名。
GEOMETRY_FIELDS: Mapping[str, str] = {
    "energy_change_eh": "TolE_Eh",
    "max_gradient_eh_per_bohr": "TolMaxG_Eh_per_Bohr",
    "rms_gradient_eh_per_bohr": "TolRMSG_Eh_per_Bohr",
    "max_displacement_bohr": "TolMaxD_Bohr",
    "rms_displacement_bohr": "TolRMSD_Bohr",
}


@dataclass(frozen=True)
class GeometryGate:
    """五项阈值的 fail-closed 判定结果。

    ``ok is None`` 表示证据缺失（UNKNOWN），调用方不得把它当成 PASS。
    """

    ok: bool | None
    failures: tuple[str, ...] = ()
    missing: tuple[str, ...] = ()

    @property
    def status(self) -> str:
        if self.ok is True:
            return "PASS"
        if self.ok is False:
            return "FAIL"
        return "UNKNOWN"


def geometry_gate(values: Mapping[str, float | None]) -> GeometryGate:
    """按五项冻结上限判定几何收敛；缺项或非有限值 -> UNKNOWN。

    关键纪律（v3.0 §7.3）：程序打印 CONVERGED / close-enough 不能覆盖最终数值超差，
    反过来，没有最终数值也不能靠关键字自证 PASS。
    """

    failures: list[str] = []
    missing: list[str] = []
    for field_name, threshold_name in GEOMETRY_FIELDS.items():
        value = values.get(field_name)
        if value is None or not math.isfinite(float(value)):
            missing.append(threshold_name)
            continue
        if abs(float(value)) > GEOMETRY_THRESHOLDS[threshold_name]:
            failures.append(
                "%s=%.6g > %.6g" % (threshold_name, abs(float(value)),
                                    GEOMETRY_THRESHOLDS[threshold_name])
            )
    if failures:
        return GeometryGate(ok=False, failures=tuple(failures), missing=tuple(missing))
    if missing:
        return GeometryGate(ok=None, failures=(), missing=tuple(missing))
    return GeometryGate(ok=True)


# ---------------------------------------------------------------------------
# 腿协议与腿记录
# ---------------------------------------------------------------------------

#: 生产协议（冻结）：两条 redox 腿只有在这个协议上才可相减。
PRODUCTION_FUNCTIONAL = "wB97X-D4"
PRODUCTION_BASIS = "def2-TZVPD"
PRODUCTION_OPT_KEYWORD = "VeryTightOpt"
PRODUCTION_FREQ_KEYWORD = "AnFreq"
PRODUCTION_SCF_KEYWORD = "TightSCF SlowConv"
#: qRRHO 热化学策略版本；改变时必须整体重算，不允许按腿择优。
PRODUCTION_THERMOCHEMISTRY = "qRRHO(v1.3)"

#: 已知的 pilot / legacy 协议签名（出现即拒绝配对，不下沉为方法敏感性）。
#:
#: 纪律：这里是**整词**匹配，不是子串匹配。``def2-TZVP`` 是 ``def2-TZVPD`` 的子串、
#: ``TightOpt`` 是 ``VeryTightOpt`` 的子串，用子串会把生产腿误判成 pilot。
PILOT_SIGNATURES: tuple[str, ...] = (
    "r2SCAN-3c",
    "def2-TZVP",      # 旧 pilot 基组（与 def2-TZVPD 只差一个字符，必须整词比）
    "TightOpt",       # 旧生产腿；需先按新协议重优化才能进配对
    "NumFreq",        # 被 AnFreq 全局取代的频率算法
    "NumGrad",        # 冻结禁止的数值一阶梯度
)

#: 字段分词用的分隔符；ORCA 关键字里常见的是空格、逗号、斜杠。
_TOKEN_SEPARATORS = " ,;/|"


def _protocol_tokens(*fields: str) -> set[str]:
    """把协议字段切成整词集合（用于整词匹配 pilot 签名）。"""

    tokens: set[str] = set()
    for field_name in fields:
        text = str(field_name)
        for separator in _TOKEN_SEPARATORS[1:]:
            text = text.replace(separator, " ")
        tokens.update(token for token in text.split(" ") if token)
    return tokens


@dataclass(frozen=True)
class LegProtocol:
    """一条腿的方法学签名。"""

    functional: str
    basis: str
    medium: str                 # "P1" 或 "P2"
    temperature_k: float = T_STANDARD_K
    opt_keyword: str = PRODUCTION_OPT_KEYWORD
    freq_keyword: str = PRODUCTION_FREQ_KEYWORD
    scf_keyword: str = PRODUCTION_SCF_KEYWORD
    thermochemistry: str = PRODUCTION_THERMOCHEMISTRY
    eligibility: str = "production"   # "production" | "pilot"

    @property
    def solvent(self) -> str:
        try:
            return MEDIA[self.medium]
        except KeyError as exc:  # pragma: no cover - 由调用方保证
            raise KeyError("unknown medium %r" % (self.medium,)) from exc

    @property
    def signature(self) -> str:
        return "/".join((
            self.functional, self.basis, self.solvent,
            self.opt_keyword, self.freq_keyword, self.thermochemistry,
        ))

    def pilot_markers(self) -> tuple[str, ...]:
        """返回命中的 pilot 标记（空元组表示生产签名干净）。

        整词匹配：``def2-TZVPD`` 不会命中 ``def2-TZVP``，``VeryTightOpt`` 不会命中
        ``TightOpt``。
        """

        tokens = _protocol_tokens(
            self.functional, self.basis, self.opt_keyword,
            self.freq_keyword, self.scf_keyword,
        )
        return tuple(marker for marker in PILOT_SIGNATURES if marker in tokens)


def production_protocol(medium: str) -> LegProtocol:
    """返回冻结的生产协议签名。"""

    if medium not in MEDIA:
        raise KeyError("unknown medium %r" % (medium,))
    return LegProtocol(
        functional=PRODUCTION_FUNCTIONAL,
        basis=PRODUCTION_BASIS,
        medium=medium,
        eligibility="production",
    )


@dataclass(frozen=True)
class Leg:
    """一条被登记的计算腿。

    ``job`` 取 ``opt_freq``（独立弛豫到极小 + 解析 Hessian）或 ``sp``（固定几何单点）。
    ``geometry_source`` 只在 ``job == "sp"`` 时有意义：``own`` 表示用自身几何，
    否则必须写出所依托的中性腿 key（垂直量的唯一合法写法）。
    """

    mol_id: str
    state: str
    job: str
    medium: str
    protocol: LegProtocol
    conformer: str = "primary"
    geometry_source: str = "own"
    energies: Mapping[str, float | None] = field(default_factory=dict)
    geometry: Mapping[str, float | None] = field(default_factory=dict)
    flags: Sequence[str] = ()

    def __post_init__(self) -> None:
        if self.state not in CHARGE_STATES:
            raise ValueError("unknown charge state %r" % (self.state,))
        if self.job not in ("opt_freq", "sp"):
            raise ValueError("unknown job %r" % (self.job,))
        if self.medium != self.protocol.medium:
            raise ValueError("leg medium and protocol medium disagree")
        if self.job == "sp" and self.geometry_source == "own":
            raise ValueError("sp leg must name its frozen geometry source")

    @property
    def key(self) -> str:
        return "%s|%s|%s|%s|%s" % (
            self.mol_id, self.state, self.job, self.medium, self.conformer,
        )

    @property
    def is_production(self) -> bool:
        return self.protocol.eligibility == "production" and not self.protocol.pilot_markers()


# ---------------------------------------------------------------------------
# 三条 redox 量的腿结构
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class QuantitySpec:
    """一个 redox 量的定义：轴、介质、两腿任务与几何策略。"""

    name: str
    axis: str            # "oxidation" | "reduction"
    medium: str          # "P1" | "P2"
    charged_state: str
    neutral_job: str     # 中性腿任务（P1v 也需要中性极小作为几何与能量来源）
    charged_job: str     # "sp" = 垂直；"opt_freq" = 绝热
    geometry_policy: str
    requires_bound_anion: bool = False
    complexity_kind: str = "electronic_energy_difference"

    @property
    def vertical(self) -> bool:
        return self.charged_job == "sp"

    @property
    def neutral_state(self) -> str:
        return STATE_M.name

    def legs(self) -> tuple[tuple[str, str, str], ...]:
        """(state, job, geometry_source) 三元组，按此顺序登记。"""

        if self.vertical:
            source = "%s@%s" % (STATE_M.name, self.medium)
        else:
            source = "own"
        return (
            (self.neutral_state, self.neutral_job, "own"),
            (self.charged_state, self.charged_job, source),
        )


QUANTITY_SPECS: tuple[QuantitySpec, ...] = (
    QuantitySpec("P1v_ox", "oxidation", "P1", STATE_M_PLUS.name, "opt_freq", "sp",
                 "single shared gas-phase neutral minimum"),
    QuantitySpec("P1v_red", "reduction", "P1", STATE_M_MINUS.name, "opt_freq", "sp",
                 "single shared gas-phase neutral minimum"),
    QuantitySpec("P1a_ox", "oxidation", "P1", STATE_M_PLUS.name, "opt_freq", "opt_freq",
                 "each charge state relaxed to its own gas-phase minimum",
                 complexity_kind="gibbs_free_energy_difference"),
    QuantitySpec("P1a_red", "reduction", "P1", STATE_M_MINUS.name, "opt_freq", "opt_freq",
                 "each charge state relaxed to its own gas-phase minimum",
                 requires_bound_anion=True,
                 complexity_kind="gibbs_free_energy_difference"),
    QuantitySpec("P2_ox", "oxidation", "P2", STATE_M_PLUS.name, "opt_freq", "opt_freq",
                 "each charge state relaxed to its own SMD minimum",
                 complexity_kind="gibbs_free_energy_difference"),
    QuantitySpec("P2_red", "reduction", "P2", STATE_M_MINUS.name, "opt_freq", "opt_freq",
                 "each charge state relaxed to its own SMD minimum",
                 complexity_kind="gibbs_free_energy_difference"),
)

QUANTITIES: Mapping[str, QuantitySpec] = {spec.name: spec for spec in QUANTITY_SPECS}


# ---------------------------------------------------------------------------
# 配对资格
# ---------------------------------------------------------------------------


class PairContractError(ValueError):
    """两条腿不能组成一个 redox 差时抛出。"""

    def __init__(self, quantity: str, violations: Sequence[str]) -> None:
        self.quantity = quantity
        self.violations = tuple(violations)
        super().__init__("%s: %s" % (quantity, "; ".join(self.violations)))


@dataclass(frozen=True)
class PairAudit:
    """配对检查结果（``violations`` 为空才可相减）。"""

    quantity: str
    neutral: str
    charged: str
    violations: tuple[str, ...] = ()
    warnings: tuple[str, ...] = ()

    @property
    def ok(self) -> bool:
        return not self.violations


def _protocol_disagreements(a: LegProtocol, b: LegProtocol) -> list[str]:
    violations: list[str] = []
    for field_name in ("functional", "basis", "medium", "temperature_k",
                       "opt_keyword", "freq_keyword", "scf_keyword", "thermochemistry"):
        left = getattr(a, field_name)
        right = getattr(b, field_name)
        if left != right:
            violations.append("protocol mismatch on %s: %r vs %r" % (field_name, left, right))
    return violations


def pair_contract(spec: QuantitySpec | str, neutral: Leg, charged: Leg) -> PairAudit:
    """检查两条腿能否相减；返回审计（不抛异常），用 :func:`require_pair` 强制。

    检查项（对应 v3.0 §7.2/§9.1 与任务硬约束 1）：

    * 同分子、同 redox 量指定的电荷态、同介质；
    * 方法/基组/溶剂/温度/热化学/频率算法完全一致；
    * 两条腿都是生产资格（pilot 签名出现即拒绝）；
    * 垂直量的带电荷腿必须是 ``sp`` 且显式绑定中性腿的几何；
    * 绝热量的两条腿都必须是 ``opt_freq``（独立极小 + 完整 Hessian）。
    """

    if isinstance(spec, str):
        spec = QUANTITIES[spec]
    violations: list[str] = []
    warnings: list[str] = []

    if neutral.mol_id != charged.mol_id:
        violations.append("different molecules: %s vs %s" % (neutral.mol_id, charged.mol_id))
    if neutral.state != spec.neutral_state:
        violations.append("neutral leg is %s, quantity needs %s"
                          % (neutral.state, spec.neutral_state))
    if charged.state != spec.charged_state:
        violations.append("charged leg is %s, quantity needs %s"
                          % (charged.state, spec.charged_state))
    if neutral.medium != spec.medium or charged.medium != spec.medium:
        violations.append("medium mismatch with quantity %s (%s)" % (spec.name, spec.medium))

    violations.extend(_protocol_disagreements(neutral.protocol, charged.protocol))

    for leg in (neutral, charged):
        if leg.protocol.eligibility != "production":
            violations.append("%s leg %s is registered as %s, not production"
                              % (leg.state, leg.key, leg.protocol.eligibility))
        markers = leg.protocol.pilot_markers()
        if markers:
            violations.append("%s leg %s carries pilot markers %s"
                              % (leg.state, leg.key, ",".join(markers)))

    expected_neutral_job = spec.neutral_job
    if neutral.job != expected_neutral_job:
        violations.append("neutral leg job %s, quantity %s needs %s"
                          % (neutral.job, spec.name, expected_neutral_job))
    if charged.job != spec.charged_job:
        violations.append("charged leg job %s, quantity %s needs %s"
                          % (charged.job, spec.name, spec.charged_job))

    if spec.vertical:
        expected_source = "%s@%s" % (spec.neutral_state, spec.medium)
        if charged.geometry_source != expected_source:
            violations.append(
                "vertical quantity needs the charged leg on the neutral geometry %r, got %r"
                % (expected_source, charged.geometry_source)
            )
        if charged.conformer != neutral.conformer:
            violations.append("vertical pair must use the same conformer slot (%s vs %s)"
                              % (neutral.conformer, charged.conformer))
    else:
        if charged.geometry_source != "own" or neutral.geometry_source != "own":
            violations.append("adiabatic legs must use their own relaxed geometry")

    return PairAudit(
        quantity=spec.name,
        neutral=neutral.key,
        charged=charged.key,
        violations=tuple(violations),
        warnings=tuple(warnings),
    )


def require_pair(spec: QuantitySpec | str, neutral: Leg, charged: Leg) -> PairAudit:
    """同 :func:`pair_contract`，但不合格时抛 :class:`PairContractError`。"""

    audit = pair_contract(spec, neutral, charged)
    if not audit.ok:
        raise PairContractError(audit.quantity, audit.violations)
    return audit


# ---------------------------------------------------------------------------
# 能量 -> redox 标签
# ---------------------------------------------------------------------------


def vertical_energy_ev(neutral_eh: float, charged_eh: float) -> float:
    """垂直 redox 电子能差（同一几何的两次单点），eV = (E_c - E_n) * Eh->eV。"""

    return (float(charged_eh) - float(neutral_eh)) * EH_TO_EV


def adiabatic_energy_ev(neutral_eh: float, charged_eh: float) -> float:
    """绝热 redox 电子能差（两个独立极小），eV。"""

    return vertical_energy_ev(neutral_eh, charged_eh)


def single_conformer_gibbs_eh(
    *,
    e_sp_sol_eh: float,
    g_thermo_sol_eh: float | None,
    e_geom_sol_eh: float | None,
    dg_standard_eh: float = 0.0,
    solvation_included_in_sp: bool = True,
) -> float:
    """v3.0 §9.1 的单构象自由能 ::

        G_single = E_SP,sol + (G_thermo,sol - E_geom,sol) + dG_std

    ``E_SP`` 已含隐式溶剂时不允许再加一次同模型溶剂化能，因此这里用
    ``solvation_included_in_sp`` 显式声明并用 ``dg_standard_eh`` 承担标准态项；
    传 ``False`` 会直接拒绝（避免二次计溶剂能）。
    """

    if not solvation_included_in_sp:
        raise ValueError(
            "single-conformer G must take a solvated E_SP; a separate solvation "
            "correction would double-count the SMD model term"
        )
    if g_thermo_sol_eh is None or e_geom_sol_eh is None:
        raise ValueError("thermal correction and geometry energy are both required")
    return float(e_sp_sol_eh) + (float(g_thermo_sol_eh) - float(e_geom_sol_eh)) + float(dg_standard_eh)


@dataclass(frozen=True)
class EnsembleResult:
    """同态系综自由能（v3.0 §9.2）与自检结果。"""

    g_min_eh: float
    g_ensemble_eh: float
    lowering_eh: float
    bound_rt_ln_n_eh: float
    weights: tuple[float, ...]
    ok: bool
    problems: tuple[str, ...] = ()

    @property
    def weight_sum(self) -> float:
        return math.fsum(self.weights)

    @property
    def g_ensemble_ev(self) -> float:
        return self.g_ensemble_eh * EH_TO_EV

    @property
    def lowering_kcal(self) -> float:
        return self.lowering_eh * EH_TO_KCAL


def ensemble_gibbs(
    member_eh: Iterable[float],
    *,
    t_k: float = T_STANDARD_K,
    degeneracies: Iterable[float] | None = None,
) -> EnsembleResult:
    """同一系综内的 Gibbs 自由能混合，并强制两项自检。

    * ``0 <= G_min - G_ens <= RT ln N``（N 为当前已列、可比的成员数）；
    * 权重和为 1（浮点容差 1e-12）。

    输入必须是**同一化学计量/电荷/方法/环境/温度/热化学**的单构象 G（Eh）；
    不同化学计量不做裸 G 混合——这条纪律由调用方分组保证，本函数只能拒绝
    显式冲突（见 :func:`ensemble_key`）。
    """

    values = [float(value) for value in member_eh]
    if not values:
        raise ValueError("an ensemble needs at least one member")
    if any(not math.isfinite(value) for value in values):
        raise ValueError("ensemble members must be finite")

    n = len(values)
    g_values = None if degeneracies is None else [float(g) for g in degeneracies]
    if g_values is not None:
        if len(g_values) != n:
            raise ValueError("degeneracy list must match the member list")
        if any(g <= 0 for g in g_values):
            raise ValueError("degeneracies must be positive")

    g_min = min(values)
    rt = rt_eh(t_k)
    if rt <= 0:
        raise ValueError("temperature must be positive")
    weights = [
        (1.0 if g_values is None else g_values[i]) * math.exp(-(values[i] - g_min) / rt)
        for i in range(n)
    ]
    total = math.fsum(weights)
    weights = [weight / total for weight in weights]
    g_ens = g_min - rt * math.log(total)

    problems: list[str] = []
    lowering = g_min - g_ens
    bound = rt * math.log(n)
    if lowering < -1e-12:
        problems.append("ensemble below the minimum member (lowering=%.3e Eh)" % lowering)
    if lowering > bound + 1e-12:
        problems.append("lowering %.3e Eh exceeds RT ln N = %.3e Eh" % (lowering, bound))
    if abs(math.fsum(weights) - 1.0) > 1e-12:
        problems.append("weights do not sum to 1 (%.15f)" % math.fsum(weights))

    return EnsembleResult(
        g_min_eh=g_min,
        g_ensemble_eh=g_ens,
        lowering_eh=lowering,
        bound_rt_ln_n_eh=bound,
        weights=tuple(weights),
        ok=not problems,
        problems=tuple(problems),
    )


def ensemble_key(mol_id: str, state: str, medium: str, protocol: LegProtocol) -> tuple[str, ...]:
    """系综分组键：不同键的成员**禁止**混 G。

    化学计量与电荷由 ``state`` 承载（M / M_plus / M_minus），再叠介质与协议签名；
    这样「M 与 M_plus 的构象混在一起求 G」在 API 层就写不出来。
    """

    state_obj = CHARGE_STATES[state]
    return (
        mol_id,
        state,
        "%+d" % state_obj.charge,
        medium,
        protocol.signature,
        "%.2f" % protocol.temperature_k,
    )


# ---------------------------------------------------------------------------
# 阴离子束缚判定（不强行给 adiabatic EA）
# ---------------------------------------------------------------------------

BOUND = "bound"
UNBOUND_ANION = "unbound_anion"
NOT_EVALUATED = "not_evaluated"


def anion_binding(
    *,
    neutral_eh: float | None,
    anion_eh: float | None,
    geometry_intact: bool | None = True,
    fragment_charge_ok: bool | None = True,
    threshold_eh: float = 0.0,
) -> str:
    """判定阴离子是否稳定束缚（垂直电子亲和是否为正）。

    顺序纪律：身份先于能量。几何断裂或 fragment charge 不合格时返回
    ``not_evaluated``——那说明这个「阴离子」已经不是母体分子，不能拿它的能量
    去算 EA；能量缺失同样返回 ``not_evaluated``。
    """

    if geometry_intact is not True or fragment_charge_ok is not True:
        return NOT_EVALUATED
    if neutral_eh is None or anion_eh is None:
        return NOT_EVALUATED
    if not (math.isfinite(float(neutral_eh)) and math.isfinite(float(anion_eh))):
        return NOT_EVALUATED
    if float(anion_eh) - float(neutral_eh) > float(threshold_eh):
        return UNBOUND_ANION
    return BOUND


def quantity_gate(spec: QuantitySpec | str, *, anion_status: str | None = None) -> tuple[bool, str]:
    """判断该 redox 量在当前证据下是否可交付。

    只有 ``P1a_red``（气相绝热 EA）被 ``unbound_anion`` 规则门控：不束缚时
    该分子-量化作不可用（记 None），而不是给一个「垂直值冒充绝热」的数。
    """

    if isinstance(spec, str):
        spec = QUANTITIES[spec]
    if spec.requires_bound_anion:
        if anion_status == BOUND:
            return True, ""
        if anion_status == UNBOUND_ANION:
            return False, "unbound_anion: gas-phase adiabatic EA is not defined for this leg set"
        return False, "anion_binding=%s: identity or energy evidence missing" % (
            anion_status or NOT_EVALUATED,
        )
    return True, ""


__all__ = [
    "BOUND",
    "CHARGE_STATES",
    "ChargeState",
    "EH_TO_EV",
    "EH_TO_KCAL",
    "EnsembleResult",
    "GEOMETRY_FIELDS",
    "GEOMETRY_THRESHOLDS",
    "GeometryGate",
    "Leg",
    "LegProtocol",
    "MEDIA",
    "NOT_EVALUATED",
    "PILOT_SIGNATURES",
    "PRODUCTION_BASIS",
    "PRODUCTION_FUNCTIONAL",
    "PRODUCTION_OPT_KEYWORD",
    "PRODUCTION_FREQ_KEYWORD",
    "PRODUCTION_THERMOCHEMISTRY",
    "PairAudit",
    "PairContractError",
    "QUANTITIES",
    "QUANTITY_SPECS",
    "QuantitySpec",
    "R_KCAL_PER_MOL_K",
    "STATE_M",
    "STATE_M_MINUS",
    "STATE_M_PLUS",
    "T_STANDARD_K",
    "UNBOUND_ANION",
    "adiabatic_energy_ev",
    "anion_binding",
    "ensemble_gibbs",
    "ensemble_key",
    "geometry_gate",
    "pair_contract",
    "production_protocol",
    "quantity_gate",
    "require_pair",
    "rt_eh",
    "rt_ev",
    "rt_kcal",
    "single_conformer_gibbs_eh",
    "vertical_energy_ev",
]
