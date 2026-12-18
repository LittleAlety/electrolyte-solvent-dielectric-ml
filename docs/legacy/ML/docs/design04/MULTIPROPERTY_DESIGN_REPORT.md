# MULTIPROPERTY DESIGN REPORT — DESIGN-04G (callable inverse-design program)

- 日期：2026-12-17；分支 `design04`。
- 程序：`scripts/design04/multiproperty_design.py`（CLI + Python API `design_candidate(spec)`）。
- 评估脚本：`scripts/design04/evaluate_multiproperty.py`；冻结：`scripts/design04/freeze_candidates.py`。
- 输出：`outputs/design04/multiproperty/{joint_design_eval.csv, joint_design_summary.csv,
  joint_design_summary.json, frozen_candidate_validation.csv, frozen_candidate_summary.json}`、
  `docs/design04/FROZEN_CANDIDATE_FORMULATIONS.csv`。

## 1. 功能与接口

输入（spec JSON 或 CLI）：

| 字段 | 含义 |
|---|---|
| `pair` | 两个 InChIKey（`ik_a|ik_b`，规范顺序） |
| `T` | 温度（K）；匹配数据集有该 (pair,T) 时自动取纯端点 |
| `eps_target`, `eps_tol` | 介电目标与容差（绝对，同 DESIGN-01 定义） |
| `eta_max` | 黏度上限（Pa·s，可选） |
| `x_min`, `x_max` | 组成约束（默认 0.10–0.90） |
| `eps_rule` | `mole_linear | lichtenecker | looyenga`（默认 Looyenga） |
| `eta_model`, `G` | Arrhenius 或 Grunberg–Nissan（G 由用户提供；默认 0） |
| `risk_tolerance` | 风险容忍度：要求 joint hit probability ≥ 1 − risk_tolerance |
| `eps_endpoint_sigma_rel` | 端点相对不确定度（默认 5%） |
| `stability_proxy_min` | 可选 GFN2 gap 代理阈值（仅排序代理，不是电化学窗口） |
| `vm_a`, `vm_b` | 纯组分摩尔体积（由纯密度计算，用于理想混合 φ）；否则可用 `use_measured_phi` 使用测得的 φ 曲线 |

输出（`design_candidate` 返回 dict；CLI 打印/写 JSON）：

- `status`：`OK` / `BELOW_RISK_TOLERANCE` / `NO_FEASIBLE_COMPOSITION` / `STABILITY_PROXY_FAIL`；
- `candidate`：`x_rec`、`x_interval`、`pred_eps`、`pred_eta_Pa_s`、`eps_interval80/95`、
  `eta_interval80`、`joint_hit_prob`、`hit_prob_eps`、`hit_prob_eta`、`risk_level`、
  `feasible_x_intervals`、`data_source`、`applicability_domain`、`missing_information`、
  `stability_proxy`、`next_experiment`、`evidence_grade`；
- `pareto_feasible_top`：可行域上按 joint hit probability 排序的 5 个不同组成（不是加权总分）；
- `feasibility`：ε 可行区间、η 可行区间、联合可行区间。

**设计原则**：无任意加权总分；先求 ε 与 η 约束的联合可行区间，再在可行域内按
联合命中概率（Monte-Carlo：端点误差 + dev 校准的规则结构误差 + 黏度 log 残差）排序；
用户风险容忍度直接作为阈值；UNREACHABLE/空交集显式返回。

**边界与诚实声明**（程序输出中同样标注）：
- 仅二元中性溶剂混合物；不支持盐/三元/多组分外推；无电解液性能（电导、电化学窗口）主张。
- 电子稳定性：仅可选 Repo A GFN2 gap 排序代理，**不是**电化学窗口；无证据时标 `MISSING`。
- 液相范围/互溶性未预测；若 T 不在匹配数据范围或体系不在数据集，标 AD 警告并要求实验。
- 输出概率是模型概率，不是经前瞻验证的可靠度（DESIGN-04 D4-G3 校准未通过）。
- 依据纯端点时 φ 由纯密度理想混合给出（`vm_a/vm_b`）；若使用测得 φ 曲线（`use_measured_phi`）
  属于使用体系密度信息，需在证据记录中声明。

## 2. 在匹配 Tier A/B 体系上的联合设计评估（回顾性）

数据：`outputs/design04/viscosity/joint_property_dataset.csv` 的 Tier A/B（同 DOI/pair/T；
A=同 x 实测，B=同 DOI/pair/T 内 x 插值）。**24 个 (DOI,pair,T) 体系 / 7 对 / 3 DOI /
240 点**（Tier A 49 点，Tier B 191 点）。

任务定义（与 DESIGN-01 冻结规则一致，回顾性）：x* ∈ {0.3,0.5,0.7} 取最近实测内点；
ε 目标 = 实测 ε(x*)；半宽 = max(tier, 5%)，tier ∈ {0.5,1.0,2.0}；
黏度上限 = 实测 η(x*) × 1.25；x ∈ [0.10,0.90]；模型只用端点 + 纯密度 φ(x) PCHIP，
不接触目标点曲线；评估用测量曲线 PCHIP。

| 分组 | n 任务 | 体系 | 可行任务 | UNREACHABLE/不可行 | hit_ε | hit_η | **hit_both** | 可行域宽度中位 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| ALL | 207 | 24 | 172 | 0.169 | 0.576 | 1.000 | **0.576** | 0.185 |
| aprotic | 99 | 12 | 99 | 0.000 | **1.000** | 1.000 | **1.000** | 0.361 |
| protic | 108 | 12 | 73 | **0.324** | **0.000** | 1.000 | **0.000** | 0.066 |
| tier 0.5 | 69 | 24 | 57 | 0.174 | 0.579 | 1.000 | 0.579 | 0.180 |
| tier 1.0 | 69 | 24 | 57 | 0.174 | 0.579 | 1.000 | 0.579 | 0.180 |
| tier 2.0 | 69 | 24 | 58 | 0.159 | 0.569 | 1.000 | 0.569 | 0.190 |

**关键结论**：
1. **aprotic 烃类体系**：Looyenga + Arrhenius 在 99/99 任务命中 ε 与 η（hit_both=1.000），
   可行域宽（中位 0.361）→ 简单规则足够（与 03C/03E 一致）。
2. **protic 强关联体系**（硝基甲烷+醇）：Looyenga 可行域极窄（0.066），32.4% 任务在
   Looyenga 下不可达，且可行任务中 **hit_ε = 0.000**（实测 ε 因正超额介电远高于规则预测，
   推荐组成系统性偏错）→ 经典端点模型在强 protic 体系**不可用**；必须用
   M6/M8 等非理想模型或少量混合测量（与 WP04C/04D 结论一致）。
3. **黏度上限**在 ×1.25 下几乎总是满足（hit_η=1.000），说明该 cap 不构成约束；
   **真正的联合瓶颈是 ε 非理想性**，不是黏度，与 DESIGN-03（当时瓶颈是黏度）不同——
   因为 DESIGN-03 的 Tier A 仅 7 体系且为 aprotic，而本轮 Tier A/B 包含强 protic 体系。
4. 与 DESIGN-03 的 7 (DOI,pair)/21 任务/联合命中 0.095 相比，本轮分母扩大到
   24 体系/207 任务，但**联合成功率并未提高**（0.576），差异来自体系构成与模型能力，
   不能宣称"多物性设计已解决"。

## 3. 冻结候选与回顾性评分

`docs/design04/FROZEN_CANDIDATE_FORMULATIONS.csv`（5 个候选、5 个二元体系、2 类化学体系，
目标/组成/区间/风险在查看验证前冻结）：

| ID | 体系 | T (K) | ε 目标 ± tol | η 上限 (Pa·s) | x_rec | joint prob | 回顾性 hit_ε/hit_η |
|---|---|---:|---|---:|---:|---:|---|
| C01 | 硝基甲烷 + 2-丁氧基乙醇（protic） | 303.15 | 22.27 ± 1.113 | 1.501e-3 | 0.604 | 见 CSV | 0.000 / 1.000（ε 实测 33.09，远超容差）|
| C02 | 硝基甲烷 + 2-甲氧基乙醇（protic） | 298.15 | 26.74 ± 1.337 | 1.222e-3 | 0.645 | 见 CSV | 0.000 / 1.000（ε 实测 37.39）|
| C03 | 2,4-二甲基己烷 + exo-THDCPD（aprotic） | 303.15 | 2.06 ± 0.500 | 1.290e-3 | 0.113 | 见 CSV | PASS / PASS |
| C04 | exo-THDCPD + 2,2,4-三甲基戊烷（aprotic） | 303.15 | 2.06 ± 0.500 | 1.340e-3 | 0.900 | 见 CSV | PASS / PASS |
| C05 | exo-THDCPD + 辛烷（aprotic） | 303.15 | 2.06 ± 0.500 | 1.370e-3 | 0.900 | 见 CSV | PASS / PASS |

- 冻结后回顾性评分：**5/5 可验证；hit_ε 0.60、hit_η 1.00、hit_both 0.60**；
  3/5（全部 aprotic）命中，2/5（protic 强关联）失败。
- **证据等级 = 5（回顾性，同 DOI/pair/T 公开测量曲线）**；不是前瞻实验验证；
  **D4-G8 仍 NOT_ACHIEVED**。
- 文献/配方审计：5 个体系本身均为**已报道二元体系**（DOI 见表），候选组成是设计目标，
  **不是新化学体系**；C01/C02 的强正超额已被 DESIGN-03E 与现行测量证实，不能宣称为
  "新发现"。若要在新组成/新温度/新体系上做真正前瞻验证，见
  `PROSPECTIVE_EXPERIMENT_PROTOCOL.md`。
- 冻结文件在评分前写入（脚本先写 `FROZEN_CANDIDATE_FORMULATIONS.csv` 再读测量曲线），
  但数据此前已公开且 DESIGN-03 已使用过测试集 DOI，因此**证据等级最高只能算 5**；
  不满足 D4-G8 的等级 1–2 要求。

## 4. 验收判定

| 门/假设 | 判定 | 证据 |
|---|---|---|
| **D4-G6** 可调用多物性逆向设计程序 | **PASS**（程序端到端运行、CLI+API、含风险容忍度/可行域/区间/缺失信息/下一实验；自动化测试通过） | `multiproperty_design.py`；见 `tests/test_design04.py` |
| **D4-G7** 冻结可检验候选配方 | **PASS**（5 个候选、5 个二元体系、2 类化学体系；字段完整；文献审计分类） | `FROZEN_CANDIDATE_FORMULATIONS.csv` |
| **D4-G8** 真实前瞻/独立实验验证 | **NOT_ACHIEVED**（仅回顾性等级 5；无新实验） | `frozen_candidate_validation.csv` |
| **D4-G4** 黏度+介电联合独立验证 | **PARTIAL**（24 体系 < 30；held-out log-MAE 0.068、joint hit 0.643；见 WP04D） | WP04D 报告 |
| H408（复杂获取策略>固定网格） | 未支持（见 WP04E） | WP04E 报告 |
| **D3-G6**（历史） | 仍 **PARTIAL**，不被本轮改写；联合瓶颈从黏度转为 ε 非理想性，但样本/模型仍未达可靠设计 | 本报告 §2 |

## 5. 限制与后续

1. 程序采用经典 Looyenga + Arrhenius；强 protic 体系失败（与 WP04C 的 D4-G2 FAIL 一致）。
   将 M6/M8 等非理想模型集成进程序前，必须先有独立验证（M6/M7 未过 CI；M8 需预算 1）。
2. 黏度 cap 选择（×1.25）较宽松，hit_η 饱和；真实设计需用户给定黏度上限并结合泵/传输目标。
3. φ 由纯密度理想混合；`use_measured_phi=True` 时使用体系密度信息，必须标注。
4. 互溶性/液相范围、盐效应、电化学窗口、电导均未在程序内预测；缺数据时只标缺失。
5. 冻结候选的回顾性验证不是前瞻实验；D4-G8 NOT_ACHIEVED；实验协议见专门文档。
