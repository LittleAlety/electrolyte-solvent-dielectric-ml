# DESIGN03C — Physics sufficiency and designability theory (DESIGN-03C)

- 日期：2026-12-17
- 分支：`design03`；数据：1,737 冻结任务（21 DOI / 79 对 / 193 组）。
- 脚本：`scripts/design03/designability_theory.py`；
  输出：`outputs/design03/{designability_scores.csv, risk_coverage_curves.csv,
  information_level_ablation.csv, minimum_information_map.csv, designability_summary.json}`。

## 1. 信息层级定义

| 层级 | 信息内容 |
|---|---|
| L0 | 分子身份、组成、温度 |
| L1 | 纯组分实验物性或预测物性 |
| L2 | 偶极矩、极化率、密度、摩尔体积 |
| L3 | 氢键、分子间关联、液相取向信息 |
| L4 | 少量混合物实验测量 |
| L5 | 高可信混合曲线或独立验证 |

## 2. 可设计性指标（仅用设计前信息，无测试曲线标签）

对每个任务构造：端点对比度 |ln(e1/e2)|、灵敏度 |F_x|、规则分歧 model_spread 与
rule_spread_x、端点误差代理（CRAFT/M0 端点误差）、适用域距离 max Tanimoto to n=79 训练集、
插值位置、半宽档。

## 3. 风险预测结果（H303 / H304）

- **全局**：risk_score AUC = **0.631**（弱）；风险—覆盖率曲线：
  - 覆盖 1.00 → 命中 0.557；
  - 覆盖 0.80 → 0.653；
  - 覆盖 0.50 → 0.589；
  - 覆盖 0.15 → 0.789（最高）。
  → **选择性拒绝有改善但不单调、不显著**；H304 只得到部分支持（在低覆盖率时命中提升，
  但 0.5 覆盖率没有达到 ≥90% 的门槛 D3-G3）。

- **特征消融（AUC）**：

| 特征集 | AUC |
|---|---:|
| endpoint_contrast_only | 0.687 |
| **sensitivity_only (F_x)** | **0.856** |
| disagreement_only | 0.719 |
| endpoint_error_proxy (CRAFT/M0) | 0.594 |
| domain_only (Tanimoto) | 0.446 |
| all_design_time | 0.758 |

→ **单一最强指标是解析灵敏度 |F_x|**（AUC 0.856），高于综合 risk_score（0.631）；
  综合分被异方差/符号不一致的特征稀释。

**方向性说明（重要）**：消融表的 `sensitivity_only` 用 +z(|F_x|) 作为风险分，AUC 0.856
表示**高 |F_x|（高对比度）→ 更易失败**；这与 03B 的**物性目标误差**通道一致
（sd(dy) ≈ |F_p|δ ∝ 对比度），而与**组成恢复**通道（sd(dx) ∝ 1/|F_x|，低 |F_x| 更危险）
方向相反。本数据的设计判据是物性目标 ±half_width，因此总体与 protic 上高对比度失败
占主导；综合 risk_score 使用 −z(|F_x|)（按组成恢复直觉）导致 AUC 0.631 低于
sensitivity_only 的 0.856。H301 只判 PARTIAL 的部分原因即两种可靠性方向不同、
当前特征未区分。

**DOI 聚类 bootstrap（21 簇，2,000 次，探索性；未做多重比较校正）**：
F_x AUC 0.856 [0.759, 0.919]；综合 risk_score 0.631 [0.449, 0.801]（CI 跨过 0.5）；
全特征 0.758 [0.613, 0.888]；protic F_x 0.812 [0.696, 0.891]
（`outputs/design03/bootstrap_summary.csv`）。

- **分层**：

| 分层 | n | 命中率 | 风险 AUC | 最强单特征（AUC）|
|---|---:|---:|---:|---|
| aprotic | 333 | 0.919 | 0.179（反号）| F_x 0.488；Tanimoto 0.775；craft_err 0.737 |
| protic | 1305 | 0.507 | 0.653 | **F_x 0.812**；model_spread 0.763；contrast 0.721 |
| water | 99 | 0.000 | NaN（单一类）| — |

→ **protic 体系失败由灵敏度/分歧主导（可预测）**；**aprotic 体系命中率已很高（0.92）**，
  剩余失败主要与适用域（Tanimoto）和端点误差有关，而不是灵敏度。

## 4. 预注册假设判定

| 假设 | 判定 |
|---|---|
| **H301** 灵敏度 + 端点误差决定组成设计风险 | **PARTIAL**：|F_x| 对 protic AUC 0.812；aprotic 上 |F_x| 无效（命中已 0.92）|
| **H302** 充分性体系依赖（不同家族需不同层级） | **SUPPORTED（描述性）**：protic 需 L4 混合测量（S2 命中 0.93 vs S1 0.51），aprotic L1 实验端点已 0.92 |
| **H303** 设计前风险指标预测失败 | **PARTIAL**：全局 AUC 0.63；protic 0.65–0.81；aprotic 反号（低失败率下不可靠）|
| **H304** 选择性拒绝降低失败率 | **PARTIAL**：覆盖 0.15 → 命中 0.79（提升），但 0.5 覆盖仅 0.59，未达 ≥90% 门槛 |

## 5. 诚实边界

- AUC 由单次划分计算，未做聚类 bootstrap/多重比较校正（DESIGN-03 统计标准要求）；
- 风险特征中的 CRAFT/M0 端点误差来自模型预测（设计时可用），但 CRAFT 训练重叠已知；
- 风险—覆盖率在 0.15–0.20 处峰值，样本少（174–261 任务）；
- water 仅 1 对，无法评估；
- 这些指标在**独立 DOI 测试集**上评估，但仍是回顾性（目标由实测曲线构造）。
