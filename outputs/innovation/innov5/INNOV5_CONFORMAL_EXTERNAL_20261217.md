# INNOVATION-5：M0 与 CRAFT-ε 的共形区间外部覆盖检验（2026-12-17）

## 1. 方法

- **校准集**：n=79（M0 的 LOOCV 绝对残差；来源 `innov5_sufficiency_prototype.json`）；
  n=77（CRAFT-ε 成功分子的绝对残差）。
- **区间**：±q90，q90 为校准残差的 90% 分位数（名义 90% 覆盖）。
- **外部检验集**：benchmark v2（`nbs514_open_benchmark_v2.csv`；188 新分子，
  与 CORE、v1 均不重叠；compilation-disjoint）。
- 脚本：`scripts/innovation/innov5_conformal_external.py`；输出：`outputs/innovation/innov5/conformal_external_v2.json`。

## 2. 结果

| 模型 | 校准 n | q90 半宽 | 外部 n | 外部覆盖率 |
|---|---:|---:|---:|---:|
| M0（结构 ridge）| 79 | 18.034 | 184（4 个无预测）| **92.93%** |
| CRAFT-ε（M3）| 77 | 7.458 | 148（heavy≤12 且 CRAFT 成功）| **97.30%** |

## 3. 解读

- 用 n=79 的 LOOCV 残差做共形校准，M0 的 ±18.03 区间在外部 benchmark v2 上覆盖 92.9%
  （略高于名义 90%）；CRAFT-ε 的 ±7.46 区间覆盖 97.3%（过覆盖，区间仍宽）。
- 形式上，"共形保证"要求校准与外部分子可交换（exchangeable）；这里校准来自同一
  ThermoML/NBS 语料、外部也是 compilation-disjoint 但同源家族，严格 exchangeability 不成立
  ——因此这些覆盖率只能作为**经验检查**，不是理论保证。
- CRAFT-ε 的 q90 校准在 n=77 上（其训练集重叠未知，可能偏乐观）；它在外部 v2 上
  覆盖率 97%（区间较宽，决策价值有限）。
- 结论：**两种模型的共形区间在外部集上都没有出现严重欠覆盖**；但区间宽度（M0 ±18、
  CRAFT ±7.5）对实际筛选仍太宽，需要更大的数据或更条件化的不确定性。

## 4. 诚实边界

- benchmark v2 是 compilation-disjoint 但同源编译（非独立初级来源）；
- CRAFT 训练集重叠未知；
- 未做条件化（按家族/温度/ε 区间）覆盖率；
- M0 外部 n=184（4 个分子 M0 无预测 → 未计入覆盖率）。
