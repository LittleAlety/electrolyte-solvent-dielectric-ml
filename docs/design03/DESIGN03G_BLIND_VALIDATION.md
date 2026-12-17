# DESIGN03G — Strictly frozen retrospective blind validation (DESIGN-03G)

- 日期：2026-12-17
- 分支：`design03`；脚本：`scripts/design03/blind_validation.py`；
  输出：`outputs/design03/{frozen_design_tasks.csv, frozen_design_predictions.csv,
  blind_validation_results.csv, blind_validation_summary.json}`。

## 1. 冻结与解封

- **Holdout DOIs**（确定性选择：独立测试集 22 个 DOI 中字典序最后 4 个）：
  `10.1016/j.tca.2010.04.013`、`10.1016/j.tca.2016.03.002`、`10.1021/acs.jced.5b00256`、
  `10.1021/acs.jced.8b00217`。
- 冻结字段：task_id、分子、T、目标 ε、x_rec、ε 预测与区间、置信度、信息层级、所需实验、
  风险分、规则、模型版本、数据哈希、git commit。
- 解封后评估（预算 0 与 1）：命中率、偏差、区间覆盖。

## 2. 结果（189 任务 × 2 预算）

| 预算 | n | 命中率 | 平均偏差 | 区间覆盖 |
|---|---:|---:|---:|---:|
| 0 | 189 | **0.598** | 2.13 | 0.143 |
| 1 | 189 | **0.984** | 0.28 | 0.746 |

分层：aprotic 18 任务命中 1.000；protic 360 任务 0.781（合并预算）。
→ 预算 1（固定 x=0.5 校准）把命中率从 0.60 提到 0.98；但**区间覆盖仅 0.14（预算 0）/
0.75（预算 1）**，说明 ±0.5 的区间严重过窄（未校准）。

DOI 聚类 bootstrap（仅 4 个 DOI 簇，2,000 次，探索性）：预算 1−0 命中差 0.386
（CI [0.250, 0.741]）、区间覆盖率差 0.603（CI [0.429, 0.952]）；簇数太少，CI 仅作
量级参考（`bootstrap_summary.csv`）。

## 3. 诚实边界

- **回顾性盲测**（retrospective blind）：holdout DOI 未用于拟合，但曲线本来就是公开的 →
  **不是前瞻实验验证**；G5/G6 仍 NOT_ACHIEVED；
- 区间覆盖不足（0.14/0.75）→ 预测区间需要重新校准（当前 ±0.5 是设计容差，不是统计区间）；
- holdout 只有 4 个 DOI、189 任务；aprotic 仅 18 任务。
