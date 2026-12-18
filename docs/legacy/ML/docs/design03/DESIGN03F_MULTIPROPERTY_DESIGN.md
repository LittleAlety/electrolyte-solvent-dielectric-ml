# DESIGN03F — Dielectric–viscosity joint design (DESIGN-03F)

- 日期：2026-12-17
- 分支：`design03`；脚本：`scripts/design03/joint_design.py`；
  输出：`outputs/design03/{joint_property_dataset.csv, joint_data_provenance.csv,
  viscosity_model_benchmark.csv, joint_feasibility_regions.csv,
  multiproperty_pareto_front.csv, design03f_summary.json}`。

## 1. 联合数据分层（严格区分）

| 层 | 定义 | 行数 | 体系 |
|---|---|---:|---:|
| **Tier A** | 同 DOI、同 pair、同 T、同 x | **49** | **7（3 DOI）** |
| Tier B | 不同 DOI 但同 pair/T/x | 0 | — |
| Tier C | 同 pair/T，黏度经 x 插值 | 0 | — |
| Tier D | 仅体系匹配 | 介电 58 对 / 黏度 2,075 对 / 共同 25 对 | — |

- 只有 **7 个体系（3 个 DOI）** 同时有 ε 与黏度同点数据；其余仅体系级匹配（Tier D），
  不用于严格联合验证。
- 全归档二元黏度扫描：111,664 行 / 2,114 对 / 786 DOI（DESIGN-02C）。

## 2. 黏度模型（端点驱动，无混合校准）

在 7 个 Tier A 体系上比较（相对误差 MAE，log 空间）：

| 模型 | 相对误差 MAE |
|---|---:|
| log-linear（Arrhenius）| 0.164 |
| Grunberg–Nissan（G=0）| 0.164（与 log-linear 相同，G=0 退化）|
| Eyring 型 | 0.164 |
| 线性黏度 | 0.403 |

→ **log 线性（Arrhenius）显著好于线性**（0.164 vs 0.403），但仍有 ~16% 的相对误差；
  Grunberg–Nissan 需要交互参数 G（需混合实验校准），本表仅 G=0 基线。

## 3. 联合可行域（21 个任务）

| 指标 | 值 |
|---|---:|
| ε 命中率 | 0.571 |
| 黏度命中率 | 0.095 |
| **同时命中** | **0.095** |
| 仅 ε 可行域宽度 | 0.618（组成区间比例）|
| 联合可行域宽度 | 0.314 |

→ **黏度是联合设计的瓶颈**：即使 ε 命中率 0.57，黏度约束把同时命中压到 0.095；
   联合可行域宽度（0.31）约为 ε 单约束（0.62）的一半。

## 4. 诚实边界

- Tier A 仅 7 体系/49 点（3 DOI）→ 统计功效很低，不能外推；
- 黏度模型误差 ~16%（log MAE 0.164），且无混合校准；ε/黏度误差相关性未做（需更多联合点）；
- 未强行引入第三、第四物性；
- 无新实验；Pareto 前沿（`multiproperty_pareto_front.csv`）为实测点级前沿。
