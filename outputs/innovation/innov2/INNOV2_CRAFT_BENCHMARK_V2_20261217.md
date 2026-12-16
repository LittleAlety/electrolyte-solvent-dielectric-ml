# INNOVATION-1/2：CRAFT-ε 在外部基准 v2（150 个新分子）上的评测

- 基准：`outputs/innovation/innov1/nbs514_open_benchmark_v2.csv`（188 个新分子，非 CORE 且非 v1；
  167 NBS514 expansion + 10 PubChem + 7 open_data_1 + 4 open_data_2）。
- 运行子集：heavy atoms ≤12 的 **150** 个（其余 38 个大分子未跑，明示分母）；
  CRAFT-ε 148 个成功，**2 个因域限制（<2 碳）失败**：formic acid、hydrogen peroxide。
- 脚本：`scripts/innovation/run_craft_epsilon_benchmark_v2.py`（CRAFT 运行）、
  `analyze_craft_epsilon_benchmark_v2.py`（汇总）。
- 输出：`outputs/innovation/innov2/{craft_epsilon_benchmark_v2.json, craft_epsilon_benchmark_v2_eval.json}`。

## 1. 主结果（148 个 CRAFT 成功；其中 146 个有 M0 预测可配对）

| 指标 | 值 |
|---|---:|
| n（CRAFT 成功）| 148 |
| CRAFT MAE | **1.693** |
| CRAFT RMSE | 3.18 |
| CRAFT bias（craft − exp）| +0.31 |
| CRAFT MAE（146 个有 M0 的子集）| 1.572 |
| M0 MAE（同 146 子集）| **7.496** |
| ΔMAE（CRAFT − M0）| **−5.92**，95% CI [−7.99, −4.47] |
| CRAFT 更好的分子数 | **129 / 146** |

## 2. 按来源（146 个配对子集）

| 来源 | n | CRAFT MAE | M0 MAE |
|---|---:|---:|---:|
| NBS514 expansion | 131 | **1.374** | 6.331 |
| PubChem PUG-View | 9 | **1.202** | 8.592 |
| open_data_1 | 4 | 4.958 | 6.730 |
| open_data_2 | 2 | 14.962 | 80.387 |

## 3. 最大误差（CRAFT）

| 分子 | ε_exp | CRAFT | M0 | CRAFT 误差 |
|---|---:|---:|---:|---:|
| N-methylformamide | 181.0 | 157.99 | 30.98 | **23.0** |
| dihydrolevoglucosenone | 37.0 | 24.19 | NaN | 12.8 |
| N-butyl-2-pyrrolidinone | 32.0 | 23.83 | NaN | 8.2 |
| hexamethylphosphoric triamide | 29.6 | 22.69 | 18.85 | 6.9 |
| 多个支链庚醇 | 2.9–4.5 | ~9.2–9.3 | — | 4.6–6.4 |

## 4. 诚实边界（关键）

1. **这不是对 CRAFT-ε 的独立外部测试**：CRAFT-ε 在 1,393 种文献液体上拟合，**NBS514/基准 v2
   的许多分子很可能在其训练集内**（我们无法访问其训练清单）；因此 MAE 1.69 可能偏乐观。
   我们的 M0 是仅用 n=79 小训练集拟合，因此对比对 M0 不利，**不能据此得出"公平比较"的结论**。
2. benchmark v2 是 compilation-disjoint（vs CORE/v1），但仍是 TMC 归档/NBS 同源，不是独立初级来源。
3. CRAFT 只在 298.15 K 预测（基准 T 289–303 K，偏差小）；只跑 heavy≤12 的 150/188 分子。
4. 与另一会话在 73 个 NBS514 v1 上的外部测试（CRAFT 2.451 vs M0 6.455，65 in-domain）一致：
   CRAFT 在我们的外部分子上远强于 M0——但目前不能证明它对 CRAFT 而言是"真正外部"。
