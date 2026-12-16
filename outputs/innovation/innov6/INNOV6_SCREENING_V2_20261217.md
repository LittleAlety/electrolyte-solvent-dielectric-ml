# INNOVATION-6：用 CRAFT-ε 预测补充 COMBAT 缺测 ε 后的筛选 v2（2026-12-17）

- 脚本：`scripts/innovation/run_craft_epsilon_combat.py`、`analyze_craft_combat.py`
- 输出：`outputs/innovation/innov6/{craft_epsilon_combat.json, innov6_screening_v2.json, innov6_candidates_v2.csv}`

## 1. CRAFT-ε 对 56 个 COMBAT 溶剂的预测与准确度

- 56 个 COMBAT 溶剂全部得到 CRAFT-ε 预测（298.15 K，SMILES→xTB 构象系综）。
- 29 个有实测 De 的溶剂中，剔除已知冲突的 NMA/ACN 后，27 个可比：
  - **MAE 3.63**，bias（CRAFT−De）+1.12，中位误差 2.01。
- 其余 27 个原本缺 De 的溶剂现在有了**模型预测值**（不是实验值，已标注 `eps_source=CRAFT_predicted`）。

## 2. 筛选 v2（eps = 实测 De 优先，缺测用 CRAFT 预测）

与 v1 相同的规则：
- 高 ε 共溶剂：15 ≤ ε ≤ 50，黏度 ≤3，闪点 ≥60 °C，熔点 ≤25 °C，沸点 ≥80 °C
- 低黏稀释剂：ε ≤ 12，黏度 ≤1.5，闪点 ≥30 °C，熔点 ≤25 °C，沸点 ≥80 °C

| 类别 | 数量 | 说明 |
|---|---:|---|
| 高 ε 共溶剂（全部满足）| **6** | v1 的 5 个实测（TMP、DMI、DMSO、DMF、DMA）+ **MEIM**（1-甲基咪唑，ε=CRAFT 预测 33.9）|
| 低黏稀释剂 | **2** | EEE、DEGDME（实测）|
| **合计（仅严格规则）** | **8** | 其中 7 个实测 ε、1 个 CRAFT 预测 |

新增候选：**MEIM**（1-methylimidazole）：ε_CRAFT=33.92（无实测 De），黏度 1.77，闪点 92.2 °C，
熔点 −60 °C，沸点 195.5 °C → 满足高 ε 规则。它的 ε 是模型预测，**不能当作实验数据**；
且 MEIM 是已知溶剂，不是什么新分子。

## 3. 与 v1 的对比

- v1（只用实测 De）：高 ε 5 + 稀释剂 2 = 7（严格规则）；另有 Pareto 前沿分子，并集 12 个。
- v2（允许 CRAFT 补缺测）：严格规则 6 + 2 = 8；新增的只有 MEIM 一个。
- 结论：CRAFT 补值后可靠候选数量仍然很少（8 个严格 + Pareto 并集），**目标 10–20 仍主要受限于
  COMBAT 只有 56 个溶剂与严格物性规则**，不是预测缺失。

## 4. 诚实边界

- CRAFT-ε 是模型预测；对 COMBAT 27 个有实测的溶剂 MAE 3.63（且有训练集重叠未知的风险）；
  MEIM 的 ε 预测可能不准。
- COMBAT 数据本身存在 NMA/ACN 冲突（已排除出准确度统计）与黏度异常值（DPS 5432、EMS 4.75e6）。
- 所有候选都是已公开研究的溶剂；此表是筛选演示，未经电解液实验验证；纯溶剂物性 ≠ 电解液性能。
- 候选文件 `innov6_candidates_v2.csv` 明确包含 `eps_source` 列（measured_De / CRAFT_predicted）。
