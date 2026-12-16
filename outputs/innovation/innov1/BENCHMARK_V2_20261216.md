# INNOVATION-1 第三轮：外部基准 v2（188 个新分子，开放文献+NBS514 扩展）（2026-12-16）

## 1. 来源与组装

磁盘上已有但此前未用于创新计划的三套原料：
- `data/raw/nbs514_expansion/expansion_observations.csv`（NBS Circ. 514 expansion track）
- `data/raw/open_data_eps/eps_observations.csv`（CC-BY 开放文献 W17 提取）
- `data/raw/open_data_eps2/observations.csv`（CC-BY / Wikidata，W17）
- `data/raw/pubchem_eps/pugview_eps.csv`（PubChem PUG-View）

经统一字段、拼接、去重：**669 原始行 → 过滤后 188 个分子**。

过滤规则：
- phase=liquid、component_count=1、ε∈(1,200)
- 静态：`frequency_mhz` 为 NaN 或 0（任何非零频率均剔除；open2 的 300 MHz 被排除）
- InChIKey 不在 `dielectric_v04`（CORE）且不在既有 v1 基准（73 个）
- 每个分子保留最接近 298.15 K 的一行

| 来源 | 分子数 | 许可/说明 |
|---|---:|---|
| NBS514 expansion | **167** | public domain（NBS Circ. 514，与 v1 同一编译但不同分子）|
| PubChem PUG-View | 10 | PubChem public domain |
| open_data_1（CC-BY 文献）| 7 | CC BY 4.0 |
| open_data_2（CC-BY/Wikidata）| 4 | CC BY 4.0 / CC0 |
| **合计** | **188** | T 289.15–303.15 K；ε 1.89–181.0（中位 4.49）|

脚本：`scripts/innovation/build_benchmark_v2.py`；输出：
`outputs/innovation/innov1/{nbs514_open_benchmark_v2.csv, .json, m0_on_benchmark_v2.json, m0_on_benchmark_v2_predictions.csv}`。

## 2. M0（结构模型，n=79 训练）在 v2 上的外部检验

| 指标 | 值 |
|---|---:|
| n | 188（无无效 SMILES） |
| MAE | 8.862 |
| RMSE | 15.84 |
| bias | −5.26 |
| 预测为负 ε | **77 / 188（41%）**（非物理） |

**按来源 MAE**：NBS514 expansion 8.00、open_data_1 6.73、open_data_2 **57.35**（仅 4 个分子，含 N-methylformamide ε 181）、PubChem 9.52。

**按家族 MAE**（n）：alcohol 4.55 (29)、aldehyde 14.05 (2)、alkane 6.05 (35)、
**amide 150.02 (2)**、aromatic 7.61 (26)、carboxylic_acid 7.44 (4)、ester 13.83 (27)、
ether 7.70 (17)、halide 8.76 (35)、ketone 7.02 (8)、nitrile 5.19 (1)、phosphate 14.31 (2)。

**最差 10 例**（误差 20–150）：
N-methylformamide（ε 181 → 预测 31.0，误差 150）、Triolein（3.2→−74.5，77.7）、
Tetratriacontadiene（2.82→−40.9，43.8）、1-iodohexadecane（3.5→−24.6，28.1）、
dioctyl sebacate（4.01→−21.7，25.7）等——多为长链分子/酰胺，明显在训练分布外，
且出现大量负预测。

## 3. 家族门控（同 INNOV5 规则）

- 训练集出现过的家族：接受 182（覆盖率 96.8%）；未见家族（amide/aldehyde/phosphate）拒绝 6
- MAE：接受 7.95 vs 拒绝 41.35（接受全部 8.86）
- |err|>10 占比：接受 25.8%（接受全部 27.1%）
- **接受集中仍存在 77.7 的大误差**（Triolein，ester 是训练已见家族）→ "家族见过"
  不够，需要子结构/链长/分子大小覆盖。

## 4. 对 INNOVATION-1 目标的进度

| 目标 | 状态 |
|---|---:|
| 新增中性分子（≥30） | **73（v1）+ 188（v2）= 261**（v2 中 167 来自 NBS514 同一编译；21 来自开放文献/PubChem） |
| 新增二元混合体系（≥10） | **1**（je9002515，仍远不足） |

## 5. 诚实边界

- v2 的 167/188 仍是 NBS514 同一编译（不是独立来源）；开放文献/PubChem 仅 21 个。
- open_data_1/2 与 PubChem 来自 W17 的既有提取，本轮**未重新核对**原始 PDF/XML
  数值与许可声明；许可证列直接取自既有文件。
- open_data_2 的 4 个分子中 N-methylformamide（ε 181）是不寻常的高值，建议再次核对原始
  来源的温度/频率。
- **41% 负预测**说明 M0 线性外推严重失效；需要 ε≥1 物理约束与更细的适用域检查。
- 这些数据**未并入训练**（保持外部独立）；如未来用于训练，必须重新做来源独立划分。


## 6. 数据冲突交叉核对（2026-12-17 补充）

benchmark v2 与 COMBAT 的 InChIKey 交集仅 **2 个**分子：

| 分子 | v2 ε（T）| COMBAT De | 备注 |
|---|---:|---:|---|
| methyl tert-butyl ether (MTBE) | 2.6 (298.15 K) | 4.5 (DeT 缺) | **文献值本身分歧**：2.6 见于溶剂表/厂商 TDS，4.5 见于其他文献表；不是本流程可裁决的冲突，两者均保留但标记 |
| octafluoropentyl tetrafluoroethyl ether | 2.8 | NaN | COMBAT 缺 De |

→ 提醒：benchmark v2 的开放文献子集（21 分子）同样存在文献分歧，使用时需按来源逐条核对；
本报告的 M0 外部误差数字包含这些不确定值。
