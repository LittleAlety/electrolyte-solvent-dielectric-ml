# INNOVATION-1 第二轮：NBS Circ. 514 独立基准 v1 + 结构模型外部检验（2026-12-16）

## 1. 数据源与筛选

来源：`data/processed/nbs514_structure_candidates.csv`（NBS Circular 514 的 215 个
已解析结构化合物；原扫描 `data/interim/nbs514_organic_part1-4.csv`，636 行/626 化合物）。
筛选（`scripts/innovation/build_nbs514_benchmark.py`）：

- `frequency_dependent` 条目剔除（frequency_note：f=4×10^8 / 5×10^8 / 3.6×10^8 cycles/s）；
- 结构完整：SMILES + InChIKey + formula_match=True；
- 与 `data/dielectric_v04.csv` 按 InChIKey 不重叠；**保留**化学排除标签
  （aliphatic halogen、nitro、aldehyde 等）作为字段——这些标签限制"作为电解液候选"，
  不否定介电测量本身。

**结果：73 个新中性分子**（compilation-disjoint），T 293.15–303.15 K，
ε 2.238–114.9，来源质量：three_figures 64 / four_figures 9。
另有 21 个新分子因频变（非静态）被排除。

## 2. 与 CORE 的一致性（证明 NBS514 已在 CORE 中被使用）

NBS514 与 `dielectric_v04` 重叠的 121 个稳定条目中，119 个在 ≤5 K 内有 CORE 温度匹配：

- Pearson r = **0.99995**
- 中位 |Δε| = **0.0**，最大 |Δε| = 0.75
- 116/119 在 0.1 以内，118/119 在 0.5 以内

→ 本地 CORE 已经吸收过 NBS514 的数值（同一编译），所以新基准只是"CORE 未收的
那批化学不稳定/危险分子"，而不是全新的独立实验源。**主来源独立性未核实**。

## 3. 结构模型 M0 的外部检验（n=79 训练 → 73 新分子测试）

模型：RDKit 10 个结构描述符 + T，ridge（α=1.0），训练于
`outputs/innovation/innov2/innov2_expanded_g_eff.csv`（n=79）。脚本：
`scripts/innovation/evaluate_structure_model_nbs514.py`。

| 指标 | 值 |
|---|---:|
| n_test | 73（无效 SMILES 0） |
| **MAE** | **8.464** |
| RMSE | 16.266 |
| bias | −0.829 |
| MAE 95% bootstrap CI | [5.81, 12.11] |
| 用训练均值 ε 的基线 MAE | 9.671 |
| 训练集 LOOCV M0 MAE（参考） | 11.036 |

- 外测试 MAE（8.46）好于训练均值基线（9.67），与训练 LOOCV（11.04）同量级 →
  结构模型对新分子**有一定泛化**，但误差区间很宽。
- **最差 3 个**：
  - Hydrocyanic acid（ε=114.9）预测 22.36 → 误差 **92.5**
  - Tetranitromethane（ε=2.521）预测 82.35 → 误差 **79.8**
  - Nitroglycerin（ε=19.3）预测 38.13 → 误差 **18.8**
  这些都是 nitro / 卤代 / 危险化学，结构上离训练分布远；**适用域外推失败**。

## 4. 对 INNOVATION-1 目标的进度

| 目标 | 本轮后状态 |
|---|---:|
| 新增独立中性分子（目标 ≥30） | **73**（compilation-disjoint；来源为同一旧编译，主来源独立性未核实） |
| 新增独立二元体系（目标 ≥10） | **1**（je9002515；另有 2 个缺端点稀溶液 + 4 个缺端点胺+水） |

纯分子目标已显著超过 30（但来源独立性是弱点）；二元体系仍远不足。

## 5. 诚实边界与下一步

- NBS514 是 1950s 旧编译，与 CORE 有 121 个化合物且数值一致（r=0.99995）→ 不能称为
  "全新独立来源"；只能称"compilation-disjoint"。
- 73 个新分子全部带有化学排除标签（most 为 aliphatic halogen / nitro）；用于介电基准
  可以，但**不能作为电解液候选**。
- 下一步：① 用 OpenAlex/开放文献找**新**的纯液体/二元混合介电数据（带 DOI/表号/物理量/状态）；
  ② 把 NBS514 其余 400+ 未解析化合物做名称→结构（PubChem/OPSIN）和 transcription 核查；
  ③ 对 M0 做化学家族分组外测试与适用域定义（本次最差 3 例正好是域外）。
