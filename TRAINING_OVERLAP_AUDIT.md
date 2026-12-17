# TRAINING OVERLAP AUDIT — DESIGN-01.1（修正版）

- 日期：2026-12-17
- 结论口径：**A = 确认训练重叠；B = 确认训练不重叠；C = 训练重叠未知**。C 类不称严格外部。

## 1. CRAFT-ε 训练清单（Zenodo 23485588，chcl3 列 1,393 分子）

- 论文 arXiv:2610.28850v2 §3.1：1,393 种纯液体 = Bouteloup–Mathieu 2019 实验值 +
  Rueben 2023 微扰理论值；699 仅 BM、210 仅 PM、484 两者；剔除 <2 碳、气体、6 个单独条目。
- 从 Zenodo 记录 23485588（CC-BY-4.0）的 `conformer_results_paper.zip`（3.5 GB，33,824 条目）
  通过 ZIP 中央目录 + Range 请求逐条取得 SMILES：**chcl3 列 1,393**（acetone 列 1,410 =
  1,393 + 17 被剔除分子，已单独取出核对）。
- 产出：`outputs/design01/{craft_training_1393.json, craft_excluded_17.json, craft_training_list_manifest.json}`。

## 2. 重叠结果（InChIKey 级）

| 数据集 | n | 在 CRAFT 训练清单 | 被剔除 | 不在清单 | 比例 |
|---|---:|---:|---:|---:|---:|
| `dielectric_v04` | 247 | 182 | 1 | 64 | 73.7% |
| `nbs514_v1` | 73 | 57 | 0 | 16 | 78.1% |
| `benchmark_v2` | 188 | 155 | 1 | 32 | 82.4% |
| `COMBAT` | 56 | 28 | 0 | 28 | 50.0% |
| `CORE239` | 239 | 215 | 1 | 23 | 90.0% |
| `g_eff n=79` | 79 | 75 | 0 | 4 | 94.9% |
| **独立混合测试集端点** | **59** | **54** | 0 | 5 | **91.5%** |
| **盲测设计任务端点** | **11** | **11** | 0 | 0 | **100%** |

benchmark v2 按来源：NBS514 expansion 142/167、PubChem 9/10、open_data_1 2/7、open_data_2 2/4。

## 3. 修正与后果

1. **撤回** DESIGN-01 报告“盲测分子不在 CRAFT 训练清单中”的表述：11/11 盲测端点分子都在
   训练清单中（A 类）。已加 `craft_class_endpoints` 列。
2. 过去把 CRAFT-ε 在 NBS514/benchmark v2/COMBAT 的 MAE（2.45/1.69/3.63）称为“独立外部”
   也不准确——多为 A 类。
3. **B 类（确认不重叠）重新评估**（`craft_b_class_external.json`）：
   benchmark v2 19 个 B 类 CRAFT MAE 2.32（A 类 128 个 1.61）；
   NBS514 v1 8 个 B 类 2.31（A 类 57 个 2.47）；COMBAT 4 个 B 类 3.66（A 类 23 个 3.63）。
   → CRAFT 仍是强基线，但真正未见分子上的大规模独立评估仍缺。
4. **Bouteloup–Mathieu 2019 ESI Table S1**：RSC 403，未取得原文（PARTIALLY_RESOLVED）。
