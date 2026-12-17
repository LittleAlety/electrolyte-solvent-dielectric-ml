# TRAINING OVERLAP AUDIT — CRAFT-ε vs our datasets (DESIGN-01 / D01-A)

- 日期：2026-12-17
- 结论口径：**A = 确认训练重叠；B = 确认训练不重叠；C = 训练重叠未知**。
  **C 类永远不称为严格外部测试。**

## 1. 数据来源

### 1.1 CRAFT-ε 训练清单（已取得）

- CRAFT-ε 论文（arXiv:2610.28850v2，2026-11-13）§3.1：数据集 = **1,393 种纯液体**，
  由 Bouteloup–Mathieu 2019 (BM) 的实验值与 Rueben 2023 的微扰理论相关 (PM) 合并；
  其中 699 仅 BM、210 仅 PM、484 两者都有；按结构合并；剔除 <2 碳分子、常温气体、
  以及 6 个单独剔除条目（Table S4）。
- **训练清单直接从 Zenodo 记录 23485588（CC-BY-4.0）取得**：
  `conformer_results_paper.zip`（3.5 GB，33,824 个条目）。
  - 24 个 ALPB 溶剂列（acetone、acetonitrile、aniline、benzaldehyde、benzene、ch2cl2、
    chcl3、cs2、dioxane、dmf、dmso、ether、ethylacetate、furane、gas、hexadecane、
    hexane、methanol、nitromethane、octanol、phenol、thf、toluene、water）各有
    **1,410** 个分子；**chcl3 列有 1,393 个**（= 论文的 1393 种液体；缺少的 17 个即被剔除的
    分子：<2 碳/气体/6 个单独剔除，已单独取出核对）。
  - 我们用 ZIP 中央目录 + Range 请求逐条取 JSON 头部的 `smiles` 字段，得到
    1,393 个 SMILES（全部成功），转成 InChIKey 作为身份键。
- 产出：`outputs/design01/craft_training_1393.json`（hash→smiles）、
  `craft_excluded_17.json`、`craft_training_list_manifest.json`。

### 1.2 Bouteloup–Mathieu 2019 ESI Table S1

- DOI 10.1039/C9CP01704F；RSC 页面返回 403，`c9cp01704f1.pdf` 404，**本轮未取得 ESI 原文**。
  可从 CRAFT-ε 论文与 Zenodo 清单间接得到 BM 覆盖的分子身份（1,393 清单中 1,183 个至少被
  BM/PM 之一覆盖：699+484），但**不能独立复核 BM ESI Table S1 的逐行数值**。
  → 状态：**PARTIALLY_RESOLVED（身份可得、ESI 原文未得）**。

## 2. 重叠审计结果（InChIKey 级）

| 数据集 | n | 在 CRAFT 训练清单 | 被 CRAFT 剔除 | 不在清单 | 重叠比例 | 分类 |
|---|---:|---:|---:|---:|---:|---|
| `dielectric_v04` | 247 | **182** | 1 | 64 | 73.7% | 混合 A/B |
| `nbs514_v1`（73 新分子）| 73 | **57** | 0 | 16 | 78.1% | 混合 A/B |
| `benchmark_v2`（188）| 188 | **155** | 1 | 32 | 82.4% | 混合 A/B |
| `COMBAT`（56）| 56 | **28** | 0 | 28 | 50.0% | 混合 A/B |
| `CORE239` | 239 | **215** | 1 | 23 | 90.0% | 混合 A/B |
| `g_eff n=79` | 79 | **75** | 0 | 4 | 94.9% | 混合 A/B |

benchmark v2 按来源：

| 来源 | n | 在 CRAFT 训练 |
|---|---:|---:|
| NBS514 expansion | 167 | 142 |
| PubChem PUG-View | 10 | 9 |
| open_data_1 | 7 | 2 |
| open_data_2 | 4 | 2 |

## 3. 直接后果（对历史结论的修正）

1. **此前把 CRAFT-ε 的外部测试（V15/V16/V17）称为“独立外部”是不准确的**：
   - NBS514 v1 的 73 个分子中 **57/73（78%）在 CRAFT 训练清单内**；其“65 in-domain”里
     大多数是 A 类（训练重叠）→ MAE 2.451 不是严格外部结果。
   - benchmark v2 的 148 个里 **155/188 全量中 155 在训练清单**（按 heavy≤12 子集计算同样高）
     → MAE 1.693 也不是严格外部结果。
   - COMBAT 27 个实测中 28/56 在训练清单 → 3.63 亦非严格外部。
   → 这三组数字只能标 **A 类（训练重叠）**，不能作为“CRAFT 在独立分子上的性能”。
2. 我们自己的 M0/M1/M4 训练集（v04 中 182/247 与 CRAFT 训练重叠）不受此影响
   （那是 CRAFT 的训练集重叠，不是我们的）；但我们过去说“benchmark v2 是 compilation-disjoint
   外部基准”需补充：**它对 CRAFT-ε 不是外部**。
3. 可用的**B 类（确认训练不重叠）**分子：
   - dielectric_v04：64 个（不在 CRAFT 清单、也不在被剔除 17 个中）
   - nbs514_v1：16 个
   - benchmark_v2：32 个（其中 NBS514 expansion 25、PubChem 1、open_data_1 5、open_data_2 1）
   - COMBAT：28 个
   - CORE239：23 个
   - g_eff n=79：4 个
   → 这些才是对 CRAFT-ε 的**真正外部**分子（B 类），数量很少。
4. **C 类**：无法判定（无结构/无法映射到 InChIKey）的条目；本审计中所有数据集都已映射
   （未映射数 0），因此没有 C 类分子——但任何**新数据**在对照 CRAFT 清单前默认都是 C 类。

## 4. 产出文件

- `outputs/design01/training_overlap_audit.csv`（逐分子 A/B 标记）
- `outputs/design01/training_overlap_audit.json`（汇总 + 规则）
- 脚本：`scripts/design01/{fetch_craft_training_list.py, build_training_overlap_audit.py}`

## 5. 下一步

- 用 B 类分子（32 + 28 + 16 + 64 去重后）重新评估 CRAFT-ε 的**真正外部**误差；
- 所有后续“外部测试”必须带 A/B/C 分类；C 类不得称严格外部。
