# DESIGN-04 DATA PROVENANCE

- 日期：2026-12-17；分支 `design04`（基线 `design03` `0e048bc`）。
- 原则：**不伪造数据/文献/MD/实验**；所有数值来自仓库内冻结数据、第一仓库只读交接文件、
  公开文献（仅用于查新）；本阶段**未开展新实验、未运行新 MD、未向 HPC 提交新作业**。
- 输出/脚本/文档哈希见 `docs/design04/SHA256SUMS.txt`；输入哈希见下与
  `outputs/design04/cross_repo/cross_repo_audit.json`。

## 1. 本仓库输入（只读）

| 文件 | 用途 |
|---|---|
| `outputs/design01/independent_mixture_testset.csv`（2,788 点 / 22 DOI / 83 对 / 205 组） | 独立介电测试（模型确认、设计任务、WP04C/E） |
| `outputs/design01/inverse_design_tasks.csv`（1,737 基础任务 × 3 预算 = 5,211 行） | 设计任务（WP04B/E/G） |
| `outputs/design01/design_benchmark_results.csv` | 端点模型/规则基准结果（WP04B） |
| `outputs/design01/testset_endpoint_{craft,m0}_predictions.json` | CRAFT/M0 端点预测与残差（WP04B/C） |
| `outputs/design01/testset_endpoint_smiles.json`、`craft_training_1393.json` | 分子结构 / CRAFT 训练重叠审计 |
| `outputs/b750_completion/mixtures/mixture_cm_corrected.csv`（2,278 点 / 13 DOI / 36 对 / 31 分子） | dev 训练/校准（**从不用于最终确认**） |
| `outputs/innovation/innov3_new_mixtures/new_mixture_predictions.csv`（294 点 / 6 DOI / 20 对） | 次要诊断（不并入确认集） |
| `outputs/design02/binary_viscosity_candidates.csv`（111,664 行 / 2,114 对 / 786 DOI） | 二元黏度扫描源（WP04D） |
| `outputs/design02/design02d_candidates.csv`（90 候选） | WP04A 计数审计 / WP04H 候选背景 |
| `data/dielectric_v04.csv`（248 行 / 247 分子） | 纯组分 ε 标签（WP04F） |
| `data/viscosity_v02.csv`（42,941 行 / 1,228 分子） | 纯组分黏度标签（WP04D/F） |
| `data/density_v01.csv`（182,154 行） | 纯密度 / 摩尔体积（φ、冻结候选） |
| `data/raw/thermoml_full/_work/parsed_dielectric_rows.csv` 等 | DESIGN-01 已有来源；本轮不重新爬取 |
| `outputs/design03/*` | DESIGN-03 审计对象/D3 对照（WP04A/B/C/E） |

## 2. 第一仓库输入（只读副本；未修改原仓库）

- 原仓库：`E:/Claude Code/电解液溶剂-HB/电解液溶剂HB-Code`；本轮审计时 HEAD = `c21d441`
  （OPEN RESEARCH 2.2 round 2）；历史基准 2.1 = `0fcac62`。
- 只读复制到 `data/design04/repoA_handoff/`：
  `core239_microphysics.csv`（239）、`w21_246_microphysics.csv`（246）、
  `cross_repo_identity_union.csv`（360）、`descriptor_provenance.csv`（81）、
  `descriptor_applicability_domain.csv`（8）、`identity_conflicts.csv`、
  `feature_leakage_audit.md`、`CROSS_REPO_HANDOFF_2_1.md`、`CROSS_REPO_HANDOFF_2_2.md`。
- 复制前文件哈希记录在 `outputs/design04/cross_repo/cross_repo_audit.json`（例如 union
  sha256 `3f27098c...`，core239 `a93fde5a...`，w21 `c827673f...`）。
- 使用规则（来自 handoff 2.1/2.2）：按 InChIKey join；salt/ion pair（27）与 neutral complex
  （1）不进入中性主分析；Li 特征仅用于合法中性供体（156，donor_atoms>0，排除 2 个负
  Li Mulliken 态）；`target_*`、legality/EA 不作为特征；不混用方法层绝对量级；
  GFN2 gap 仅排序代理，不是电化学窗口。

## 3. 文献（仅查新；不进入数值拟合）

`NOVELTY_AND_COMPETING_RESEARCH.md` 中列出的 12+ 个公开来源（CRAFT-ε、Looyenga 1965、
Bouteloup & Mathieu 2019、Kirkwood–Fröhlich PCCP 2011、Redlich–Kister、Grunberg–Nissan/
Eyring、GSDS、主动学习、conformal QSAR、NeurIPS 2026 等）仅用于竞争研究对比与可证伪
条件；**没有从网页提取数值进入训练/测试**。检索日期 2026-12-17；不是系统综述。

## 4. 派生输出（`outputs/design04/`）

| WP | 目录/文件 | 说明 |
|---|---|---|
| common | `common/{dev_mixture.csv, test_mixture.csv, dev_tasks.csv, dev_tasks_base.csv}` | 统一数据/任务（dev 1,341 任务；test 沿用 design01 冻结 1,737） |
| 04A | `audit/*` | 41 项审计、有限差分、修正灵敏度、误差矩阵重算 |
| 04B | `error_theory/*` | 修正灵敏度/精度、dev 规则误差、残差池、验证、边界、D4-G1 场景、修正误差矩阵 |
| 04B | `risk/*` | dev/test 任务标签与特征、7 特征集风险模型、校准/覆盖、预测 |
| 04C | `nonideal/*` | dev/test 预测、M0–M8 benchmark、模型规格、失败体系、逐 DOI 误差 |
| 04D | `viscosity/*` | matched systems（A/B/C/D 分层）、联合数据集、模型 benchmark、预测、联合设计、H403 |
| 04E | `acquisition/*` | 策略基准、共形覆盖、命中概率校准、最小信息表、逐任务不确定性 |
| 04F | `cross_repo/*` | 特征表（360）、A0–A7 消融（ε/黏度/混合/风险）、审计 JSON |
| 04G | `multiproperty/*` | 联合设计评估（207 任务）、冻结候选回顾性验证、摘要 |
| 04H | 无 MD 数据 | `MD_MECHANISM_VALIDATION.md` 记录 BLOCKED；无轨迹/无新结果 |
| 04I | `docs/design04/FROZEN_CANDIDATE_FORMULATIONS.csv` | 5 个候选冻结文件；验证输出在 `multiproperty/frozen_candidate_validation.csv` |
| 04J | 文档/图/测试 | 见 `docs/design04/`、`tests/test_design04.py`、`docs/design04/figures/` |

## 5. 数据划分与防泄漏声明

- **dev**（13 DOI / 36 对 / 2,278 点）只用于拟合/校准/选模；**独立测试**（22 DOI / 83 对 /
  2,788 点）只用于确认；目标体系未测混合曲线、真实设计误差、x* 均未作为设计前风险特征
  （WP04B/E）；WP04B 风险模型与 WP04E 策略/共形校准均只在 dev 上训练或校准。
- dev 任务 1,341 个（12 个任务 DOI）由与 DESIGN-01 相同规则在 dev 曲线上构造；test
  1,737 个沿用冻结任务（21 DOI）。dev 与 test 的失败率显著不同（0.144 vs 0.443），
  这是 D4-G3 校准失败的主要原因，已如实报告。
- WP04C 模型在 dev 上训练与选模；独立测试只做确认（M5 基线、M6/M7/M8 对比）。
- WP04D 黏度模型训练不使用被评估体系；Tier A/B 定义严格（同 DOI/pair/T），Tier C/D
  单独标注，不混合。
- WP04F 标识/QC 过滤后的主分析只含 neutral 分子；A6 complete-case 88 个（ε）/59 个（黏度）；
  盐/配合物/非法 Li 态不进主分析；所有 feature set 使用相同分子、相同折叠、相同模型。
- WP04I 冻结文件在读取测量曲线评分之前写出；但现有测量曲线早已公开，因此证据等级
  **只有 5（回顾性）**；不宣称前瞻验证；D4-G8 NOT_ACHIEVED。

## 6. 未产生的数据（诚实边界）

- 无新实验、无新 MD、无新 HPC 作业（仅既有用户作业状态）、无新网络抓取数值；
- 无新电解液/盐体系数据；所有候选为已知中性溶剂二元混合物；
- 无新电化学窗口/稳定性实验；Repo A 氧化相关量仅按适用域作为排序代理；
- 文献 CRAFT-ε/GSDS 等只读元数据，没有复制其数据。
