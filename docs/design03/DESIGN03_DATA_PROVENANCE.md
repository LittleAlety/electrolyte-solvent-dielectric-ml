# DESIGN-03 DATA PROVENANCE

- 日期：2026-12-17；分支 `design03`。
- 原则：**本轮不产生任何新实验数据、不新增 MD、不联网抓取新文献数值**；全部数值来自仓库内
  DESIGN-01 / DESIGN-01.1 / DESIGN-02 已冻结产物与公开归档数据的既有扫描结果。所有输入与
  输出的 SHA-256 见 `docs/design03/SHA256SUMS.txt`（输出/脚本/文档）与
  `outputs/design03/design02_reproduction.csv`（关键输入的前 16 位哈希）。

## 1. 输入数据（只读）

| 文件 | sha256 前 16 | 内容 | 用于 |
|---|---|---|---|
| `outputs/design01/inverse_design_tasks.csv` | `734dbf768780ecf9` | 1,737 个基础设计任务 × 3 预算 = 5,211 行（21 DOI / 79 对 / 193 组） | 03A–03G 全部任务级分析 |
| `outputs/design01/independent_mixture_testset.csv` | `444f794befc82826` | 独立混合物测试集 22 DOI / 83 对 / 205 组 / 2,788 点（aprotic 554、protic 2,036、water 198） | 03B 端点/灵敏度、03C 特征、03D 曲线、03E 过量介电 |
| `outputs/design01/design_benchmark_results.csv` | `2651266858c07a63` | DESIGN-01.1 的规则/模型基准结果（S1/CRAFT/M0/S2 × 预算） | 03C 实际结果 `hit`/`abs_dev` 与覆盖率 |
| `outputs/design01/testset_endpoint_craft_predictions.json` | `45000246557f1075` | CRAFT 测试集端点 ε 预测 | 03B 真实残差重采样、03C 端点误差代理 |
| `outputs/design01/testset_endpoint_m0_predictions.json` | `de62ad67f04db520` | M0 测试集端点 ε 预测 | 03B、03C |
| `outputs/design01/testset_endpoint_smiles.json` | `605e3ccbf10a6956` | 测试集分子 SMILES | 03C Tanimoto 适用域 |
| `outputs/design01/craft_training_1393.json` | `38e8dc305fba50af` | CRAFT 训练分子集合（1,393） | 03A 训练重叠审计（11/11 盲测端点、54/59 测试端点属 A 类） |
| `outputs/design02/binary_viscosity_candidates.csv` | `0a2bb449a57c750d` | 归档二元黏度扫描 111,664 行 / 2,114 对 / 786 DOI | 03F 联合数据集来源 |
| `outputs/design02/design02d_candidates.csv` | `ec984fd1a9e23bf6` | 13 体系 × 4 目标的 90 个冻结候选 | 03A 计数审计、03H 候选身份映射来源 |
| `outputs/design02/design_precision_requirement.json` | `0738cb53d267ccda` | DESIGN-02A 精度-命中曲线与阈值 | 03A 复现基线 |
| `outputs/innovation/innov2/innov2_expanded_g_eff.csv` | `750c616431ef6bce` | n=79 训练分子（InChIKey） | 03C Tanimoto 训练集 |
| `data/dielectric_v04.csv` | `e046a3831630e36a` | 纯组分介电数据（SMILES 字段） | 03C Tanimoto 指纹 |
| `CANDIDATE_SOLVENTS.csv` | `0a8d0b2bc45917ba` | 12 个候选溶剂（De/黏度/物性） | 03H 身份映射与 Pareto 预检 |

说明：
- `independent_mixture_testset.csv` 的 DOI 与 dev（13 DOI）、innov3 new（6 DOI）**零重叠**
  （03A 审计复核）；全归档二元介电扫描 25 DOI 中未被任何划分使用的 6 个 DOI 单独列出。
- 目标 `eps_target_center` 由实测曲线在 x* 处构造：这是**回顾性设计任务**的定义，非前瞻目标。
  推荐方法只可见端点（S1/S0）与预算内测量，RK 校准显式排除 x* 与目标点。
- 黏度单位：以 Pa·s 为主；3,095 行为运动黏度 m²/s，按 `prop_name` 保留、未换算（03A/02C）。
- 密度用于体积分数：±5 K 匹配 2,740 行；48 行回退 mole fraction 并标注。

## 2. 派生输出（`outputs/design03/`）

| 工作包 | 文件 | 行数* | 生成脚本 |
|---|---|---:|---|
| 03A | `design02_reproduction.csv` | 5 | `audit_baseline.py` |
| 03A | `multiseed_reproduction.csv` | 5 | `audit_baseline.py` |
| 03A | `task_dependency_audit.csv` | 1 | `audit_baseline.py` |
| 03A | `candidate_count_audit.csv` | 37 | `audit_baseline.py` |
| 03A | `endpoint_error_definition.{md,csv}` | — / 10 | `audit_baseline.py` |
| 03B | `analytic_sensitivity.csv` | 8,685 | `inverse_error_theory.py` |
| 03B | `error_propagation_benchmark.csv` | 13,896 | `inverse_error_theory.py` |
| 03B | `task_precision_requirements.csv` | 8,685 | `inverse_error_theory.py` |
| 03B | `inverse_conditioning_map.csv` | 15 | `inverse_error_theory.py` |
| 03B | `error_propagation_summary.json` | — | `inverse_error_theory.py` |
| 03B | `error_propagation_matrix.{csv,json}` | 34,740 / — | `error_propagation_matrix.py` |
| 03C | `designability_scores.csv` | 1,737 | `designability_theory.py` |
| 03C | `risk_coverage_curves.csv` | 19 | `designability_theory.py` |
| 03C | `information_level_ablation.csv` | 6 | `designability_theory.py` |
| 03C | `minimum_information_map.csv` | 3 | `designability_theory.py` |
| 03C | `designability_summary.json` | — | `designability_theory.py` |
| 03D | `acquisition_strategy_benchmark.csv` | 43,425 | `min_experiments.py` |
| 03D | `acquisition_strategy_summary.csv` | 17 | `min_experiments.py` |
| 03D | `rk_order_stability.csv` | 20,844 | `min_experiments.py` |
| 03D | `minimum_experiment_budget.csv` | 9 | `min_experiments.py` |
| 03D | `experimental_cost_reliability_frontier.csv` | 9 | `min_experiments.py` |
| 03E | `excess_dielectric_analysis.csv` | 205 | `nonideal_mechanisms.py` |
| 03E | `interaction_classification.csv` | 3 | `nonideal_mechanisms.py` |
| 03F | `joint_property_dataset.csv` | 49 | `joint_design.py` |
| 03F | `joint_data_provenance.csv` | 24 | `joint_design.py` |
| 03F | `viscosity_model_benchmark.csv` | 28 | `joint_design.py` |
| 03F | `joint_feasibility_regions.csv` | 21 | `joint_design.py` |
| 03F | `multiproperty_pareto_front.csv` | 10 | `joint_design.py` |
| 03F | `design03f_summary.json` | — | `joint_design.py` |
| 03G | `frozen_design_tasks.csv` | 378 | `blind_validation.py` |
| 03G | `frozen_design_predictions.csv` | 378 | `blind_validation.py` |
| 03G | `blind_validation_results.csv` | 378 | `blind_validation.py` |
| 03G | `blind_validation_summary.json` | — | `blind_validation.py` |
| 03H | `cross_repo_identity_map.csv` | 12 | `cross_repo.py` |
| 03H | `robust_pareto_candidates.csv` | 12 | `cross_repo.py` |
| 03H | `joint_information_requirements.csv` | 1 | `cross_repo.py` |
| 统计 | `bootstrap_summary.csv` | 16 | `bootstrap_summary.py` |

\* 行数不含表头；JSON 无数值行数。另含各脚本运行日志 `*.log`（`outputs/design03/*.log`）。

## 3. 外部仓库（DESIGN-03H）

- 第一仓库 `electrolyte-ranking-stability`（本地目录 `E:\Claude Code\电解液溶剂-HB`）本轮
  **未找到可读 CSV 证据（0 个文件）**，因此没有合入任何第一仓库数值，也没有计算联合加权总分。
- 本仓库能提供的只有第二仓库侧数据（12 个候选的 ε / 黏度 / 物性）与确定性 Pareto 支配计数；
  `joint_information_requirements.csv` 显式列出 12 个候选全部缺第一仓库稳定性证据。

## 4. 未产生的数据（诚实声明）

- 无新实验（D3-G8 NOT_ACHIEVED）；无新 MD（D3-G5 FAIL）；无新 HPC 任务
  （`DESIGN03_HPC_REGISTER.csv`：本会话未提交任何 HPC 作业，仅记录用户既有作业状态）。
- 无新文献数值；所有"模型端点"来自 DESIGN-01 已保存的 CRAFT/M0 预测。

## 5. 校验方法

```bash
cd E:/Claude\ Code/电解质ML/电解质ML
sha256sum -c docs/design03/SHA256SUMS.txt   # 或在 PowerShell 用 Get-FileHash 逐行核对
# 注意：清单按当前 Windows checkout（CRLF）计算；跨平台请先统一换行使字节一致
```
