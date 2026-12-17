# DESIGN01 COMPLETION REPORT — DESIGN-01 (Reliable Inverse Design of Solvent Mixtures under Limited Physical Information)

- 日期：2026-12-17
- 分支：`design01`（从 `main` `3f45f34` 切出；`d005557` 是其祖先）
- 历史冻结结论保持：G2 FAIL、G5/G6 NOT_ACHIEVED；v7.7 状态未覆盖。

## 1. 本轮完成的工作包与产物

| 工作包 | 产物 | 状态 |
|---|---|---|
| D01-A 训练重叠审计 | `TRAINING_OVERLAP_AUDIT.md`、`outputs/design01/{training_overlap_audit.*, craft_training_1393.json, craft_excluded_17.json, craft_b_class_external.json}` | **DONE**：CRAFT 1393 训练清单取得；A/B 分类；**B 类外部重新评估** |
| D01-A2 独立测试集 | `INVERSE_DESIGN_BENCHMARK.csv`、`outputs/design01/{independent_mixture_testset.*, design01_dev_freeze.json}` | **DONE**：22 个新 DOI、83 体系、205 组、2,788 点；开发数据冻结 |
| D01-B 端点误差分解 | `ENDPOINT_ERROR_DECOMPOSITION.md`、`outputs/design01/{endpoint_error_decomposition.json, endpoint_error_by_stratum.json}` | **DONE** |
| D01-C 设计基准 | `outputs/design01/{inverse_design_tasks.csv, inverse_design_benchmark.json, design_benchmark_results.csv, design_benchmark_summary.json}` | **DONE**：1,490 冻结任务；命中率/偏差/覆盖/成本 |
| D01-D 实验信息设计 | `EXPERIMENT_ACQUISITION_STUDY.md`、`outputs/design01/{experiment_acquisition_results.csv, experiment_acquisition_summary.json}` | **DONE** |
| D01-E 实际溶剂设计 | `BLIND_DESIGN_RESULTS.md`、`VALIDATED_DESIGN_CASES.md`、`outputs/design01/{blind_design_results.csv, blind_design_summary.json}` | **DONE（无新实验验证）** |
| D01-F MD 资源控制 | 本报告 §5 | **DONE（仅分析，未追加计算）** |
| CLI | `scripts/design01/inverse_design.py` | **DONE**（已跑通） |

## 2. 关键结果

### 2.1 训练重叠（D01-A，最重要）

- CRAFT-ε 训练清单（Zenodo 23485588，chcl3 列 **1,393** 分子；acetone 列 1,410 = 1393 + 17 被剔除）：
  - `dielectric_v04` 247 中 **182 (73.7%)** 在训练清单；
  - `nbs514_v1` 73 中 **57 (78.1%)**；
  - `benchmark_v2` 188 中 **155 (82.4%)**；
  - `COMBAT` 56 中 **28 (50.0%)**；
  - `CORE239` 239 中 **215 (90.0%)**；
  - `g_eff n=79` 79 中 **75 (94.9%)**。
- → 过去把 CRAFT-ε 在 NBS514/benchmark v2/COMBAT 的 MAE（2.45 / 1.69 / 3.63）称为
  “独立外部”是不准确的；这些多为 **A 类（训练重叠）**。
- **B 类（确认不重叠）重新评估**（`craft_b_class_external.json`）：
  - benchmark v2 B 类 19 个：CRAFT MAE **2.32**（A 类 128 个 1.61）；
  - NBS514 v1 B 类 8 个：CRAFT MAE **2.31**（A 类 57 个 2.47）；
  - COMBAT B 类 4 个：CRAFT MAE 3.66（A 类 23 个 3.63）。
  → **B 类 MAE 仍约 2.3–3.7**（不是 1.7），但样本小（19/8/4）。
- Bouteloup–Mathieu 2019 ESI Table S1：RSC 403，**未取得原文**（PARTIALLY_RESOLVED）。

### 2.2 独立测试集（D01-A2）

- 从 ThermoML 全归档取 **未用于任何模型选择的 22 个 DOI**：83 体系 / 205 (DOI,pair,T) 组 / 2,788 点；
  - aprotic（无水、无 HBD）554 点 / 17 对；protic 2,036 点 / 65 对；water 198 点 / 1 对。
- 开发集（dev 36 对/13 DOI + innov3 new 20 对/6 DOI）冻结，不再调参。

### 2.3 端点误差分解（D01-B）

- S0（M0 端点）组等权 MAE **8.38–8.47**（三分层 6.0–9.9）；
- S1（实验端点）组等权 MAE：mole 2.58 / Lichtenecker 1.85 / Looyenga 1.84 / CM 2.42；
  - aprotic：Looyenga **0.10**、Lichtenecker 0.16（mole 0.35）；
  - protic：Looyenga **1.77**、Lichtenecker 1.99（mole 2.35）；
  - water：CM 0.56（1 对）。
- **结论：设计误差主要由端点误差主导（约 3–5 倍于混合规则误差）**；无水中性体系上
  混合规则误差很小。
- S2（1/3 点 Redlich–Kister 校准）：组 MAE 0.536 / 0.084。

### 2.4 设计基准与获取研究（D01-C/D）

- 冻结任务 1,490（x*∈{0.3,0.5,0.7}、3 档区间、预算 0/1/3）。
- 预算 0：S1 Lichtenecker 命中 0.622 / Looyenga 0.617 / CRAFT 端点 0.13–0.19 / M0 端点 0.02。
- 预算 1：**S2 RK1 0.933**（P3/P4 获取 0.945 vs 固定 0.933）。
- 预算 3：**S2 RK2 0.999**（固定等间隔优于最大分歧 0.969）。
- **诚实**：增益主要来自“用了少量测量”本身，获取策略的额外增益较小且无一致最优。

### 2.5 实际设计（D01-E）

- aprotic 体系（37 组/13 对/111 任务）：**S1 + Lichtenecker 命中 0.910（偏差 0.31）**、
  Looyenga 0.892（偏差 0.18）；CRAFT 端点 0.13–0.19；M0 端点 0.02。
- 全部为已知溶剂的**组成设计**；**无独立实验验证**；黏度约束 NOT_TESTABLE。

## 3. 验收对照

| 目标 | 结果 |
|---|---|
| ≥3 个独立体系盲测组成设计 | **13 对 / 37 组 / 111 任务**（aprotic，独立 DOI）→ 达成 |
| ≥1 个有独立验证证据的设计案例 | **未达成**：无新实验；仅有留出 DOI 的盲测插值 |
| 3–5 个后续候选体系 | 已列出 5 个（cyclohexane+cyclopentanone、hexane+DME、heptane/hexane+2-chloro-2-methylpropane 等），均为已知体系 |
| 独立体系/来源为统计单位 | 按 (DOI,pair,T) 组评估；未做 bootstrap CI（后续） |
| 不宣称普适方法 | 明确限定在 aprotic 二元、ε span≥3、已知溶剂 |

## 4. CLI

`python scripts/design01/inverse_design.py --s1 DMSO --s2 EEE --target 20 --endpoint-source experimental --eps1 46.5 --eps2 5.7`
→ 输出推荐组成、预测 ε、区间（±7.46 CRAFT / ±18.03 M0）、适用域、所需实验、风险标志。
（已实测运行通过；支持 `--calib-points` 做 RK 校准。）

## 5. D01-F MD 资源控制

- 已有 2 ns/4 ns methanol、1 ns/2 ns bromobenzene（200 ps–4 ns，多种子）。
- 2 ns methanol 两种子 ε_MD 17.712/17.121（3.4%），4 ns 18.582（n_eff 114.8）；
  bromobenzene 2 ns 两种子 3.514/3.308（6.0%），跨 1–2 ns 3.14–3.63；
  固定电荷力场低估 ε 约 0.5–0.65×；M5（MD g）30.9–33.6 / 6.16–7.12（n=2，口径未统一）。
- **结论：不再追加 MD**。MD 目前不能回答 DESIGN-01 的设计问题（端点误差主导设计误差，
  而 MD 在 2–4 ns 仍未收敛且固定电荷系统偏差 ~2×）；只有能改变设计判断的明确机制问题
  才值得追加计算。

## 6. 诚实边界（必须保留）

1. **无新实验**；所有“盲测”指标签未参与推荐，不是独立实验验证。
2. 独立测试集来自同一 ThermoML 归档的新 DOI；纯组分 ε 来自同 DOI 端点（S1 条件场景）。
3. CRAFT-ε 训练清单已取得 → A/B 分类；**B 类样本很小（19/8/4）**；C 类不存在于本轮数据，
   但新数据默认 C 类。
4. 黏度约束 NOT_TESTABLE；无盐混合物 ≠ 电解液性能；无新分子发现。
5. Bouteloup–Mathieu ESI 未取得；CRAFT 训练清单的 BM/PM 来源分解（699/210/484）仅来自论文文本。
6. S2 的命中含“在该体系内买了 1/3 个测量”的信息；获取策略的额外增益小且无一致最优。

## 7. 提交

- 分支 `design01`；文件：`DESIGN01_MASTER_PLAN.md`、`TRAINING_OVERLAP_AUDIT.md`、
  `INVERSE_DESIGN_BENCHMARK.csv`、`ENDPOINT_ERROR_DECOMPOSITION.md`、`BLIND_DESIGN_RESULTS.md`、
  `EXPERIMENT_ACQUISITION_STUDY.md`、`VALIDATED_DESIGN_CASES.md`、`DESIGN01_COMPLETION_REPORT.md`、
  `scripts/design01/*`、`outputs/design01/*`。

---

## 8. DESIGN-01.1 修正（2026-12-17）

外部复核发现并已修正的问题见 `DESIGN01_1_CORRECTION_REPORT.md`；关键更正：

1. **撤回**“盲测端点分子不在 CRAFT 训练清单”的表述——11/11 都在（A 类）；独立测试集
   59 个端点分子中 54 个在训练清单。
2. 任务分母统一：**1,737 唯一基础任务**（579 组×x* 点 × 3 半宽档），预算 0/1/3 展开 5,211 行；
   原 1,490/1,737/5,211 混用已修正（x* 映射到同一实测点只计一次）。
3. 体积分数 `phi1` 改为**由实验密度（±5 K）理想混合**计算（2,740 行 density；48 行回退 x）；
   原 `phi1=x1` 的混合规则数值已重算（S1 vol_linear 1.653 最好，Lichtenecker 2.372，
   Looyenga 1.939，mole 2.579）。
4. 获取策略 P3/P4 重写为不同策略；**固定等间隔在两个预算下都最好**（1 点 0.934、3 点 0.999）；
   原“P3/P4 略优”的结论**撤回**。
5. 1 点 RK 校准改为只拟合 a1（与 3 点一致的参数化）；3 点对 3 系数过拟合风险仍在。
6. 修正后关键数字：
   - 设计基准（预算 0，命中率）：S1 Looyenga 0.557、Lichtenecker 0.511、CRAFT 0.350–0.389、M0 0.170–0.185；
   - 盲测 aprotic（333 任务）：S1 Looyenga 0.919、CRAFT 0.360–0.396、M0 0.196；
   - **三来源共同 306 任务**：S1 Looyenga 0.941 vs CRAFT 0.366 vs M0 0.196；
   - S2：1 点 0.934、3 点 0.999（同体系内插值）。
7. 未修正项：**无独立实验验证**（仍 NOT_ACHIEVED）；黏度约束 NOT_TESTABLE；
   Bouteloup–Mathieu ESI 未取得；B 类样本很小。
