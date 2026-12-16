# EXTERNAL VALIDATION REPORT（REPO B 创新计划，2026-12-16，round 6）

本报告汇总截至本轮**所有外部/独立验证尝试**、它们的结论与未通过项。数字均来自仓内
可复现脚本与输出文件；未执行/无法执行的项目明确标注。

## 0. 结论速览

| # | 验证尝试 | 独立程度 | 结论 |
|---|---|---|---|
| V1 | INNOV3 预注册冻结外部 DOI（55 点/5 体系/1 DOI） | 独立 DOI、独立分子对 | **FAIL**：开发集选出的 Looyenga 未复现（0.615 vs Lichtenecker 0.607） |
| V2 | 全归档新发现体系 je9002515（33 点/3 T/1 DOI） | 新 DOI、独立体系 | **FAIL**：Looyenga 4.83 远差于 Lichtenecker 0.527（post-hoc） |
| V3 | NBS514 73 个 compilation-disjoint 分子上测 M0 | compilation 独立、主来源未核实 | **PARTIAL**：M0 MAE 8.46 < 均值基线 9.67，但域外灾难性错误（HCN 92.5、四硝基甲烷 79.8）|
| V4 | INNOV2 g_eff 与原 n=18 结果比对 | 内部一致性 | **OK**：14/18 名称匹配，中位相对差 0.14% |
| V5 | 混合规则外部检验（全归档新 DOI） | — | 与 V1/V2 同，未通过 |
| V6 | INNOV2 物理模型（M2/M4）外部检验 | **无外部数据** | **NOT_TESTABLE**（n=79 均为同分布 LOOCV；外部 73 分子缺 DFT 偶极矩/密度/折射率） |
| V7 | COMBAT 的 8 个新分子上测 M0（De = 相对介电常数） | 二级编译、与 CORE/NBS514 不重叠 | **FAIL**：MAE 17.42，3/8 预测为负 ε（非物理）；另发现 COMBAT 与 CORE 有 2 个数值冲突（NMA、ACN）|
| V8 | 外部基准 v2（188 个新分子）上测 M0 | 混合来源：167 NBS514 同编译 + 21 开放文献/PubChem | **FAIL**：MAE 8.86，bias −5.26，**77/188 负预测**；家族门控仅把接受 MAE 降到 7.95（覆盖 96.8%），大误差仍在 |
| V9 | 新二元体系（20 个，23 组，294 点）上测混合规则 | 同一 ThermoML 归档、不同 DOI（开发集外） | **混合**：组等权 Lichtenecker 3.10 最好（Looyenga 3.48）；含水体系摩尔线性 5.57 最好（Lichtenecker 9.85）；无单一规则占优 |

**总体判定**：本轮**没有**任何模型在真正独立的外部数据上通过预注册的 ≥10% 改善门槛。
唯一有“独立外部分子”验证的是 M0 结构模型（V3），它优于均值基线但在域外严重失效。

## 1. V1 — INNOV3 冻结外部集（预注册）

- 数据：`outputs/b752_mixture/independent_mixture_points.csv`，DOI 10.1021/acs.jced.8b00755，
  55 点、5 个二元体系、298.15 K、全部 PROTIC_PRESENT。
- 结果（体系等权 MAE）：
  - Lichtenecker 0.607（最好传统规则）
  - CM 0.608、Looyenga 0.615、Bruggeman 0.616、power04 0.617、体积线性 0.645、摩尔线性 1.012
  - 开发集最优的 Looyenga → 外部 0.615，**没有改善**；G-I3-C **FAIL**
  - 外部表现最好的 `cm:contrast` 0.394（配对 Δ −0.214，CI [−0.478, +0.035]，3/5 改进），
    但它在开发集差（LOBO 1.027），**模型排序反转**。
- 功效：仅 5 个体系、1 个 DOI、1 个温度、全 PROTIC → 统计功效极低。

## 2. V2 — 全归档新发现的独立体系（post-hoc）

- 体系 10.1021/je9002515（N-methylacetamide + N,N-dimethylethanamide），
  110 点/10 T/x∈[0,1]；取密度可匹配的 3 个温度（303/313/323 K，33 点）。
- 结果（MAE）：Lichtenecker **0.527**、Looyenga **4.830**、power04 5.753、CM 11.30、
  体积线性 14.02、摩尔线性 17.76。
- **Lichtenecker 远优于开发集选出的 Looyenga**；高 ε 对比 + 强氢键体系上幂平均失效。

## 3. V3 — NBS514 73 个新分子的 M0 外部测试

- 训练：n=79（`innov2_expanded_g_eff.csv`）；测试：73 个 compilation-disjoint NBS514 静态分子
  （T 293–303 K，ε 2.2–114.9）；仅 M0（结构+T，ridge）可评估。
- 结果：MAE **8.46**（CI [5.81, 12.11]）、RMSE 16.27、bias −0.83；
  训练均值基线 MAE 9.67；训练 LOOCV M0 MAE 11.04。
- 最差 3 例：HCN（ε=114.9→预测 22.4，误差 92.5）、四硝基甲烷（ε=2.52→预测 82.4，误差 79.8）、
  硝化甘油（ε=19.3→预测 38.1，误差 18.8）。
- 适用域诊断：AD 距离与外部误差 **Spearman −0.02**；AD 阈值拒绝 31 个后保留 MAE 8.85 >
  被拒 7.94 → **全局描述符距离不能作为 L4 判据**。
- 边界：NBS514 与 CORE 重叠 121 个化合物且 r=0.99995（CORE 已吸收该编译），
  73 个新分子为 compilation-disjoint 但主来源独立性未核实。

## 3b. V7 — COMBAT 数据集外部检验（8 个新分子）

- 来源 `data/external_raw/combat/data.csv`（56 溶剂，De = 相对介电常数）。29 个有 De：
  21 个在 dielectric_v04 中、**8 个是新分子**（与 NBS514 73 个也不重叠）。
- 与 CORE 重叠的 21 个里 19 个 De 一致，但 **NMA 3.97 vs 178.47（差 −174.5）**、
  **ACN 22.23 vs 37.50（差 −15.27）** → COMBAT 的 De 有两个明显冲突值，需逐条核查。
- M0（n=79 训练）在 8 个新分子上：**MAE 17.42**、RMSE 20.33、bias −15.55；
  其中 **3/8 预测为负 ε**（EEE −8.13、DMS −0.20、DMDS −19.08），全 56 个溶剂中 17 个预测为负。
- 重叠 21 个上 M0 MAE 14.85。结论：**M0 外部可靠性差、存在非物理解**；
  失败集中在砜/亚砜/磷酸酯/glyme 等训练集中缺乏的化学家族。
- 边界：6/8 个新分子 DeT 缺失（假定 298.15 K）；COMBAT 是二级编译，source/year 未逐条审计。

## 3c. V8 — 外部基准 v2（188 个新分子）上的 M0

- 来源：`data/raw/{nbs514_expansion,open_data_eps,open_data_eps2,pubchem_eps}` 的既有提取
  → 669 原始行 → 过滤（liquid、单组分、静态、ε∈(1,200)、CORE/v1 不重叠）后 **188 分子**：
  167 NBS514 expansion、10 PubChem、7 open_data_1、4 open_data_2。
- M0（n=79 训练）：**MAE 8.86**、RMSE 15.84、bias −5.26；**77/188（41%）预测为负 ε**。
- 按来源 MAE：NBS514 exp 8.00、open1 6.73、open2 57.35（4 个分子）、PubChem 9.52。
- 按家族：amide 150.02（2 个，含 N-methylformamide ε 181）、ester 13.83、phosphate 14.31、
  alcohol 4.55、alkane 6.05、halide 8.76。
- 家族门控（同 INNOV5）：接受 182（覆盖 96.8%），MAE 7.95 vs 拒绝 41.35；
  接受集中仍有 77.7 最大误差（Triolein，ester 属已见家族）。
- 边界：167/188 是同一 NBS514 编译；21 个开放文献/PubChem 来自既有 W17 提取，本轮未重新
  核对原始 PDF/XML；open2 的 N-methylformamide ε=181 建议复核原始条件。

## 3d. V9 — 修正后新二元体系上的混合规则外部评价

- 扫描修正：温度作为 Constraint 的 ThermoML 文件原先被漏掉；修正后二元静态 ε 从
  43 体系/15 DOI 增为 **85 体系/25 DOI**，相对开发集新增 **49 体系**。
- 评测子集：非无机气体、同 DOI/T 同时有 x=0/1 端点、两纯组分密度 ±5 K 内可得的
  **20 体系 / 23 组 / 294 点**（独立 DOI、开发集外）。
- 组等权 MAE：Lichtenecker **3.10**（最佳）、Looyenga 3.48、Bruggeman 3.51、power04 3.57、
  体积线性 4.47、摩尔线性 4.78、CM 5.53；对数 pair 等权时摩尔线性 2.99 最佳。
- 含水 4 组（53 点）：摩尔线性 5.57 最好，Lichtenecker 9.85、Looyenga 8.74；
  不含水 19 组：Lichtenecker 1.71 最好，Looyenga 2.24。
- 结论：**没有跨体系的统一最优混合规则**；排序依赖评价单位与是否含水/化学家族。
  详细报告：`outputs/innovation/innov3_new_mixtures/NEW_MIXTURE_EXTERNAL_20261216.md`。

## 4. 外部验证资源的可得性（本轮查证）

| 来源 | 结果 |
|---|---|
| 全 ThermoML 归档（sha256 验证，11,923 XML） | **修正后**二元静态 ε：85 体系/25 DOI（相对开发集新增 49 个/13 DOI；20 个新体系含同 T 双端点可完整评测，见 V9）；纯液体：102 分子/34 DOI，相对本地仅新增 1 分子 |
| NBS Circ. 514 解析结构 | 215 个；其中 121 在 CORE、73 稳定新分子、21 频变新分子 |
| 目标：≥30 新分子 / ≥10 新混合体系 | 新分子 73（compilation-disjoint，来源弱点）；新混合体系 1（远不足） |

## 5. 诚实口径

- 内部 LOOCV / 同分布指标不能称为外部验证；本报告只把 V1–V3 计为外部/独立尝试。
- 所有未通过项不改判据、不换指标。
- INNOV2 的 M2/M4（条件场景，需实验 ρ、n_D）目前 **NOT_TESTABLE** 于外部数据。
- 下一步：① split conformal 外部覆盖校准；② 化学家族分组外部验证；
  ③ 通过 OpenAlex/开放文献获取新的二元混合与纯液体静态 ε 数据；④ MD（L3，队列为空可试）。

## 6. 2026-12-16 后续轮次：新增外部验证与来源分组（补记）

| # | 验证尝试 | 独立程度 | 结论 |
|---|---|---|---|
| V10 | M3 = CRAFT-ε 在 77 个共同分子上对比 M0/M1/M2/M4（同一样本，非外部） | 内部对照（强基线） | **CRAFT-ε MAE 4.799** 显著优于我们全部（M0 11.10、M1 9.57、M2 7.40、M4 7.03）；我们的结构→ε 模型无优势 |
| V11 | **LODO 来源分组**（n=79、22 DOI，逐 DOI 留出） | 按原始来源分组 | M0 11.04→**18.77**、M1 9.53→**24.16**、M4 6.96→**8.20**；NBS514 整块留出：M0 20.57、M1 31.54 → **LOOCV 显著乐观** |
| V12 | H 键分层（n=79 LOOCV） | 内部分层 | nonprotic（n=44）g=1 物理模型 MAE 1.89（已解决）；protic（n=35）所有模型 12–15 差 |
| V13 | g_eff 定义敏感性（n=77） | 内部 | g_tilde = g_eff·(μ_dft/μ_eff)² 消去 protic/nonprotic 差异（3.17/1.08 → 1.235/1.231）；**g_eff 的大差异主要是偶极定义产物** |
| V14 | 高纯外部数据可用性 | — | 全归档修正后二元静态 ε 85 体系/25 DOI；纯液体 102 分子/34 DOI（本地仅新增 1 分子） |

**V11 是本次最重要的外部性结论**：n=79 中 48/79（60.8%）来自 NBS Circ. 514 同一编译源，
LOOCV 会把同源样本当独立。按 DOI 分组后，M0/M1 的 MAE 接近翻倍，M4（物理重建）最稳
（8.20）。**因此此前所有 LOOCV 数字必须同时看 LODO/LOMO。**

数据：`outputs/innovation/innov2/innov1_source_grouped.json`；
`docs`/`outputs/innovation/innov2/*.md`（200–600 行各轮报告）。

## 7. 2026-12-16 追加：CRAFT-ε（M3）在 NBS514 73 分子上的外部检验（V15）

- 73 个 NBS514 分子（T 293–303 K，ε 2.2–114.9）：**65 个在 CRAFT-ε 域内**（8 个 <2 碳被域检查拒绝）。
- **M3 MAE 2.451（RMSE 3.232，bias −0.564）**；同一 65 个分子上我们的 M0 6.455。
  配对 ΔMAE −4.004，95% CI [−4.989, −3.056]，52/65 更优。
- 最差：硝基化合物（环氧氯丙烷 12.2、2-硝基丙烷 8.7、硝基乙烷 6.9）。
- 边界：NBS514 与 CORE 同编译源；CRAFT 训练集未公开，65 个分子可能部分在其训练集内 → 2.451 可能偏乐观。
- **结论：CRAFT-ε 是当前该任务最强可用基线，我们目前没有超过它**。
- 输出：`outputs/innovation/innov2/craft_epsilon_nbs514.json`、`INNOV2_M3_CRAFT_NBS514_20261216.md`。

## 8. 2026-12-17 追加：CRAFT-ε 在外部基准 v2（148 个新分子）上的评测（V16）

- 数据：benchmark v2（188 个新分子，与 CORE/v1 均不重叠），取 heavy≤12 的 150 个；
  CRAFT-ε 成功 **148**（2 个域外：formic acid、hydrogen peroxide）；有 M0 预测可配对 **146**。
- **CRAFT MAE 1.693**（148）；在 146 配对子集 CRAFT **1.572** vs **M0 7.496**；
  配对 ΔMAE **−5.92**，95% CI [−7.99, −4.47]，**129/146** CRAFT 更好。
- 按来源（CRAFT/M0）：NBS514 expansion 131 个 1.37/6.33；PubChem 9 个 1.20/8.59；
  open_data_1 4 个 4.96/6.73；open_data_2 2 个 14.96/80.39。
- 最大 CRAFT 误差：N-methylformamide（181→158，err 23.0）、dihydrolevoglucosenone
  （37→24.2，12.8）、N-butyl-2-pyrrolidinone（32→23.8，8.2）、HMPA（29.6→22.7，6.9）、
  支链庚醇（2.9–4.5→9.2–9.3，4.6–6.4）。
- **关键边界**：CRAFT-ε 在 1,393 种文献液体上拟合，benchmark v2（尤其 NBS514 分子）很可能
  部分在其训练集内（训练清单未公开）；因此 1.69 可能偏乐观、**不能称为对 CRAFT 的公平外部测试**。
  它对我们 M0 是外部测试（M0 只在 n=79 上拟合）。
- 输出：`outputs/innovation/innov2/{craft_epsilon_benchmark_v2.json, craft_epsilon_benchmark_v2_eval.json, INNOV2_CRAFT_BENCHMARK_V2_20261217.md}`；
  脚本 `scripts/innovation/{run_craft_epsilon_benchmark_v2.py, analyze_craft_epsilon_benchmark_v2.py}`。

## 9. 2026-12-17 追加：CRAFT-ε 在 COMBAT 实测 ε（29 个，含 8 个 new）上的准确度（V17）

- COMBAT 56 个溶剂中 29 个有实测 De；CRAFT-ε 对全部 56 个有预测（298.15 K）。
- **全部 29**：CRAFT MAE 10.27（中位 2.16），M0 15.56，CRAFT 更好 24/29。
- **剔除 NMA/ACN 文献冲突后 27 个**：CRAFT **3.63**（中位 2.01）vs M0 14.90，CRAFT 更好 24/27。
- **new 8（V7 同一组 8 个非 v04/非 NBS514 分子）**：CRAFT **4.06** vs M0 **17.42**，7/8 更好
  （唯一更差是 DMT：5.53 vs 0.95）。
- 与 v04/NBS514 重叠的 21 个：CRAFT MAE 12.63（含 NMA 178.47→22.33 的 156 大误差；剔除冲突后 3.63）。
- 输出：`outputs/innovation/innov6/{craft_epsilon_combat_accuracy.json, INNOV2_CRAFT_COMBAT_20261217.md}`。
- 边界：COMBAT 的 De 为文献汇编、有 NMA/ACN 冲突；new 8 只有 8 个分子，CI 很宽；
  CRAFT 训练集未公开（重叠未知）。CRAFT-ε 仍是最强基线、我们尚未超过。
