# DESIGN-03 INDEPENDENT AUDIT (WP04A)

- 日期：2026-12-17；分支 `design04`（基线 `design03` `0e048bc`，未修改任何 DESIGN-03 产物）。
- 审计脚本：`scripts/design04/audit_design03.py`；
- 输出：`outputs/design04/audit/{audit_checks.csv, derivative_check.csv,
  corrected_sensitivity.csv, corrected_precision_summary.csv,
  designability_correction.csv, error_matrix_recheck.csv, audit_summary.json}`。
- 审计范围：8,685 行任务精度表、1,737 基础任务定义、误差传播公式、SHA-256 种子、高斯命中
  概率、真实残差重采样、bootstrap 聚类、多重比较、风险方向性、RK3 上界、7 体系多物性数据。

## 1. 结论摘要

- 41 项独立检查：**29 PASS、12 FINDING、0 MISMATCH**；数据计数、划分重叠、哈希、关键
  汇总数字均复现；既有 33 项测试通过。
- **关键发现（critical）**：DESIGN-03B/C 的解析误差传播与误差矩阵 Monte-Carlo 在
  Lichtenecker / Looyenga / Clausius–Mossotti 规则上把**摩尔分数 $x$ 当成体积分数 $\phi$**
  使用，且解析 $F_x$ 漏掉 $d\phi/dx$。有限差分验证：存储解析式与数值导数的不匹配率
  **100%**（三种规则），修正后 0%。因此 DESIGN-03B 的 $F_x/F_p$、条件数、任务精度表、
  一阶 vs MC 验证及误差矩阵的数值**不是任务实际使用的 $\phi$ 基规则的导数/命中率**；
  03C 的 `F_x` 实际是 $dy/d\phi$，不是 $dy/dx$。
- 历史负结果**全部保留**（D3-G3 FAIL、D3-G5 FAIL、D3-G8 NOT_ACHIEVED、历史 G2 FAIL、
  历史 G5/G6 NOT_ACHIEVED）；本审计不修改 DESIGN-03 文档/输出，修正分析在 WP04B 单独交付。
- 其他发现：候选数表述（90 ≠ 13×4）、多物性"7 体系"定义（7 个 (DOI,pair) / 24 条
  (DOI,pair,T) 曲线）、RK "order sweep" 未实现（只有 RK3）、风险分方向不一致
  （−z(F_x) vs +z(F_x)）、bootstrap 仅 DOI 聚类且无多重比较校正、真实残差重采样为
  pooled 分子级残差（非配对/异方差验证）。
- **D4-G0 判定：PARTIAL**（审计完成、数据/计数/哈希/测试通过，但发现 critical 公式错误
  需修正；无测试集泄漏、无伪造）。

## 2. 数据与任务定义审计（通过）

| 项 | 复算 | 状态 |
|---|---|---|
| `inverse_design_tasks.csv` | 5,211 行 = 1,737 唯一 task_id × 预算 {0,1,3} | PASS |
| 预算 0 任务 | 1,737 行、task_id 零重复 | PASS |
| (group, x*) | 579；193 (DOI,pair,T) 组；79 对；21 DOI | PASS |
| `task_id` 编码 | DOI\|ik1\|ik2\|T\|x*\|tier，1,737/1,737 一致 | PASS |
| 半宽规则 | max(tier, 5%·target)，1,737/1,737 一致 | PASS |
| 数据哈希 | 5/5 与 DESIGN-03A 记录一致；`task_sha256_16=734dbf768780ecf9` | PASS |
| 目标构造 | x*=最近实测内点（0.3/0.5/0.7 去重）；半宽档 {0.5,1,2} | PASS |
| 泄漏 | 划分 DOI 零重叠；目标是实测曲线值（回顾性设计任务定义，非前瞻目标） | PASS |
| 候选数 | 90 行；13 个 (DOI,pair)；37 个 (DOI,pair,T)；键唯一；x∈[0.1,0.9] | 计数 PASS，**表述 FINDING**（"13 系统×4 目标"与 90 不符） |

## 3. 误差传播理论审计（发现 critical 问题）

### 3.1 有限差分验证

对 193 个任务 × 5 规则，在推荐点 $x_{rec}$ 用中心差分核对解析偏导（$h=10^{-5}$；相对误差
容差 $10^{-3}$）：

| 规则 | 存储解析式不匹配率 | 修正后（$\phi$ 基）不匹配率 | 判定 |
|---|---:|---:|---|
| mole_linear | 0.000 | 0.000 | PASS |
| vol_linear | 0.000 | 0.000 | PASS |
| lichtenecker | **1.000** | 0.000 | **FINDING** |
| looyenga | **1.000** | 0.000 | **FINDING** |
| cm | **1.000** | 0.000 | **FINDING** |

原因：`scripts/design03/inverse_error_theory.py` 的 `analytic()` 对体积分数规则用
$x$ 代替 $\phi$，且 $F_x$ 缺 $d\phi/dx$；`designability_theory.py` 的
`fx = 3*y^(2/3)*(e1^(1/3)-e2^(1/3))` 为 $dy/d\phi$，非 $dy/dx$。
`error_propagation_matrix.py` 与 `inverse_error_theory.py` 的 MC 也直接在 $x$ 上做
混合，而任务基线/推荐使用 $\phi$ —— MC 与设计规则不一致。

### 3.2 影响量化（全 8,685 行，$\phi$ 基修正）

| 指标 | 值 |
|---|---:|
| median $\phi/x$ | 0.948（p10 0.702，p90 1.225） |
| $|F_x|$ 相对变化 >20% 的行占比 | **17.7%** |
| `delta_max` 相对变化 >20% 的行占比 | **9.2%** |
| "信息足够"比例（δ=1、规则正确、命中概率≥0.8） | 存储 0.490 → 修正 **0.459** |
| 03B 验证数（corr 0.833 / 中位 0.975 / p10 0.320 / p90 1.354） | 从 CSV 可复现，但基于 $x$-基 MC，**不是 $\phi$ 基设计规则的验证** |

修正后分层（`corrected_precision_summary.csv`）：protic 中位 $|F_x|$ 变化
Lichtenecker 16.30→16.02、Looyenga 16.17→15.83、CM 17.42→17.91；water 上 CM 变化最大
（30.19→63.04，$|dF_x|>20\%$ 占 66.7%）；aprotic 变化小。`delta_max` 在 water 上
100% 行变化 >20%（因为 water 的 $V_m$ 差异大，$\phi/x$ 偏离最强）。

### 3.3 误差矩阵重采样样例（$x$-基 vs $\phi$-基）

在 103 个任务的确定性抽样上，用同一误差模型、同一随机种子重算 $\phi$-基 MC 命中率：

| 误差模型 | 存储（$x$-基）Licht / Looyenga | $\phi$-基复算 Licht / Looyenga |
|---|---|---|
| independent_gaussian | 0.514 / 0.543 | 0.474 / 0.521 |
| same_bias | 0.461 / 0.411 | 0.495 / 0.505 |

→ 数值差异明显（尤其 same_bias Looyenga 0.411→0.505），**误差矩阵结论需在 WP04B 重算**。
重算后的完整 10 误差模型矩阵与命中率阈值见 `INVERSE_DESIGN_ERROR_THEORY.md`。

### 3.4 公式/定义内部一致性（通过）

- `delta_max_property_guarantee = half_width / (|F_e1| + |F_e2|)`：8,685/8,685 与存储列一致。
- 高斯命中概率：修正后的单 `erf(half/(sd·√2))` 与存储列一致（此前 2·erf 的 bug 已在
  DESIGN-03 提交内修复；审计确认当前值 0.490 符合公式）。
- 两种可靠性（组成恢复 $1/|F_x|$ vs 物性目标 $\propto|F_p|\delta$）的区分仍然成立，
  但必须用 $\phi$ 基、$dy/dx$ 的修正导数重述。
- 真实残差重采样：CRAFT 均值 −2.19、M0 −0.29 可复现；但残差为**按分子 pooled 的
  加性误差**，忽略配对/异方差/符号相关性；只作为"残差经验分布"敏感性，不是端到端验证。

## 4. 风险与可设计性审计

- 03C 汇总复现：hit 0.5567；bootstrap AUC：+z(F_x) 0.856（CI [0.759,0.919]）；
  综合 risk_score 0.631（CI [0.449,0.801]）；全特征 0.758；risk-coverage 0.5 覆盖
  命中 0.589（D3-G3 仍 FAIL）。
- **FINDING**：`designability_scores.csv` 的 `F_x` 是 $dy/d\phi$（Looyenga），不是
  $dy/dx$；抽样（579 任务）AUC：$dy/d\phi$ 0.810，$dy/dx$ 修正 0.809（方向与排序基本
  保持，但特征物理含义须改为"体积分数斜率"或重新以 $dy/dx$ 计算）。
- **FINDING**：综合 `risk_score` 使用 $-z(F_x)$（按"小斜率危险"的组成恢复直觉），而
  消融 `sensitivity_only` 使用 $+z(F_x)$（高对比度/高 $|F_x|$ → 失败，对应物性目标
  误差 $\propto |F_p|\delta$ 通道）；两者方向相反且没有统一理论。AUC 差异 0.631 vs
  0.856 由此产生。WP04B 将把两种可靠性分开建模并重新设计风险特征。
- 无多重比较校正：H301–H304、6 个消融、多个分层/阈值均为探索性；`bootstrap_summary.csv`
  只做 DOI 聚类（21 簇；blind 4 簇），未做 pair/家族级聚类，也未做 family-wise 校正。

## 5. 获取实验、RK 与多物性审计

| 项 | 复算 | 状态 |
|---|---|---|
| 0/1/3 预算策略命中（P0 0.5567；b1 P1 0.9344、P5 0.8814、P4 0.8623；b3 P1 0.9994、P5 0.9004） | 一致 | PASS |
| 1 点 P1−P5 bootstrap CI（[−0.002,0.142]） | 由 bootstrap_summary 复现 | PASS（不稳健） |
| RK3 LOO mean 0.660 / median 0.107 / cond 7.35 | 一致 | PASS（仅 budget=3,n_coef=3） |
| RK0/RK1/RK2/ridge "order sweep" | 文件中不存在（unique budget=[3], n_coef=[3]） | **FINDING**（docstring 已修正；只报告 RK3 结论） |
| 黏度扫描 111,664 行 / 2,114 对 / 786 DOI | 一致 | PASS |
| Tier A 联合数据 | 49 行 / **7 (DOI,pair)** / **24 (DOI,pair,T)** / 3 DOI | 计数 PASS，**表述 FINDING**（文档"7 体系"应注明是 (DOI,pair)） |
| 联合命中 0.571 / 0.095 / 0.095（21 任务） | 一致 | PASS |

## 6. 盲测与跨仓库审计

- holdout = 22 DOI 字典序最后 4 个：`10.1016/j.tca.2010.04.013`、
  `10.1016/j.tca.2016.03.002`、`10.1021/acs.jced.5b00256`、`10.1021/acs.jced.8b00217`；
  189 基础任务 × 2 预算 = 378 行（summary `n_tasks`=378 是行数，非基础任务数）。
- 0 预算命中 0.598 / dev 2.13 / 区间覆盖 0.143；1 预算 0.984 / 0.28 / 0.746；
  1 预算 x=0.5 固定网格校准；排除目标点（代码检查通过）。
- **FINDING**：`blind_validation.py` docstring 称 holdout 选择还要求 ">=2 pairs 且
  aprotic/protic 混合"，代码实际只取最后 4 个 DOI；无数据泄漏，但文档与实现不一致。
- 性质是**回顾性**（曲线公开），并非前瞻实验；±0.5 是设计容差而非统计区间。
- 跨仓库：12 候选身份映射；DESIGN-03 时 Repo A 证据未接入（本轮 DESIGN-04 已复制
  Repo A handoff 并在 WP04F 消融）；未计算联合加权总分。

## 7. 建议与处理

1. **WP04B 重算**全部 $\phi$ 基解析传播（含 $d\phi/dx$）、一阶/二阶、真实残差/偏差/
   相关/非高斯/边界/多解/模型误差；重新给出 1,737 任务 × 5 规则的 `F_x/F_p` 与精度要求；
   重算误差矩阵与验证（$\phi$ 基 MC）。
2. 风险特征：把 $dy/d\phi$、$dy/dx$、$|F_p|$、端点误差代理与模型分歧分开，区分
   组成恢复可靠性 vs 物性目标可靠性；在 dev 上训练、独立测试上评估校准（Brier/ECE）。
3. 文档澄清：候选数（37 个 (DOI,pair,T)）、Tier A 定义（7 (DOI,pair) / 24 曲线）、
   holdout 选择规则、RK 只有 RK3；这些是报告文字问题，不改变历史 FAIL 判定。
4. 统计：主指标预注册；bootstrap 增加 pair/家族聚类；多重比较用 Holm 或明确标为探索性。
5. 历史门槛：D3-G1 PARTIAL / D3-G2 PARTIAL / D3-G3 FAIL / D3-G5 FAIL / D3-G8
   NOT_ACHIEVED、历史 G2 FAIL / G5-G6 NOT_ACHIEVED 保持原样；修正后的数字单独报告，
   不回溯改写旧结论。
