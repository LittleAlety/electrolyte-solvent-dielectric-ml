# DESIGN03B — Inverse-design error propagation theory (DESIGN-03B)

- 日期：2026-12-17
- 分支：`design03`；数据：DESIGN-01.1 的 1,737 个冻结设计任务（21 DOI / 79 对 / 193 组）。
- 脚本：`scripts/design03/inverse_error_theory.py`；
  输出：`outputs/design03/{analytic_sensitivity.csv, error_propagation_benchmark.csv,
  task_precision_requirements.csv, inverse_conditioning_map.csv, error_propagation_summary.json}`。

## 1. 统一数学描述

对二元混合规则 $y = F(x, p_1, p_2)$，逆设计满足 $F(x^*, p_1, p_2) = y^*$。一阶展开：

$$
\Delta x \approx -\frac{F_{p_1}\Delta p_1 + F_{p_2}\Delta p_2 + r_{\text{model}}}{F_x}
$$

$$
\mathrm{Var}(\Delta x) \approx \frac{F_{p_1}^2\sigma_1^2 + F_{p_2}^2\sigma_2^2 + 2F_{p_1}F_{p_2}\mathrm{Cov}(p_1,p_2) + \sigma_{\text{model}}^2}{F_x^2}
$$

（本脚本先验证独立误差项；相关项与模型误差在 DESIGN-03B 的扩展矩阵中另行测试。）

## 2. 解析灵敏度（5 个规则）

在 1,737 个任务、5 个规则上计算 $F_x, F_{p_1}, F_{p_2}$ 与条件数
$\kappa = (|F_{p_1}|+|F_{p_2}|)/|F_x|$（8,685 行，`analytic_sensitivity.csv`）。

| 规则 | 分层 | n | median\|F_x\| | p10\|F_x\| | median κ | p90 κ |
|---|---|---:|---:|---:|---:|---:|
| mole_linear | aprotic | 333 | 5.44 | 4.78 | 0.184 | 0.209 |
| mole_linear | protic | 1305 | 16.61 | 3.97 | 0.060 | 0.252 |
| mole_linear | water | 99 | 64.41 | 58.89 | 0.016 | 0.017 |
| vol_linear | aprotic | 333 | 6.10 | 4.68 | 0.164 | 0.214 |
| lichtenecker | aprotic | 333 | 5.34 | 3.70 | 0.235 | 0.324 |
| lichtenecker | protic | 1305 | 16.30 | 3.88 | 0.067 | 0.252 |
| looyenga | aprotic | 333 | 5.37 | 4.02 | 0.214 | 0.281 |
| looyenga | protic | 1305 | 16.17 | 3.82 | 0.066 | 0.257 |
| cm | aprotic | 333 | 5.26 | 3.40 | 0.229 | 0.338 |
| cm | protic | 1305 | 17.42 | 4.04 | 0.065 | 0.249 |

## 3. 解析 vs Monte-Carlo 验证（Gaussian 独立扰动）

对 Lichtenecker / Looyenga × δ∈{0.25,0.5,1,2} × 1,737 任务（100 MC）：

| 指标 | 值 |
|---|---:|
| corr(log MC sd_dx, log analytic sd_dx) | **0.833** |
| median(MC/analytic) | **0.975** |
| p10 / p90 ratio | 0.320 / 1.354 |

→ **一阶传播在主体上成立**（中位比 0.975 ≈ 1），但尾部有偏差（p10 0.32、p90 1.35）：
   - ratio<1：一阶高估（端点误差大/曲率强时线性化失效）；
   - ratio>1：一阶低估（接近奇异/非线性）。

## 4. 两种设计可靠性（关键区分）

1. **组成恢复**：$\mathrm{sd}(\Delta x) = \sqrt{F_{p_1}^2+F_{p_2}^2}\,\delta/|F_x|$ → 被小斜率放大
   （κ 大时很大）。
2. **物性目标**：$\mathrm{sd}(\Delta y) = \sqrt{F_{p_1}^2+F_{p_2}^2}\,\delta$ → **不被 1/F_x 放大**。
   → 平坦曲线附近：组成误差大，但推荐组成处的物性仍接近目标（“组成错但目标对”）。
   这解释了 DESIGN-02A 中“δ=1 时 aprotic 物性命中仍 0.815，而组成可能已偏”。

## 5. 任务级精度需求

`task_precision_requirements.csv`（8,685 行 = 1,737 任务 × 5 规则）为每个任务给出：
最大允许端点误差（由 half_width 与 $|F_{p_1}|+|F_{p_2}|$ 反推，定义为物性一阶偏移
恰好达到 half_width 的端点 σ；`delta_max_property_guarantee`）、80% 覆盖所需端点误差
（`delta_max_property_80pct` = 上述值 / 1.2816）、组成误差区间（解析 95% CI）、
物性目标命中概率（正态近似）、规则分歧（`rule_spread_x` = 5 规则推荐组成极差）、
主要误差来源（端点 vs 规则）、当前信息是否足够（δ=1 时物性命中概率 ≥ 0.8）。

| 分层 | n(任务×规则) | median delta_max | median 80% delta_max | median 组成 sd(δ=1) | median 规则分歧 | 信息足够比例 |
|---|---:|---:|---:|---:|---:|---:|
| aprotic | 1,665 | 0.91 | 0.71 | 0.148 | 0.212 | 0.331 |
| protic | 6,525 | 1.32 | 1.03 | 0.051 | 0.207 | 0.512 |
| water | 495 | 1.91 | 1.49 | 0.014 | 0.637 | 0.731 |

- 全部 8,685 行中 `dominant_error_source = mixing_rule` 有 6,540 行、`endpoint` 2,145 行；
  → **规则分歧（~0.21 in x）与端点误差传播（δ=1 时 ~0.05–0.15）同量级**，两者都不能忽略。
- 全部 8,685 行中 `current_information_sufficient_delta1`（δ=1 时规则正确的物性命中概率
  ≥0.8）占 **0.490**（aprotic 0.331、protic 0.512、water 0.731）。
- **重要限制**：`property_hit_prob_delta1_normal` 只含端点误差、假设混合规则本身正确，
  **未含规则/模型失配**，因此是"规则正确基准"而非观测命中的上界（δ=1 实测命中
  0.51–0.54；二者同量级）；`delta_max_property_*` 同理是“只考虑端点误差”的情况。

## 6. 诚实边界

- 一阶近似在近奇异（|F_x| 小）与端点误差大时失效（p10 ratio 0.32）；需二阶/区间传播
  （已列入 DESIGN-03B 扩展）；
- 本脚本（`error_propagation_benchmark.csv`）只验证了独立高斯误差；相关/偏置/相对/
  异方差/重尾/真实残差由扩展矩阵 `error_propagation_matrix.csv` 覆盖（见 §7）；
- 混合规则误差（σ_model）尚未纳入解析验证；
- 条件数 κ 数值均 <1，说明在本数据上 F_x 主导、端点灵敏度相对较小（但端点绝对误差
  大，如 M0 MAE 6–9，仍导致设计失败）。

## 7. 误差传播实验矩阵（DESIGN-03B 扩展）

在 1,737 任务 × {Lichtenecker, Looyenga} 上测试 10 种误差模型（每种 100 次 MC），
统计命中率（`outputs/design03/error_propagation_matrix.csv`）：

| 误差模型 | Lichtenecker | Looyenga | aprotic (Licht) |
|---|---:|---:|---:|
| 独立高斯 σ=1 | 0.514 | 0.543 | 0.690 |
| 正相关（两端点同号）| 0.492 | 0.515 | 0.638 |
| 负相关 | 0.553 | 0.582 | 0.800 |
| 同向偏置 +1 | 0.461 | 0.411 | 0.619 |
| 反向偏置 ±1 | 0.531 | 0.592 | 0.769 |
| 相对误差 2% | 0.620 | 0.616 | 0.954 |
| 异方差（5%/2%）| 0.609 | 0.611 | 0.946 |
| 重尾 t3 (×0.5) | 0.553 | 0.575 | 0.781 |
| **CRAFT 真实残差重采样** | **0.346** | **0.374** | 0.450 |
| **M0 真实残差重采样** | **0.290** | **0.303** | 0.408 |

**关键发现**：
1. **真实残差（CRAFT/M0）比理想高斯更差**：CRAFT 残差命中 0.35–0.37（对应 σ≈1 的高斯
   0.51–0.54）；M0 残差 0.29–0.30。原因是真实残差**有偏（CRAFT 均值 −2.19）**、非高斯、
   且误差幅度更大。
2. **正相关误差比独立高斯更差**（0.49 vs 0.51）：两端点同向偏移使整体 ε 水平漂移，
   目标命中率下降；负相关反而略好（0.55）。
3. **同向偏置（+1）最差**（0.46/0.41），因为系统性把整条曲线抬离目标；反向偏置（±1）居中。
4. 相对误差/异方差在 aprotic 上命中很高（0.95），因为 ε 大的体系相对误差小、斜率大。
5. → **只用理想高斯会高估设计可靠性**；真实模型的偏差与残差分布是必须考虑的。

DOI 聚类 bootstrap（21 簇，2,000 次，探索性；`bootstrap_summary.csv`）：
独立高斯−CRAFT = 0.168（Lichtenecker，CI [0.094, 0.242]）/ 0.169（Looyenga，
CI [0.104, 0.232]）；独立高斯−M0 = 0.224 [0.135, 0.316] / 0.240 [0.152, 0.327]；
独立高斯−正相关 = 0.022 [0.007, 0.037] / 0.027 [0.009, 0.047]。真实残差差距与
正相关差距的 CI 均不含 0，但 21 个簇仍偏少。
