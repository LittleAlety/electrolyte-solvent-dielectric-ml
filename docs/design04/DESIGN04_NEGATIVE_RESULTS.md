# DESIGN-04 NEGATIVE RESULTS（保留负结果）

- 日期：2026-12-17；分支 `design04`（基线 `design03@0e048bc`）。
- 规则：未达到预注册门槛即记录 FAIL/PARTIAL/NOT_ACHIEVED；不删困难体系、不改写历史失败、
  不以"趋势正确"替代显著性与覆盖要求。

## 0. DESIGN-03 历史负结果（全部保留）

- **D3-G3 FAIL**（覆盖 0.5 命中 0.589，未达 90%）；**D3-G5 FAIL**（protic 物理修正未实现）；
  **D3-G8 NOT_ACHIEVED**（无前瞻实验）；历史 **G2 FAIL**、历史 **G5/G6 NOT_ACHIEVED**；
  CRAFT-ε 训练重叠（11/11 盲测端点、54/59 测试端点 A 类）；综合 risk_score AUC 0.631
  （CI 跨 0.5）；区间未校准（0.143/0.746）；黏度联合仅 7 体系/联合命中 0.095。
- 本阶段结果不把这些状态改为成功；D3-G3 在 WP04E 的新命中概率模型下仍为 0.700@50%
  覆盖 < 0.90；D3-G5 仍 FAIL（无新物理模型/无 MD）。

## 1. WP04A 审计发现的 critical 公式错误

- DESIGN-03B/C 在 Lichtenecker/Looyenga/Clausius–Mossotti 中把摩尔分数 $x$ 当作体积
  分数 $\phi$，且 $F_x$ 漏 $d\phi/dx$：有限差分检验显示存储解析式不匹配率 **100%**，
  修正后 0%；$|F_x|$ 变化 >20% 的行占 17.7%，`delta_max` 变化 >20% 占 9.2%。
- 误差矩阵的 MC 也使用 $x$ 而非 $\phi$（存储 Lichtenecker 独立高斯 0.514 vs 修正
  0.449；Looyenga 0.543→0.492）。历史记录保留，但修正数字以 WP04B 为准。
- 其他表述问题：候选 90 个 = 13 (DOI,pair) / 37 (DOI,pair,T)，不是"13×4"；
  Tier A "7 体系"实为 7 (DOI,pair) / 24 (DOI,pair,T) 曲线；RK 文件只有 RK3；
  holdout 选择 docstring 与代码不一致；风险分方向（−z(F_x) vs +z(F_x)）冲突。
- 审计 41 项：29 PASS、12 FINDING、**0 MISMATCH**；**D4-G0 = PARTIAL**（数据/计数/哈希/
  测试通过，但存在 critical 代码错误需修正）。

## 2. WP04B 误差传播与风险（D4-G1 PARTIAL；D4-G3 design-time FAIL）

- 一阶高斯传播对端点诱导偏移排序好（Spearman 0.83–0.92）、覆盖接近名义
  （Gaussian 0.85；CRAFT pool 0.86；M0 pool 0.89），但**没有 CRPS 改善**：
  全模型（二阶+经验残差）相对一阶高斯 CRPS 改善为 −9.6%～−271%（均变差）；
  二阶修正只在中等 δ 改善 sd 中位比（δ=1: 0.934→0.987），CRPS 反而变差。
- 同向偏置场景一阶/二阶覆盖 0.12/0.00 → 端点传播不能修正系统性偏差；
  **模型结构误差**（dev 规则偏差）在 S1 实测端点下使 mean|Δx|=0.15、M0/CRAFT 更大
  （0.34/0.23）→ 端点精度不是唯一瓶颈。
- 真实残差池（CRAFT/M0）有离群值（绝对 std ~20；M0 dev 预测甚至为负）；5/95 截尾
  才使局部 Taylor 展开稳定，证明"真实残差"不是可直接代入的干净分布。
- 设计前风险：AUC 0.86（S1 对比度 0.864；物理组合 0.857），但 **Brier 0.203、
  ECE 0.199**（dev 失败率 0.144 vs test 0.443 的分布偏移）→ **D4-G3 在 design-time
  模型上 FAIL；H406 FAIL**；50% 覆盖命中 0.700 < 0.90，**D3-G3 保持 FAIL**。

## 3. WP04C 非理想介电（D4-G2 FAIL；H402 FAIL；D3-G5 仍 FAIL）

- dev 选择的最强基线 M5（Lichtenecker + log RK1）在独立测试集 RMSE **4.385**
  （protic 4.117）；M6 **3.715**（−15.3%，ΔRMSE CI [−1.708, 0.218]）、M7 **4.152**
  （−5.3%，CI 跨 0）→ 均未同时满足整体与 protic 的 ≥10% 且 CI 不跨 0 → **D4-G2 FAIL**。
- M8（每体系 1 个混合测量点）RMSE 1.910（−56.4%）/protic 0.763（−81.5%），CI 不含 0，
  但它是 **budget-1** 信息，不计入无测量主判定；其成功恰恰说明纯描述符不足。
- 测试分布偏移：test max ε 169.76 vs dev 79.98；198 个 water 点来自 1 个 DOI；
  core239 描述符覆盖 18/31 dev、29/59 test 分子；M7 参数 `one`/`p_mean` 相关 0.953、
  `one_T` 不显著 → M7 可辨识性差。
- H409（统一模型不劣于分区模型）对 M6 成立，但这不改变 D4-G2 的 FAIL。

## 4. WP04D 黏度与联合（D4-G4 PARTIAL；H404 FAIL；H403 NOT_SUPPORTED）

- 严格匹配目标 ≥30 个同 DOI/pair/T 体系：**未达**，只有 **24 个**（7 对/3 DOI；
  Tier A 49 点、B 191 点；Tier C 13 体系、D 4 体系）；Tier A 仅 1 个内点，
  48/49 为纯端点。
- 留出体系 log-MAE：GBM 0.068 / RF 0.074（Arrhenius 0.166）；联合命中 0.643（n=24 体系）
  → 两项数值判据达标，但体系数不足 → **D4-G4 PARTIAL；H404 FAIL**。
- H403（介电与黏度非理想性共享机制）：Tier A+B 内点 partial Pearson −0.368
  （CI [−0.368, 0.637]，只有 3 个 DOI 簇），方向在 protic/aprotic 间相反；Tier C 补充
  分析符号相反、CI 含 0 → **NOT_SUPPORTED / NOT_IDENTIFIABLE**（不是"已发现共同机制"）。
- 纯组分黏度：186 个 union360 分子有标签（167 neutral），59 个 primary complete-case；
  运动黏度 86 行因无可靠密度换算被排除；未把不同单位/相态混用。

## 5. WP04E 获取与区间校准（H407/H408 NOT SUPPORTED；D4-G3 PARTIAL）

- 获取策略（1,737 任务，2,000 DOI 聚类 bootstrap）：固定网格 P1 在 b1/b2/b3 命中
  **0.911/0.975/1.000**；复杂策略在 b1 最好与 P1 持平（Δ=0），b2 P7 0.986
  （Δ+0.011，CI [0.000,0.027] 含 0），b3 均未超 P1 → **H408 NOT SUPPORTED（保留负结果）**。
- 共形预测（dev 校准，独立测试）：推荐 x 的全局 split 名义 0.8/0.9 覆盖在 b0 为
  **0.454/0.608**、b3 为 0.672/0.812；点级名义 0.9 覆盖 b0 0.560、b3 0.753；
  仅 4 个严格 cell 满足覆盖 ±0.10 且宽度 ≤1.2×全局；normalized/cluster-max 区间常
  >2× 宽（cluster-max 名义 0.9 b0 宽 29.16，是全局 7.96×）→ **H407 NOT SUPPORTED**。
- 命中概率校准：冻结预算 0/1/3 合并 Brier 0.113、ECE 0.091，但 budget-0 单独
  Brier 0.272/ECE 0.221 失败；logistic 校准斜率 0.285（线性 0.848 达标，定义敏感）；
  → **D4-G3 PARTIAL**；D3-G3 原门槛 50% 覆盖命中 0.700 仍 < 0.90 → FAIL 保持。
- 假设：S1 端点、混合测量无噪声、严格排除 x*；真实实验噪声会加宽区间/改变获取。

## 6. WP04F 第一仓库描述符（D4-G5 FAIL；H405 FAIL）

- 身份/合法性和泄漏审计通过：360 并集、27 salt/ion pair + 1 neutral complex 排除、
  Li 合法中性供体 156、禁止 target_*/legality/EA 作为特征。
- 纯组分 ε primary complete-case（n=88）：A0 Ridge MAE 12.81，A6 **21.45**
  （+67.5%，CI [−3.44, 26.07]）；纯组分黏度（n=59）：A0 MAE 0.903，A6 **1.006**
  （+11.4%，CI [−0.34, 0.35]）→ 预注册主判定 **FAIL**；虽然个别层（如 A1 ElasticNet ε
  Δ −2.23）有信号，但 primary 模型/CI 不支持"独立增益"。
- 混合非理想性：A7 Ridge RMSE 3.303 vs A0 3.724（Δ −0.421 CI [−0.705, −0.123]），
  但 RF 不显著（CI 含 0）；仅探索性信号，不满足 D4-G5。
- 设计风险：Repo A A0 特征 AUC 0.728/Brier 0.272；A6 AUC 0.419/Brier 0.452；
  经典 $F_x$ 特征 AUC 0.856/Brier 0.176 仍最好 → **微观描述符未超过简单物理特征**。
- 解释（诚实的物理原因）：A1–A5 覆盖严重缺失（A1 239、A3 246、A4 156、A6 88），
  A4 Li 配位不能用于非供体/盐；描述符与宏观 ε 的关联在 log 空间被大 ε 离群体系主导；
  微观描述符与结构/家族冗余；Repo A 的 target/legality 等耦合必须避免。

## 7. WP04G/I 多物性程序与冻结候选

- 程序在 24 个 Tier A/B 体系/207 任务上回顾性评估：整体 hit_both 0.576；
  **aprotic 99/99 全命中；protic 可行任务 hit_ε 0.000、32.4% 不可达** →
  经典 Looyenga+Arrhenius 程序不适用于强 protic（与 D4-G2 FAIL 一致）。
- 冻结 5 个候选（5 个二元体系、2 类化学体系）回顾性评分：**hit_both 0.60**
  （C03–C05 通过；C01/C02 强 protic ε 实测 33.09/37.39 远超目标 22.27/26.74）；
  黏度上限 ×1.25 过宽使 hit_η=1.0；所有体系均为公开文献已报道体系，**不是新体系**。
- 证据等级 = 5（回顾性）；**D4-G8 NOT_ACHIEVED**（无前瞻实验/无新独立数据）；
  D4-G7 PASS（仅"冻结候选+协议"层面）。

## 8. WP04H MD（BLOCKED，不是负科研结果）

- 环境不完整：无经过验证的极化/Drude/fluctuating-charge 力场；am1bcc 不可用；
  BF4⁻/PF6⁻ 键参数缺失；固定电荷 MD 历史介电门 1/12 通过、11/12 低估；既有 b778 状态
  `BLOCKED_ENVIRONMENT_INCOMPLETE`。WHU-HPC 可达但本会话未提交新作业。
- 不报告 MD 介电/黏度/机制结论；03E/04C 的物理机制仍为假说；D3-G5 保持 FAIL。

## 9. 总体

- 本阶段没有把任何历史失败改写为成功；D4 门中仅 D4-G6/G7/G9 PASS，其余为
  PARTIAL/FAIL/NOT_ACHIEVED（见 `DESIGN04_GATE_STATUS.csv`）。
- 最大科学缺口：protic 强关联体系的物理模型（纯描述符失败、1 点测量成功但需前瞻验证）、
  dev→test 分布偏移下的概率校准、≥30 个严格匹配的 ε+η 体系、以及前瞻实验。
