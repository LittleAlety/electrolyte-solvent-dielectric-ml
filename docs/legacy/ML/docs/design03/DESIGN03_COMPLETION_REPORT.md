# DESIGN-03 COMPLETION REPORT

**Physics-Sufficiency-Guided Reliable Inverse Design of Electrolyte Solvents**
（面向可靠电解液溶剂逆向设计的物理信息充分性、误差传播与最小实验需求理论）

- 日期：2026-12-17
- 分支：`design03`（从 `design02` `617be6c` 切出）；`main` 保持 `3f45f34`，**未合并**。
- 基线审计：`design01` `6d78bfa`、`design01.1` `8156ac9`、`design02` `617be6c`；
  `test_design01.py + test_design01_1.py + test_design02.py` = **19 passed**。
- 冻结结论保持：历史 G2 FAIL、G5/G6 NOT_ACHIEVED 不改写、不删除。
- 数据审计（03A）：任务 5,211 行 / 1,737 唯一 task_id / 预算 0 零重复 / 579 (group,x*) /
  193 组 / 79 对 / 21 DOI / 3 个半宽档；task sha256 前缀 `734dbf768780ecf9`；
  候选 90 行 / 13 体系；test∩dev=0、test∩innov3new=0；多 seed 复现
  0.8124 ± 0.0028；δ = 高斯标准差 σ（MAE = 0.798σ，RMSE = σ）。

## 1. 工作包与产物

| 工作包 | 内容 | 文档 | 脚本（`scripts/design03/`） | 状态 |
|---|---|---|---|---|
| 03A | 基线审计与冻结 | `DESIGN03A_BASELINE_AUDIT.md` | `audit_baseline.py` | DONE |
| 03B | 逆向误差传播理论 | `DESIGN03B_INVERSE_ERROR_THEORY.md` | `inverse_error_theory.py`、`error_propagation_matrix.py` | DONE |
| 03C | 物理信息充分性/可设计性 | `DESIGN03C_PHYSICS_SUFFICIENCY.md` | `designability_theory.py` | DONE |
| 03D | 最小实验与获取 | `DESIGN03D_MINIMUM_EXPERIMENTS.md` | `min_experiments.py` | DONE |
| 03E | Protic 非理想机制 | `DESIGN03E_NONIDEAL_MECHANISMS.md` | `nonideal_mechanisms.py` | DONE（分析，无 MD）|
| 03F | ε–黏度联合设计 | `DESIGN03F_MULTIPROPERTY_DESIGN.md` | `joint_design.py` | DONE（样本小）|
| 03G | 冻结回顾性盲测 | `DESIGN03G_BLIND_VALIDATION.md` | `blind_validation.py` | DONE（retrospective）|
| 03H | 跨仓库联合预检 | `DESIGN03H_CROSS_REPO_INTEGRATION.md` | `cross_repo.py` | DONE（预检，第一仓库无数据）|
| 统计 | DOI 聚类 bootstrap | `DESIGN03_REPRODUCIBILITY.md` | `bootstrap_summary.py`、`stat_utils.py` | DONE（探索性，无多重比较校正）|

其他交付：`DESIGN03_MASTER_PLAN.md`、`DESIGN03_HYPOTHESIS_REGISTER.md`、
`DESIGN03_GATE_STATUS.csv`、`DESIGN03_DATA_PROVENANCE.md`、`DESIGN03_REPRODUCIBILITY.md`、
`DESIGN03_NEGATIVE_RESULTS.md`、`DESIGN03_THEORY_LIMITATIONS.md`、`SHA256SUMS.txt`；
输出在 `outputs/design03/`（32 个 csv/json + 日志）；测试 `tests/test_design03.py`。

## 2. 五个核心问题的回答（证据等级一并标注）

### Q1 为什么小端点误差会导致大设计误差？

- 推导：$\Delta x \approx -(F_{p_1}\Delta p_1 + F_{p_2}\Delta p_2)/F_x$，
  $\mathrm{Var}(\Delta x) \approx (F_{p_1}^2\sigma_1^2 + F_{p_2}^2\sigma_2^2 + 2F_{p_1}F_{p_2}\mathrm{Cov})/F_x^2$。
  **组成恢复误差被 $1/|F_x|$ 放大**；而**物性目标误差 $\approx |F_p|\delta$ 不被 $1/F_x$ 放大**。
- 解析 vs MC（1,737 任务 × 2 规则 × 4 δ，100 MC）：corr(log) **0.833**、
  中位 MC/解析 **0.975**、p10 **0.320**、p90 **1.354** → 主体成立，尾部（强曲率/大误差）
  一阶近似失效。
- 误差矩阵（2 规则 × 10 误差模型）：独立高斯 δ=1 命中 0.514/0.543；
  正相关 0.492/0.515；同向偏置 0.461/0.411；CRAFT 真实残差重采样 0.346/0.374；
  M0 残差 0.290/0.303。**真实残差有偏且非高斯，理想高斯会高估可靠性**；
  CRAFT 残差均值 −2.19，M0 −0.29。
- 任务级精度需求（8,685 行 = 1,737×5 规则）：aprotic 80% 命中所需 δ 中位 0.71
  （Lichtenecker 阈值 0.77、Looyenga 1.08、mole 0.47，来自 DESIGN-02A）；protic 在 δ=0
  仅 0.57 → **端点误差之外还有混合规则失配**。
- 聚类 bootstrap：独立高斯−CRAFT 命中差 0.168（Lichtenecker，CI [0.094, 0.242]）、
  0.169（Looyenga，CI [0.104, 0.232]）；独立高斯−M0 0.224/0.240（CI 不含 0）。

### Q2 为什么不同体系需要不同物理信息层级？

- aprotic：S1 实验端点下 0 点预算命中 **0.919**（Looyenga）；过量介电中位 0.25 →
  经典混合规则已够用。
- protic：0 点 **0.507** → 1 个混合测量点后 **0.927**；过量介电中位 **3.14**
  （p90 10.90、平均 +2.09）→ 需要额外混合信息/物理修正。
- water：0 点 **0.000**、3 点 0.694（仅 1 对 / 11 组，不可靠）；过量介电中位 **16.86**。
- 结论：**充分性层级依赖体系与 HBD 类型**（描述性支持 H302）；water 与 protic 的
  机制修正未实现（H303/D3-G5）。

### Q3 能否在设计前判断可靠性与拒绝？

- 设计前特征：$|F_x|$（Looyenga 灵敏度）、端点对比度、规则分歧、端点误差代理、Tanimoto。
- 全局 AUC：`+z(|F_x|)` **0.856**（DOI 聚类 bootstrap CI **[0.759, 0.919]**）；
  综合 `risk_score` 0.631（CI **[0.449, 0.801]**，跨过 0.5）；全特征 0.758；
  disagreement 0.719；contrast 0.687；端点误差代理 0.594；Tanimoto 0.446。
- 方向性：高 $|F_x|$（高对比度）→ 更易失败，与**物性目标误差 $\propto|F_p|\delta$** 通道一致；
  与组成恢复的 $1/|F_x|$ 放大通道方向相反；综合分用 $-z(|F_x|)$ 导致 AUC 较低。
- 风险—覆盖：覆盖 1.0→0.557，0.8→0.653，0.5→**0.589**，0.15→0.789。
  **D3-G3 FAIL**：0.5 覆盖未达 90%；aprotic 风险 AUC 反号 0.179（失败率仅 8%）。
- 分层：protic $F_x$ AUC 0.812（CI [0.696, 0.891]）；aprotic 无效；water 单一类。
- 结论：**单一灵敏度指标在 protic 上可预测失败；"设计前风险分能稳定筛选 ≥50% 覆盖且
  ≥90% 命中"未实现**（H301/H303/H304 PARTIAL/FAIL）。

### Q4 达到目标设计可靠性最少需要多少实验？

- 在 **S1 实验端点、Looyenga、同体系内插值** 条件下：
  - aprotic：0 点已 0.919 → 最少 **0** 个额外混合测量点（在端点可靠的假设下）；
  - protic：**1 点** → 0.927（固定等间隔或中心；从 0.507 提升）；
  - water：3 点 0.694（1 对样本，不可靠）。
- 1 点策略：P1/P2/P3/P6 = 0.934；P5 目标锚定/P7/P8 = 0.881；P4 随机 = 0.862。
  3 点：P1 = 0.999；P5 = 0.900；P4 = 0.944。
- 聚类 bootstrap：1 点 P1−P5 = 0.053（CI [−0.002, 0.142]，不稳健）；
  3 点 P1−P5 = 0.099（CI [0.019, 0.235]）；P1−随机：1 点 0.072（CI [0.034, 0.120]）、
  3 点 0.055（CI [0.019, 0.111]）。
- 3 点 RK3 留一 MAE **均值 0.660 / 中位 0.107**（重尾）、设计矩阵条件数中位 **7.35** →
  0.999 是同体系内插上界，不是可迁移预测精度。2 点预算未跑；测量噪声、S0 模型端点带来的端点误差未被实验点数修复。
- 结论：**protic 最少 1 点、aprotic 0 点** 是当前数据下可给出的最小需求；**无前瞻实验验证**
  （D3-G8 NOT_ACHIEVED）。

### Q5 能否统一 ε/黏度等多物性？

- 严格同 DOI/pair/T/x 的 Tier A 仅 **7 体系 / 49 点 / 3 DOI**；Tier B/C = 0；
  仅体系级匹配（Tier D）为介电 58 对 / 黏度 2,075 对 / 共同 25 对。
- 黏度端点模型相对 MAE：log-linear/Eyring/G-N(G=0) **0.164**，线性 0.403。
- 21 个联合任务：ε 命中 **0.571**、黏度 **0.095**、同时 **0.095**；
  联合可行域宽度 0.314 vs ε 单约束 0.618。
- 结论：**联合设计的瓶颈是黏度**；多物性框架已建立（数据分层、模型、可行域、Pareto），
  但样本太小、无混合校准，**不能宣称统一多物性可靠设计已实现**（D3-G6 PARTIAL）。

## 3. 验收门与假设判定（预注册；详见 `DESIGN03_GATE_STATUS.csv`）

| 门 | 目标 | 判定 |
|---|---|---|
| D3-G0 | DESIGN-02 审计通过 | **PASS**（审计通过；19 tests；δ=σ；多 seed 0.8124±0.0028）|
| D3-G1 | 误差传播理论数值验证 | **PARTIAL**（中位比 0.975、corr 0.833；尾部 0.320–1.354；真实残差比高斯差）|
| D3-G2 | 任务级风险预测优于基线 | **PARTIAL**（F_x 0.856 vs 综合 0.631；aprotic 反号）|
| D3-G3 | 选择性设计 ≥50% 覆盖时 ≥90% 命中 | **FAIL**（0.5 覆盖 0.589；仅 0.15 覆盖 0.789）|
| D3-G4 | 最小实验需求独立验证 | **PARTIAL**（protic 1 点 0.927；3 点 RK LOO 均值 0.660 / 中位 0.107）|
| D3-G5 | protic 物理修正跨体系可迁移 | **FAIL**（仅分析；无新模型/无 MD；过量 3.14 vs 0.25）|
| D3-G6 | ε–黏度联合优于基线 | **PARTIAL**（7 体系；联合命中 0.095；黏度瓶颈）|
| D3-G7 | 严格冻结独立盲测 | **PASS_RETROSPECTIVE**（4 DOI / 189 任务；0 点 0.598 → 1 点 0.984）|
| D3-G8 | 真实前瞻实验验证 | **NOT_ACHIEVED**（无新实验）|
| D3-G9 | 跨仓库联合预检 | **PASS_PRELIMINARY**（12 候选身份映射；第一仓库证据未接入）|

假设：H301 **PARTIAL**；H302 **SUPPORTED（描述性）**；H303 **PARTIAL**；
H304 **PARTIAL/FAIL**。

## 4. 回顾性盲测（03G）

- 冻结 holdout：22 DOI 中字典序最后 4 个 `10.1016/j.tca.2010.04.013`、
  `10.1016/j.tca.2016.03.002`、`10.1021/acs.jced.5b00256`、`10.1021/acs.jced.8b00217`；
  189 任务 × 预算 0/1 = 378 行预测。
- 预算 0：命中 **0.598**、平均偏差 2.13、区间覆盖 0.143；
  预算 1（同 DOI x=0.5 校准，排除目标点）：命中 **0.984**、平均偏差 0.28、覆盖 0.746。
- 聚类 bootstrap（4 个 DOI 簇）：b1−b0 命中差 0.386（CI [0.250, 0.741]）、
  覆盖率差 0.603（CI [0.429, 0.952]）。
- 性质：**回顾性**（曲线公开），不是前瞻实验；区间（±0.5 设计容差）严重未校准。

## 5. 诚实边界（摘要；详见 `DESIGN03_THEORY_LIMITATIONS.md` 与 `DESIGN03_NEGATIVE_RESULTS.md`）

- 无新实验、无新 MD、无 HPC 作业、无联网新数据；G5/G6 历史 NOT_ACHIEVED 保持，
  D3-G8 未达成。
- 一阶传播在近奇异/大误差/强曲率时失效；未含二阶项与模型误差项；端点误差相关结构未知。
- 两种可靠性方向相反；$|F_x|$ 的预测力与对比度/模型误差混淆；AUC 选择是探索性的，
  聚类 bootstrap CI 宽，未做多重比较校正。
- 误差矩阵基于同一任务上的 **MC 残差重采样**，不等于真实端点误差验证；CRAFT/M0 训练重叠
  已知（11/11 盲测端点、54/59 测试端点在 CRAFT 训练列表）。
- 获取实验假设测量无噪声、同体系内插值；2 点预算未跑；随机策略仅 5 seeds。
- 联合设计仅 7 体系/3 DOI；黏度无混合校准；水仅 1 对。
- 候选/跨仓库均为已知溶剂；第一仓库无本地可读 CSV；未计算联合加权总分；
  无盐混合物 ≠ 电解液性能。
- `bootstrap_summary.csv` 为探索性统计，未做族系误差控制。

## 6. 复现与自检

- 脚本顺序与环境见 `DESIGN03_REPRODUCIBILITY.md`；主种子 20261217；逐任务 MC 种子用
  SHA-256 派生（跨进程确定）。
- 数据/产物哈希见 `docs/design03/SHA256SUMS.txt`；输入哈希见
  `outputs/design03/design02_reproduction.csv` 与 `DESIGN03_DATA_PROVENANCE.md`。
- 测试：`.venv/Scripts/python.exe -m pytest tests/test_design01.py tests/test_design01_1.py
  tests/test_design02.py tests/test_design03.py -q`（预期全通过）。

## 7. 下一步（未完成/建议）

1. **前瞻实验验证**：选 protic 1 点策略 + 至少 1–2 个新体系做真正前瞻测量（G8）。
2. **Protic 物理修正**：HBD 交叉项/Kirkwood 关联/可极化 MD，而非再跑固定电荷 MD。
3. **预测区间校准**：split-conformal / 分层校准，替换 ±0.5 设计容差（当前覆盖不足）。
4. **多物性数据扩展**：补充同 DOI/pair/T/x 的 ε+黏度+盐体系；黏度 G 交互参数校准。
5. **误差传播扩展**：二阶/区间传播、真实端点协方差、模型误差项进入解析方差；
   统一两种可靠性的方向冲突。
6. **统计强化**：预先注册风险特征/阈值，多重比较校正，pair/体系分层模型，
   前瞻冻结盲测（非字典序留出）。
7. **跨仓库接入**：补第一仓库稳定性/Li+ 配位证据后，再做联合 Pareto（当前只预检）。
8. **多组分/含盐/温度迁移**：当前只覆盖无盐二元溶剂混合物。
