# OPEN RESEARCH 2.0 预注册：WP7 — 最终筛选接口与联合 Pareto 准备（跨仓库）

- 日期：2026-12-17
- 问题归属：**跨仓库接口（下游验证支线）**
- 数据：Repo B @ `617be6c`（只读）：
  - `outputs/innovation/innov6/innov6_candidates.csv`（v1，12 行）
  - `outputs/innovation/innov6/innov6_candidates_v2.csv`（v2，8 行）
  - Repo A WP6 交接表（`microphysics_handoff_246.csv`、`microphysics_handoff_A23.csv`）
  零新计算。
- 性质：**接口/Pareto 准备与分层验证**；不作新的物理机制假设检验。

## 0. 物理量边界（先写死）

绝不混淆：计算氧化自由能（Repo A S_f/S_Li）、GFN2 垂直 dSCF IP 代理（Repo B）、
实验氧化起始电位、真实电化学窗口、纯组分物性（ε/黏度/闪点等）、混合物宏观性质。
本 WP 的候选池是 **INNOV6 v1/v2 候选**（已知溶剂；非新分子），只做接口与 Pareto 演练，
不宣称发现新电解液。

## 1. 合并与角色

- 合并 v1 (12) 与 v2 (8)，按 InChIKey 去重，得到并集（预期 13：v1 独有 DBE/TEGDME/G3/PRN/DMDS；
  v2 独有 MEIM）。
- ε 轴：
  - 优先实测 `De`（v1/v2 的 `De` / `eps_used`，`eps_source=measured_De`）；
  - 对 v2 新增 MEIM，使用 `eps_used=CRAFT_predicted`，**明确标注不是实验值**；
  - `eps_used` 与 `eps_source` 都保留。
- 角色：
  - `high_eps`：v1 `criteria` 含 `high_eps`，或 v2 新增高 ε 候选（MEIM）；
  - `diluent`：v1 `criteria` 含 `diluent`；
  - 其余按 v1 criteria（`pareto_front`）单列；不强行把 diluent 与 high_eps 混为一个优化方向。

## 2. 假设与判据

### H7-1（Repo A 氧化轴覆盖不足以做联合 Pareto）

- 判据：有 Repo A `S_f` 的 INNOV6 候选数 **< 5** → PASS（说明 A×B 的“S_f-Pareto”只有 ≤3 点，
  不具判别力，只能报告覆盖缺口）；否则 FAIL。

### H7-2（GFN2 氧化代理改变高 ε 组的 ε-黏度前沿）

- 样本：`high_eps` 组中同时有 `eps_used`、`Viscosity`、`gfn2_IP_free_gas_ev` 的候选。
- 层 1：Pareto 轴为（ε max, 黏度 min）；
  层 2：Pareto 轴为（ε max, 黏度 min, GFN2 IP max）。
- 判据：两层的非支配集合**不同** → PASS（加入氧化代理改变前沿）；相同 → FAIL。
- 说明：GFN2 IP 是垂直 dSCF，不是 Gibbs；此检验只用于接口演练，不作机制确认。

### H7-3（Pareto 实现与 Repo B INNOV6 v1 一致）

- 使用 v1 的 12 个候选与（De max, FlashPoint max, Viscosity min）三轴做非支配排序，
  检查是否复现 v1 的 `in_pareto_front=True`（8 个）。
- 判据：集合完全相同 → PASS；否则 FAIL（并报告差异）。

### H7-4（不合成单一分数）

- 本 WP 不得产生任意加权综合评分；所有 Pareto 只在明确轴与方向下做支配关系。
- 这是一个合规检查（不是数值假设）：若输出含加权总分 → 违规；本 WP 不输出。

## 3. 输出

- `innov6_joint_table_13.csv`：并集候选 + 各轴 + 来源/角色 + 可用性标志。
- `pareto_layers.csv`：逐候选、逐层（B-pure, GFN2-high-eps）的 `on_front`/`dominated_by`。
- `wp7_summary.json` / `wp7_report.md`。
- 明确：没有新计算；候选都是已知溶剂；不宣称实验性能。

## 4. 本轮不做

- 不把 GFN2 IP 当 S_f；不把不同层混成一个“稳定性分数”。
- 不把 pure-solvent ε/黏度当电解液性能；不预测宏观性质。
- 不改写 H701–H703、OR-P6、Gate 1、T6。
