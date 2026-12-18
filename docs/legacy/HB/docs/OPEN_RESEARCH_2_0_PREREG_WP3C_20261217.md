# OPEN RESEARCH 2.0 预注册：WP3C — OR-P6 的 66 对系综边界与机制（Q2）

- 日期：2026-12-17
- 问题归属：**Q2（化学环境如何改变电子结构；构象系综）**
- 数据：Repo A 自身已冻结产物（零新计算）：
  - `outputs/physics_completion/open_research/wp_a1_20261217/unified_physical_response.csv`
    （主集 12 的 `D_coord_ev`（系综）、`D_coord_single_ev`、`D_electronic_ev`、
    `D_thermal_ev`、`D_ens_ev`）
  - `outputs/physics_completion/ensembles/production_ensemble_labels.csv`
  - `outputs/physics_completion/ensembles/production_ensemble_weights.csv`
  - `outputs/physics_completion/wpb7_20261216/electronic_features.csv`（单构象 primary G）
- 性质：**OR-P6 后续机制分析**，不改变 OR-P6 的 FAIL 判定。预注册判据在聚合统计量
  计算前冻结（已看过部分结构/样本值，非盲法）。

## 0. 定义与代数恒等式（明确不当作预测）

主集 12，四个状态 s ∈ {M, M+, LiM+, LiM2+}：
- `D_elec`、`D_single`（=D_elec+D_thermal）、`D_ens`（仓库约定 = D_single − D_ensemble）、
  `D_ensemble = D_single − D_ens`。
- 逐状态 ensemble 修正：`δ_s = G_primary(s) − G_ensemble(s)`
  （`G_primary` 取 `production_ensemble_weights.csv` 的 primary 行；
  `G_ensemble` 取 labels 的 `g_ensemble_kcal`）。
- **精确会计恒等式**（仅作核算，不当作独立预测理论）：
  `D_ens = δ_M − δ_Mp − δ_Li1 + δ_Li2`；脚本逐分子核算残差必须 <1e-4 eV。
- 逐状态贡献 `c_M=+δ_M`、`c_Mp=−δ_Mp`、`c_Li1=−δ_Li1`、`c_Li2=+δ_Li2`；
  主导状态 = `argmax_s |c_s|`。
- 对任意无序分子对 `(i,j)`，排序翻转条件 `sign(m_single) != sign(m_single − ΔD_ens)`
  （等价于 `|ΔD_ens| > |m_single|` 且同号）是**恒等式**，只用于核算，不作为预测规律。

## 1. 假设与判据

### H3C-1（电子→单构象的翻转是少数）

- 样本：主集 12 的全部 66 个无序分子对。
- `flip_ES` = `D_electronic` 排序与 `D_single` 排序相反的分子对数。
- 判据：`flip_ES ≤ 10/66` → PASS；否则 FAIL。

### H3C-2（单构象→系综的翻转是少数）

- `flip_SE` = `D_single` 排序与 `D_ensemble` 排序相反的分子对数。
- 判据：`flip_SE ≤ 10/66` → PASS；否则 FAIL。

### H3C-3（Li 配位态主导系综修正）

- 对每个分子，计算 4 个状态对 `D_ens` 的贡献 `c_s`（精确会计）；找出主导状态。
- 判据：**≥6/12** 个分子的主导状态属于 `{LiM+, LiM2+}` → PASS；否则 FAIL。

### H3C-4（TMP/SL 的机制性差异；描述性）

- 报告 TMP、SL、DME 的逐状态 δ、offset（G_primary−G_min）、lowering（G_min−G_ensemble）、
  配分函数 Q、有效构象数 n_eff（由 Boltzmann 权重 `1/Σw_i²` 计）。
- 不作 PASS/FAIL；用于解释 TMP/SL 排序翻转与 D_ens 的抵消/放大。

## 2. 次要指标（描述性，不作确认性判定）

- 三个排序的 Spearman：`D_elec`、`D_single`、`D_ensemble`；Top-6/Top-3 Jaccard。
- 66 对的 |ΔD_ens| 与 `|m_single|` 的分布；翻转对列表。
- 逐分子 `D_ens` 与会计恒等式的最大残差（必须 <1e-4 eV，否则报告不一致）。
- 所有 12 分子的逐状态 δ、offset、lowering 表；Q/n_eff。

## 3. 本轮不做

- **不改写 OR-P6 的 FAIL**；不把“翻转条件恒等式”包装为预测理论。
- 不启动新计算；不扩展到扩展 11（无系综标签）。
- 不把主集 12 的机制外推到 W21-246 或液相。
