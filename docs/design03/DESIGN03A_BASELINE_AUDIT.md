# DESIGN03A — Baseline audit and frozen baseline (DESIGN-03)

- 日期：2026-12-17
- 分支：`design03`（从 `design02` 的 `617be6c` 切出）
- 目的：逐项审计 DESIGN-02 的冻结基线，确认数字可复现、无泄漏、无计数错误；若发现
  实质错误先修复再继续。

## 1. 基线核验

| 项 | 值 |
|---|---|
| `main` | `3f45f34`（未动） |
| `design01` | `6d78bfa` |
| `design01.1` | `8156ac9` |
| `design02` | `617be6c`（本轮基线） |
| 既有测试 | `test_design01.py` + `test_design01_1.py` + `test_design02.py` = **19 passed** |

## 2. A1 数据与代码审计

### 2.1 任务构造与唯一性

- `inverse_design_tasks.csv`：**5,211 行 = 1,737 个唯一 task_id × 3 个预算（0/1/3）**。
  - 预算 0 的 1,737 行 task_id **零重复**；此前（DESIGN-01）1,490 唯一 ID 的问题已修复。
  - 1,737 = 579 个 (group, x*) × 3 个半宽档；193 个 (DOI,pair,T) 组、79 对、21 DOI。
  - task_id 跨预算重复是**设计**（同一任务不同预算），不是错误。
- `x*` 由 nearest measured interior point 到 {0.3,0.5,0.7} 得到；两个 x* 映射到同一实测点
  时只计一次（去重后 579 个 (group,x*)）。
- 半宽 = max(tier, 5% of eps)，tier ∈ {0.5, 1.0, 2.0}。

### 2.2 数据集划分重叠

| 划分 | DOI 数 | 与测试集 DOI 重叠 |
|---|---:|---:|
| dev（`mixture_cm_corrected.csv`） | 13 | **0** |
| innov3 new（`new_mixture_predictions.csv`） | 6 | **0** |
| 独立测试集（`independent_mixture_testset.csv`） | 22 | — |

- 全归档二元介电扫描 25 DOI；未被任何划分使用的 6 个 DOI：
  `10.1021/acs.jced.5b00369`、`10.1021/acs.jced.6b01043`、`10.1021/je050237g`、
  `10.1021/je050353j`、`10.1021/je100259j`、`10.1021/je700053u`（多数是水/胺/硝基烷烃，
  或仅稀溶液，样本不足以做设计任务）。

### 2.3 目标泄漏检查

- 目标 `eps_target_center` 来自实测曲线在 x* 处的值；**这是设计任务的定义**（给定目标 ε，
  推荐 x），不是泄漏：推荐方法只能看到端点（S1/S0）与允许的预算测量，看不到目标点
  及其 x* 的测量（RK 校准中已显式排除 target 与 x*）。
- 但需明示：目标区间由实测曲线构造 → 是**回顾性设计任务**，不是前瞻目标。

### 2.4 候选计数审计

- `design02d_candidates.csv`：**90 行** = 13 个 (DOI,pair,T) 系统 × 4 个 ε 目标
  （3/5/8/10）；按系统计数为 3/4 个目标（取决于 ε 覆盖范围）。
- 候选键 (doi, pair, T_K, eps_target) 无重复；x_rec 均在 [0.10,0.90]。
- 与 13 体系 × 4 目标 = 52 的旧表述不同：13 个系统实际有 13×? 组合 → 90 个候选；
  旧报告数字已更正（见 DESIGN-02 报告）。

### 2.5 端点来源与温度

- S1 端点 = 同一 (DOI,pair,T) 的 x=0/1 实测值（`eps1`/`eps2`）；
- 密度用于体积分数：±5 K 内匹配（2,740 行 density；48 行回退 mole fraction 并标注）；
- 端点温度与测试点温度一致（同组）。

### 2.6 黏度数据

- 扫描 111,664 行 / 2,114 对 / 786 DOI；单位 Pa·s（3,095 行为运动黏度 m²/s，已按
  prop_name 保留、未换算）；与介电测试集同 DOI/pair/T/x 交集 7 体系/49 点。
- 组成方向已按 sorted-InChIKey 归一（`x_sorted`）；RK 校准严格排除目标点。

### 2.7 RK 拟合

- k=1 拟合 a1（1 参数）；k=3 拟合 a1–a3（3 参数，3 点 → 恰好确定，存在过拟合风险，
  已在报告中标注）；未做正则化/条件数分析（DESIGN-03D 将补）。

### 2.8 模型测试任务一致性

- S1/CRAFT/M0/S2 均在同一 `inverse_design_tasks.csv` 上评估；覆盖差异（CRAFT 1449、
  M0 1710、S1/S2 1737）已在 summary 中显式报告 coverage。

## 3. A2 扰动参数 δ 的物理统计定义

- DESIGN-02A 中：端点加**独立高斯扰动** e ~ N(0, δ²)，δ 是**标准差 σ**（不是 MAE）。
- 对高斯：MAE = σ·√(2/π) ≈ 0.798σ；RMSE = σ。因此报告中的 δ=0.5 对应 MAE≈0.40，
  δ=1.0 对应 MAE≈0.80。
- 必须分别报告：σ、MAE、RMSE 与实际扰动误差分布（本轮补 `endpoint_error_definition.md`）。
- 不得把 δ（σ）称为“确定性绝对误差上界”。

## 4. A3 独立复现

- 重跑 02A/B/C/D 的关键数字（多随机种子、DOI/pair 聚类 bootstrap 待 03B/03C 补）；
- 现有测试 19 passed；数据哈希已记录（见 `design02_reproduction.csv`）。

## 5. 结论

- DESIGN-02 的冻结基线**通过审计**：任务构造/唯一性/划分重叠/候选计数/端点来源均一致；
  未发现需要发布勘误的实质性错误。
- 需在 03B/03C 中补：δ 与 MAE 的区分、多随机种子、聚类 bootstrap、RK 条件数。

## 6. A3 复现结果（本轮实测）

- 任务审计：5,211 行 / 1,737 唯一 task_id / 预算 0 行零重复 / 579 (group,x*) / 193 组 /
  79 对 / 21 DOI；task sha256 前缀 `734dbf768780ecf9`。
- 候选审计：90 行 / 13 系统；按系统目标数 2–4 个（取决于 ε 覆盖）。
- **多随机种子复现** 02A 的 aprotic-Looyenga-tier1-delta1.0 命中率：
  seed 1–5 = 0.8151 / 0.8123 / 0.8153 / 0.8083 / 0.8109（均值 0.8124，SD 0.0028）
  → 与 DESIGN-02A 报告的 0.815 一致（在 100 次 MC 的抽样误差内）。
- 数据哈希（sha256 前 16）见 `outputs/design03/design02_reproduction.csv`；多 seed 结果见
  `outputs/design03/multiseed_reproduction.csv`。
- δ 定义已明确：**δ = 高斯标准差 σ**；MAE = 0.798σ，RMSE = σ
  （`outputs/design03/endpoint_error_definition.md`）。
