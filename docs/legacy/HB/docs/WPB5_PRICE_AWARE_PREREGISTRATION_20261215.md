# WPB5 价格感知采集（price-aware acquisition）预注册

- 预注册时间：2026-12-15（**在任何 price-aware 结果产生之前**）
- 分支：`codex/wpb5-d6-d8-20261212`
- 授权：用户 2026-12-15「都授权」
- 状态：`OPEN`

---

## 1. 问题

G3 复核发现：池内单位 label 成本跨度 **14.4 倍**（AN 0.512 ↔ TMP 7.349 core-h，
free 对），但 `model_v2` 与 `knn_v1` 都**不以价格为采集目标**。价格感知采集问：

> 在冻结的 12 分子池上，把采集分数除以分子的实测 label 成本，是否能在**更低的
> 成本**达到同等排名质量？

这是**纯计算**实验（用已冻结的 12 分子标签回放），不产生任何新的 ORCA 计算。

---

## 2. 实验设计（不修改任何冻结工件）

- 复用冻结回放 `scripts/production/analysis/run_wp5_AB_replay.py` 的机制，**不改原文件**；
  新增一个策略文件写出到**新**目录 `outputs/.../wpb5_price_aware_20261215/`。
- 新基线名：`price_aware`。采集分数 = 现有 `ranking_aware` 的 top-k 成员熵（与
  现有基线同源），除以该分子的**实测 label 成本**：
  - task A：free 对（M + M_plus）实测成本
  - task B：Li 对（LiM_plus + LiM_2plus）实测成本
  成本取自 `anfreq_cost_basis.csv` 的 label 成本（证据 pass + 重复 pass 之和）。
  成本下限取 1e-6 core-h 避免除零。
- 其余实验设置（初始集 `INITIAL_SEED_SIZE`、随机种子、20 repeats、4 个 executed
  models、`knn_v1`/`model_v2` 两个版本）全部沿用冻结回放，不调。
- 对照臂：现有四个基线（random / diversity / uncertainty / ranking_aware）在**同一
  run_root 设置下**的结果（直接用冻结的 `model_v2/` 等已发布表，不重跑）。

---

## 3. 预注册判定（仅描述性对比，不作确认性结论）

对每个 (task, executed_model, acq_version, repeat) 定义**成功**为首次达到
`O_3 ≥ 2/3` 且 `R_3 ≤ 0.10 eV`（与停止预算同一门槛——非新阈值）。记该 `n_T` 时的
累计成本（含 task B 前置）为**成功成本**。

对每个对照基线 `b ∈ {ranking_aware, uncertainty, diversity, random}`（仅同 task、
同模型、同版本）比较：

- `n_success`：20 repeats 中达到成功的个数
- `median_cost_to_success`：成功 repeats 的成功成本中位数

| 判定 | 条件 |
|---|---|
| `LOWER_COST` | `n_success(price_aware) ≥ n_success(b)` **且** `median_cost_to_success(price_aware) ≤ 0.8 × median_cost_to_success(b)` |
| `NOT_DEMONSTRATED` | 其余 |

不声称统计显著性；`LOWER_COST` 只是描述性优势，必须同时报 `n_success`。

---

## 4. 不做

- 不在主集以外的新分子上重跑（扩池结果另算）。
- 不改冻结回放的任何已发布数字。
- 不把 price_aware 的结论外推到未测分子。
