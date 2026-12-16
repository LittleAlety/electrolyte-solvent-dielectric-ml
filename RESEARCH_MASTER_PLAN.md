# RESEARCH_MASTER_PLAN — Physics-Sufficiency-Guided Prediction and Design of Electrolyte Solvents

- 仓库：LittleAlety/electrolyte-solvent-dielectric-ml（Repo B）
- 建立：2026-12-16
- 基线：仓库 `b5e43bb`（B779），v7.7 `IN_PROGRESS`
- 状态审计：`docs/innovation/REPO_STATUS_AUDIT_20261216.md`

## 1. 目标

建立**物理信息充分性**驱动的电解液溶剂与混合溶剂介电行为预测、解释与设计框架：
判断在给定预测任务上，L0 结构模型、L1 DFT 电子描述符、L2 数密度/构象/液相有效关联、
L3 显式分子间关联或 MD、L4 独立实验，哪一层已经足够；并据此做候选设计。

不做“加描述符→训练→比 MAE”的重复模式；从物理问题（极化分解、非理想混合、充分性）
改变预测表示与目标。

## 2. 立即审计结论（2026-12-16）

1. 仓库处于 v7.7 `IN_PROGRESS`（科学与全仓 QA 均未通过），定时已 `PAUSED`；HPC 队列
   为空；最近 v7.7 作业多数 COMPLETED（4818135 TIMEOUT、4967956 FAILED 已重试为
   4982148）。
2. Git：本地领先 83、落后 1；本轮 `fetch` 因网络失败；工作区约 690 个 CRLF 归一化
   修改（非本轮改动，不提交）。
3. 与本计划直接相关的数据：纯液体 `data/dielectric_v04.csv`（248 行）；二元混合
   2,278 点 / 36 对 / 13 DOI（开发）+ 55 点 / 5 对 / 1 DOI（冻结外部）；密度/黏度/ThermoML
   语料在 `data/` 与 `data/raw/`。
4. 已做的 INNOVATION-3 第一轮（见 §4）：Looyenga 优于 Lichtenecker（PASS），超额极化
   模型与外部检验未过（FAIL）。

## 3. 工作包与优先级

| 优先级 | 工作包 | 状态 |
|---|---|---|
| P0 | 审计与同步（本文件 + `REPO_STATUS_AUDIT`） | 本轮完成；git 网络待恢复 |
| P0 | INNOVATION-0 竞争研究表 `NOVELTY_MAP.md` | **已完成（初版，摘要级；全文核对仍 TODO）** |
| P0 | INNOVATION-1 独立实验基准 | **部分完成**：NBS514 73 + benchmark v2 188 新分子；1 新混合体系；主来源独立性未核实 |
| P0 | INNOVATION-3 非理想混合 | 已完成多轮（dev LOBO、冻结外部、全归档新体系 43→85 对）；结论：无统一最优规则，依赖家族/含水 |
| P0 | INNOVATION-2 极化分解与 g_eff 反演（M0–M5） | **n=79 已跑；M3=CRAFT-ε 已实现（77 共同 MAE 4.80 优于全部）；μ_eff 归因；H 键分层**；见 `docs/innovation/INNOV2_ROUND3_20261216.md` |
| P1 | INNOVATION-4 MD 验证 | 已有 200 ps 预检 + seed-2 重复（未收敛：n_eff 8.5/15.1；固定电荷低估 0.40–0.50×；bromobenzene 种子差 34.5%）；极化 MD 仍 BLOCKED |
| P1 | INNOVATION-5 物理信息充分性分级 | 原型 + LOFO + 家族门控 + LODO 来源分组；AD 距离不能判别外部误差；M4 跨来源最稳 |
| P1 | INNOVATION-6 逆向溶剂设计 | **初步筛选**（COMBAT 12 候选 + 5 二元设计区间；未达 10–20 目标，如实标注） |
| P0 | INNOVATION-2 追加 | M3=CRAFT-ε 强基线已对比；μ_eff 归因；H 键/化学类分层；g_eff 可预测性；见 `outputs/innovation/innov2/*.md` |

## 4. 本轮已产出的真实结果（INNOVATION-3）

- 开发集 36 对体系等权 MAE：Looyenga 0.7293（最佳）< Bruggeman 0.7379 < 体积线性 0.8604
  < Lichtenecker 0.8734 < CM 1.3129 < 摩尔线性 1.4928。
- G-I3-A PASS（Looyenga 相对 Lichtenecker 改善 16.5%，体系 bootstrap 95% CI 不含 0）；
  G-I3-B FAIL（超额极化模型未超过最佳基线）；G-I3-C FAIL（外部 5 体系略差于
  Lichtenecker）。
- 预注册、脚本、结果、数据全部落盘：
  `docs/innov3_mixture/{PREREGISTRATION_INNOV3_MIXTURE.md,INNOV3_RESULTS_20261216.md}`、
  `scripts/b752_mixture/innov3_lobo_excess.py`、
  `outputs/b752_mixture/{innov3_lobo_excess.json,independent_mixture_points.csv}`。

## 5. 下一步（按“最接近实际成果”）

1. **解决 Git 同步并推送**（先合并 `origin/main` 的 1 个提交；工作区 CRLF 噪声单独处置）。
2. **INNOVATION-2**：用现有 ε/密度/折射率数据建立 Kirkwood–Fröhlich/Onsager 方程与
   g_eff 反演，跑 M0–M5 统一基线的首轮（无需新 DFT）。
3. **INNOVATION-3 修正**：针对 LOBO 负结果，不重调判据；把“excess_cm 外部异常”挂在
   更多独立来源（INNOVATION-1）上检验，否则只作开放问题。
4. **INNOVATION-0**：完成 6 篇文献的竞争表（`NOVELTY_MAP.md`）。
5. **INNOVATION-1**：按 DOI/source 与分子/家族分组，补齐独立外部测试资源。

## 6. 纪律

- 不泄漏目标数据；不改测试集；不降低验收门槛；失败判据不改写。
- 预注册在查看冻结外部结果之前写入；外部集只评价一次。
- 不改 v7.7 已冻结结论与失败分母。
