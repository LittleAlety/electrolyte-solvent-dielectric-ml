# 仓库骨架（repo layout map）

> 用途：给审阅者和新会话一张「目录 → 职责 → 产物落点」的对照图，并说清哪些东西**不可改**。
> 本文档由 `tests/test_repo_layout.py` 强制覆盖：顶层目录、`scripts/` 子包、
> `outputs/physics_completion/` 子包、`outputs/` 非周子目录、新的 `outputs/weekNN/`、
> `src/electrolyte_ranking/` 模块、`data/` 子目录，以及 `docs/NN_*.md` 的编号区间——
> 只要没登记，测试就失败。

## 1. 顶层

新读者先看 [PROJECT_GUIDE.md](PROJECT_GUIDE.md)：权威账本、后续安排、核心实现和网页维护入口；
历史研究按主题从 [progress/README.md](progress/README.md) 进入。根 README 与 Pages 当前进度由生成器读取账本；
历史周报与当前生产不混为同一验收快照。
发布层将 primary、系综 accepted、前沿解析与身份证据登记分层展示；前沿分母由当前
`production_ensemble_weights.csv` 的成员集推导，并与 `frontier_localization.csv`、
`frontier_identity_evidence.csv` 交叉核对及登记源字节哈希。`verified` 仅是证据表标记，
不是发布生成器独立认证的完整科学身份 QC。下方职责表中的历史计数和“未启动”描述不作为实时队列依据。
[2026-10-22 批次/片段修复记录](hpc_batch2_repair_20261022.md) 保存已授权范围、拒绝任务、非敏感来源哈希与新作业身份；
核心片段旋转/分批映射的回归位于 `tests/test_build_torsion_probe_package.py`，不把预检通过视为新盆地验收。

| 路径 | 职责 | 是否入交付 |
| --- | --- | --- |
| `config/` | 版本化配置：`scientific_definitions.yaml`（旧定义，冻结）、`physics_completion_v1.yaml`（新阶段 WP0-WP6 的量名 / 样本 / 预算 / 停止规则）、`prereg.yaml` | 是（week37 收录 v1） |
| `data/` | 输入与参考：`anchors/`（氧化锚点及其原始复核）、`metadata/`（样本集）、`references/`、`structures/` | 是 |
| `docs/` | 文档：`NN_*.md` 保留历史稳定链接，`progress/` 按研究主题分散原 README 周志，另含协议、结论迁移表、结题报告和本骨架图；`docs/assets/` 是终端站点的静态资源；站点入口三件在 `docs/` 顶层：`index.html`、`404.html`、`.nojekyll` | 是 |
| `outputs/` | 全部产物：`weekNN/` 逐阶段载荷 + `manifest.json`、`physics_completion/` 新阶段、`figures/`、`gate1/`、`state_identity/`、`decision_state/`、`phase2_p1a/`、`smoke/`、`_tools/`、`_weekNN_scratch/` | 是（镜像到仓库外 `成果输出（part2）`） |
| `scripts/` | 入口脚本：顶层扁平历史入口 + `production/`（当前生产流程，六分类）+ `wp_production/`（历史入口兼容层） | 源码；生成器与关键测试随 week44 收录 |
| `src/electrolyte_ranking/` | 可复用库（18 个模块）：`orca`、`xtb`、`qc`、`provenance`、`uncertainty`、`ranking`、`robustness`、`decision_state`、`paper`、`toolchain`、`pc_batch`、`wp2`、`wp3`、`wp3_production`、`wp4`、`wp5`、`wp6`、`wp7`（`wp2`–`wp7` 属**旧** WP 编号，见 §2.1；`wp3_production` 是 **v2.1/v3.0 新体系** 的 WP3 生产契约模块） | 部分（`pc_batch.py` 随 week44 收录；`wp3_production.py` 随 WP3 生产批次收录） |
| `structures/` | 起始几何：`conformers/`（构象池）、`li_motifs/`（Li 配位 motif）、`microsolvation/`（微溶剂化） | 是 |
| `tests/` | pytest 契约：生成器 `--check`、镜像一致性、冻结哈希、脚本索引、骨架覆盖等 | 部分（`test_physics_completion_batch.py` 随 week44 收录） |
| `work/` | 运行期暂存：队列 stdout、生成器基线缓存、监守单实例锁、ORCA scratch | **否**（`.gitignore` 忽略 `work/*`，仅 3 个文件白名单） |
| `deliverables/` | **交付镜像入库副本**：`part1/`（Stage 0–24 / week1–week25）与 `part2/`（评审实施方案 WP1–WP7 + physics_completion_v1 批次），各含 9 类「按成果种类」目录 + `README.md` + `进度说明.md` + `SHA256SUMS_新结构.txt` + 路径映射表。与仓库外 `成果输出（part1）/`、`成果输出（part2）/` 内容一致，入库是为了让 GitHub 上可直接浏览交付件 | 是 |
| `computations/` | **计算分类根目录（2026-12-10 新增）**：每次计算/每个进行中的部分一个批次子文件夹，按 WP 分类：`wp0_definition/`、`wp1_method_audit/`、`wp2_ensemble/`、`wp3_redox/`、`wp4_li_coordination/`、`wp5_ml/`、`wp6_explicit_solvation/`、`recovery/`、`accounting/`、`evidence/`、`_incoming/`（收到未归档的暂存）。每个批次写 `BATCH.md`（方法/基组/溶剂/腿清单/HPC 包名与 job id/结论）；原始 ORCA 文件仍留在 `work/`，此处只记路径。入口见 `00_START_HERE.md` | 是（新） |
| `archive/` | **归档区（2026-12-10 新增）**：`historical_weeks/`（week1–week35 历史载荷，迁移前仍在 `outputs/weekNN/`）、`deliverables/`（旧交付副本）。迁移为分批进行，未完成前原位置保持不变 | 是（新） |
| `catalog/` | **计算通讯录（2026-12-10 新增）**：只放索引与导航视图，**移动/复制任何真实文件**。`index.csv`/`index.json` 一行一个可追踪计算单元（`calc_key` 稳定逻辑名 + `alias` 人读短名 + `raw_ref`/`ledger_ref` 指向身），`aliases.csv` 短别名映射，`views/by_{molecule,state,method,status,batch}/*.md` 为可重建导航视图。由 `scripts/production/release/build_catalog.py` 从既有账本生成；`tests/test_catalog.py` 守卫「每单元可解析回证据、alias 不悬空」。复杂编号（job_id/package/sha）继续当身份证，catalog 只当通讯录 | 是（新） |
| `.toolchain/`、`.venv/`、`.mamba/` | 本机工具链与运行环境（**不入库**）：`.toolchain/xtb/xtb-6.7.1/bin/xtb.exe`、`.venv/`（收口链用的解释器）、`.mamba/`；ORCA 在仓库外 `E:\orca_6_1_1\orca.exe`（定位见 `src/electrolyte_ranking/toolchain.py`）。骨架测试按 `startswith(".")` 跳过点目录，因此本行是人读登记 | 否 |

顶层文件：`00_START_HERE.md`（**人读唯一入口**：我要找 X 速查表 + 计算分类规则）、
`README.md`（由 `scripts/build_github_readme.py` 确定性生成的项目入口，**不要手改**）、
`计划.md`（研究计划 v1）、`FINAL_CONCLUSIONS.md`、`资料导航.md`；**OPEN RESEARCH 阶段**：`OPEN_RESEARCH_PLAN.md`、`NOVELTY_MAP.md`、`HYPOTHESIS_REGISTER.md`、`CROSS_REPO_EXPORT.md`（2026-12-17 新增，零新计算）；**OPEN RESEARCH 2.0 阶段**：`OPEN_RESEARCH_2_0_PLAN.md`、`HYPOTHESIS_REGISTER_2_0.md`（2026-12-17 新增，WP1 资源审计）；**OPEN RESEARCH 2.1 阶段**：`OPEN_RESEARCH_2_1_PLAN.md`、`HYPOTHESIS_REGISTER_2_1.md`、`PHYSICAL_THEORY_CANDIDATES.md`、`COMPETING_MECHANISMS_MATRIX.csv`、`INDEPENDENT_PREDICTION_REGISTER.csv`、`ELECTRONIC_STATE_VALIDITY_AUDIT.md`、`CONFORMATIONAL_DECOMPOSITION_REPORT.md`、`POWER_AND_COMPUTE_BUDGET.md`、`CROSS_REPO_HANDOFF_2_1.md`、`OPEN_QUESTIONS_AND_NEXT_RESEARCH.md`、`OPEN_RESEARCH_2_1_FINAL_REPORT.md`、`REPRODUCIBILITY_MANIFEST.json`（2026-12-17 新增）; **OPEN RESEARCH 2.2 阶段**：`OPEN_RESEARCH_2_2_MASTER_PLAN.md`、`OPEN_RESEARCH_2_1_INDEPENDENT_AUDIT.md`、`ELECTROSTATIC_REFERENCE_AUDIT.md`、`CHARGE_FIELD_COORDINATION_DECOMPOSITION.md`、`RESPONSE_TRANSFERABILITY_THEORY.md`、`CONFORMATIONAL_SUFFICIENCY_REPORT.md`、`REDUCTION_STATE_DIAGNOSTICS.md`、`MANY_BODY_RESPONSE_REPORT.md`、`ORP5_SEQUENTIAL_DESIGN.md`、`CROSS_REPO_HANDOFF_2_2.md`、`INDEPENDENT_PREDICTION_RESULTS.csv`、`HYPOTHESIS_REGISTER_2_2.md`、`NOVELTY_AND_COMPETING_THEORIES.md`、`HPC_RESOURCE_LEDGER.csv`、`OPEN_RESEARCH_2_2_FINAL_REPORT.md`、`INDEPENDENT_PREDICTION_REGISTER_2_2.csv`（2026-12-17 新增）; **OPEN RESEARCH 2.3 阶段**：`OPEN_RESEARCH_2_3_MASTER_PLAN.md`、`OPEN_RESEARCH_2_2_INDEPENDENT_AUDIT.md`、`ELECTROSTATIC_GAUGE_AND_REFERENCE.md`、`MATCHED_REACTION_FIELD_REPORT.md`、`COMMON_SHIFT_CLOSURE_AUDIT.csv`、`ORBITAL_RESPONSE_DECOMPOSITION.md`、`ION_SPECIFICITY_REPORT.md`、`FIELD_RESPONSE_THEORY.md`、`RESPONSE_TRANSFERABILITY_THEORY_2_3.md`、`DIMENSIONLESS_RESPONSE_MAP.csv`、`DEC_MINIMUM_SEARCH_REPORT.md`、`CONFORMATIONAL_SUFFICIENCY_C3.md`、`ELECTRON_BINDING_DIAGNOSTICS.md`、`MANY_BODY_IDENTIFIABILITY_REPORT.md`、`ORP5_DIAGNOSTIC_REPORT.md`、`CROSS_REPO_HANDOFF_2_3.md`、`NOVELTY_AND_COMPETING_THEORIES_2_3.md`、`HYPOTHESIS_REGISTER_2_3.md`、`OPEN_RESEARCH_2_3_GATE_STATUS.csv`、`OPEN_RESEARCH_2_3_NEGATIVE_RESULTS.md`、`OPEN_RESEARCH_2_3_FINAL_REPORT.md`、`HIGHLEVEL_METHOD_VALIDATION_2_3.md`、`RESEARCH_STATE.json`、`ACTIVE_TASKS.csv`、`BLOCKED_TASKS.csv`、`DECISION_LOG.md`、`MODEL_CALL_LEDGER.csv`、`SHA256SUMS.txt`（2026-12-18 新增，2.3 校验和；仓库根目录旧文件同名则合并）; **OPEN RESEARCH 2.4 阶段**：`OPEN_RESEARCH_2_4_MASTER_PLAN.md`、`OPEN_RESEARCH_2_3_INDEPENDENT_AUDIT.md`、`CORE_REFERENCE_ANOMALY_REPORT.md`、`ORBITAL_MATCHING_REPORT.md`、`GAUGE_CONSISTENT_RESPONSE_THEORY.md`、`MOLECULAR_RESPONSE_TENSOR_THEORY.md`、`ION_SPECIFICITY_THEORY_2_4.md`、`ION_SPECIFICITY_COMPETING_MECHANISMS.csv`、`MATCHED_REACTION_FIELD_REPORT_2_4.md`、`EMBEDDING_CAPABILITY_MATRIX.csv`、`POLARIZABILITY_TENSOR_PANEL.csv`、`FIELD_RESPONSE_VALIDITY_DOMAIN.csv`、`MANY_BODY_RESPONSE_THEORY_2_4.md`、`PAIR_AND_CLUSTER_RESPONSE_DATASET.csv`、`DEC_MINIMUM_SEARCH_REPORT_2_4.md`、`CONFORMATIONAL_SUFFICIENCY_C3_REPORT.md`、`ELECTRON_BINDING_DIAGNOSTICS_2_4.md`、`ORP5_DIAGNOSTIC_REPORT_2_4.md`、`RESPONSE_TRANSFERABILITY_THEORY_2_4.md`、`MODEL_COMPETITION_RESULTS.csv`、`INFORMATION_ABLATION_RESULTS.csv`、`INDEPENDENT_PREDICTION_RESULTS_2_4.csv`、`CROSS_REPO_HANDOFF_2_4.md`、`NOVELTY_AND_COMPETING_THEORIES_2_4.md`、`HYPOTHESIS_REGISTER_2_4.md`、`HYPOTHESIS_REGISTER_2_4.csv`、`OPEN_RESEARCH_2_4_GATE_STATUS.csv`、`OPEN_RESEARCH_2_4_NEGATIVE_RESULTS.md`、`OPEN_RESEARCH_2_4_FINAL_REPORT.md`、`MODEL_REGISTRY_2_4.yaml`、`CALCULATION_REGISTRY_2_4.csv`、`EVIDENCE_REGISTER_2_4.csv`、`PREDICTION_REGISTER_2_4.csv`、`COMPLETED_TASKS.csv`（2026-12-18 新增，2.4 校验和；仓库根目录旧文件同名则合并）（`docs/资料分类导航/` 的根目录入口指针，
原件不移动）、`pyproject.toml`、
`.gitattributes`（`* text=auto eol=lf`）、`.gitignore`、`.env.example`。

仓库外同级目录：`成果输出（part1）/`、`成果输出（part2）/`（交付镜像；其入库副本见上表 `deliverables/`）、
`_compute_archive/`（原始作业输出的确定性 zip 归档 + `.index.csv` + `.README.md`）。

### `outputs/` 子目录

- 逐周载荷：`week1` 到 `week43` 的 `weekNN/`，每个目录带自己的 `manifest.json`。
- 特殊命名的周：`week22_hardening/`（W22-H 复核）、`week24_corealign/`（Week 24 主协变对齐）。
- 跨阶段公共产物：`figures/`（含 F59-F64 六张主图）、`gate1/`、`state_identity/`、
  `decision_state/`、`phase2_p1a/`、`smoke/`。
- 一次性对账交付：`evidence18_reconciliation_20261114_codex/`（2026-11-14 的 72 位置证据矩阵
  `EVIDENCE72_RECONCILED_20261114.xlsx` + 检查转储 `.inspect.ndjson` + `evidence72_preview.png` /
  `sources_preview.png` 两张 preview；是当时的交付快照，不参与后续生产链）。
- 研究协调层：`research_master/`（t29 计划对账、t30 优先执行与 t32 首轮交付报告；纯文档层，
  不产生电子结构数据、不改冻结表）。
- 新阶段批次：`physics_completion/`，其下 26 个子包（2026-12-17 增 `open_research/` 与 `open_research_2_0/`，后者为 OPEN RESEARCH 2.0 WP1 跨仓库资源审计）：
  `acl_change_ledger/`、`active_learning/`、`anchor/`、`candidates/`、`closure/`、`compliance/`、
  `cost/`、`definition/`、`ensembles/`、`explicit_ligand/`、`explicit_solvation/`、`free_states/`、
  `frontier/`、`li_coordination/`、`li_motif_sampling/`、`li_states/`、`method_audit/`、`ml/`、
  `pair_evidence/`、`production/`、`provenance/`、`recovery/`、`sampling/`、`state_identity/`、`open_research/`、`open_research_2_0/`。
  其中 `production/` 是 **WP3（P1v/P1a/P2）** 的批次目录：`wp3_status_audit_v1.{json,md}`
  （零新增计算的状态链审计）与 `wp3_manifest_v1.{json,md}`（待授权的生产 manifest）。
  `candidates/` 是 **WP2（t7）** 的 cheap pool / core 集产物目录（含 README、manifest、P0 表）；
  `explicit_solvation/` 是 **WP6（t11）** 的 C2 执行包（选择/设计/预注册判据/预算，REQUEST-ONLY）；
  `acl_change_ledger/` 是 Windows 文件权限变更台账（范围 / 备份 sha256 / 回滚命令）。
- 审计层：`physics_completion_v2/`，其下 **13 个子包 + 1 份顶层审计**（口径见该目录 `README.md`）：
  `a00_v1_3/`、`a00_v2/`、`a00_v2_recheck_20261128_codex/`、
  `a00_v2_recheck_20261128_codex_v2/`（当前权威入口，`FINAL_SHA256_MANIFEST.json` 28/28）、
  `a02_claim_reconciliation/`、`a03_cost_audit/`、`final_verdict_v2/`（t35 的 FINAL_VERDICT 取代版）、
  `t27_navigation_audit/`、`t31_hpc_env/`、
  `wp0b_opt_qc/`、`wp0c_dec_adiabatic/`、`wp0d_hold_adjudication/`、`wp0e_label_discrepancy/`，
  与顶层 `AUDIT_t25_20261130.md`。该目录**是 v1 之上的审计/对账/主张修正层，不产生新物理数据、
  不替换 v1**；`CHEMICAL_IDENTITY_AUDIT=PASS` / `EVIDENCE_RECORD_AUDIT=HOLD` / Gate 1 =
  `NOT CLOSABLE` / C26 = `CLOSED` 四项状态不得由该层文件升级。
- 历史试算暂存：`_tools/`、`_weekNN_scratch/`、`_wp2_scratch/`（被 `.gitignore` 的 `outputs/_*/`
  忽略；`_wp2_scratch/` 是 WP2 P0 层的逐分子 xTB 记录缓存）。

## 2. 周编号与 WP 的对应

| 阶段 | 周目录 | WP | 说明 |
| --- | --- | --- | --- |
| 计划 v1：代理量 → 决策稳定性 | `outputs/week1..week23` | 早期 stage | 主题日志见 `docs/progress/`；冻结周报仍在 `docs/NN_*.md` |
| 主协变对齐 | `outputs/week24_corealign` | Week 24 | 目录名不是 `week24/`，是历史命名 |
| 论文 v6 阶段 | `outputs/week25..week35` | Week 25-35 | 其中 `week28..week34` = **评审实施方案 WP1-WP7**（`docs/50`-`56`） |
| 论文 v7 结题 | 仅镜像 `成果输出（part2）/week36` | Week 36 | 仓库内没有 `outputs/week36/`；由 `scripts/build_week36_final_submission.py` 生成 |
| 新阶段：物理证据补强与决策预算 | `outputs/week37..week43` | **WP0-WP6** | week37=WP0 定义迁移、week38=WP1 方法审计、week39=WP2 自由能标签、week40=WP3、week41=WP4 锚点、week42=WP5 ML/AL+成本、week43=WP6 显式配体 |
| 结题提交包 | 仅镜像 `week44` | — | `scripts/production/release/build_physics_completion_deliverables.py` |

**仓库内没有 `outputs/week24/`、`outputs/week36/`、`outputs/week44/`**：week24 用 `outputs/week24_corealign/`，
week36 与 week44 只存在于 part2 镜像。
镜像的周覆盖：**`成果输出（part1）` = week1–week25、`成果输出（part2）` = week28–week44**
（part2 = week28–36 旧阶段 + week37–44 新阶段）；**week26、week27 两段镜像都未覆盖**。

### 2.1 两套 WP 编号不是一回事（读者最常混的地方）

> **统一代号（2026-12-10 起）**：世代用 `E{era}`，旧 WP 用 `WPA{n}`，新 WP 用 `WPB{n}`，
> **文档与提交信息里不要裸写 "WP3"**（有歧义）。对照见 `catalog/stages.csv`：
> `E1`=week1–23（计划 v1）、`E2`=week24–35（论文 v6，含 `WPA1–WPA7`@week28–34）、
> `E3`=week37–43（physics_completion_v1，`WPB0–WPB6`）、`E4`=week44（结题包）。
> 下面是历史说明，保留原两代名称以便回溯旧文档。

仓库里同时存在**两套互不相干**的 WP 编号，代码与文档各按自己那套写，不要互相套用：

| 编号体系 | WP 覆盖 | 落在哪一周 | 代码落点 | 产物 |
| --- | --- | --- | --- | --- |
| **评审实施方案**（旧的，WP1–WP7） | WP1 证据表 / WP2 电子结构响应 / WP3 配位机制 / WP4 决策可辨识性 / WP5 Δ-learning / WP6 主动学习预算 / WP7 外部参照边界 | `outputs/week28..week34`（周报 `docs/50`–`56`） | 可复用原语 `src/electrolyte_ranking/wp2.py` … `wp7.py`（WP1 只出表，没有原语模块） | `outputs/week28..week34/*.csv` |
| **physics_completion_v1**（当前的，WP0–WP6） | WP0 定义迁移 / WP1 独立方法审计 / WP2 配对自由能标签 / WP3 排序证据与机制 / WP4 外部锚点可比性 / WP5 Δ-learning 与主动查询 / WP6 显式配体检查 | `outputs/week37..week43`（周报 `docs/58`–`64`） | 生产链 `scripts/production/`（另有 `src/electrolyte_ranking/pc_batch.py`） | `outputs/physics_completion/**` |

同名不同物：`src/electrolyte_ranking/wp3.py` 是**旧**体系的 WP3，与
`docs/61_week40_wp3_pair_evidence_mechanism.md`（新体系 WP3）没有关系；
`scripts/production/` 里的一切只属于新体系；`scripts/wp_production/` 只是它旧路径的兼容入口。

### 2.2 `docs/` 编号区间

`docs/NN_*.md` 的两位数字前缀按区间分段，由 `tests/test_repo_layout.py` 强制覆盖：

| 区间 | 内容 |
| --- | --- |
| `00-49` | 早期 stage / week 报告、协议与 QA |
| `50-57` | 评审实施方案 WP1–WP7 与论文收敛（week28–35） |
| `58-64` | physics_completion_v1 WP0–WP6（week37–43） |
| `65-65` | 本骨架图 |
| `66-66` | WP1 生产方法冻结（`66_wp1_production_method_freeze.md`，机器可读件 `config/production_method_freeze_v1.json`） |
| `67-67` | WP1 还原态三项检查协议登记（`67_wp1_reduction_state_check_protocol.md`；判据与缺口先登记、本轮未计算） |
| `68-68` | 生成器的规范运行环境 & 两个已知口径缺口（`68_generator_environment_and_known_gaps.md`，t14 收口；与 §8 的 WP2 cheap 层解释器 pin 相互独立） |
| `69-69` | 仓库布局诊断与重组提案（`69_repo_layout_restructure_proposal.md`；只读诊断 + 三档方案 A/B/C 的量化代价，**未执行任何移动**） |

不带数字前缀的文档（`claim_migration.md`、`gate1_negative_result.md`、
`physics_completion_final_report.md`、`physics_completion_protocol.md`、
`state_identity_protocol.md`、`p1v_vs_p1a.md`）是跨阶段的结论 / 协议，不受区间约束。
`docs/progress/` 是面向读者的主题日志层，只引用上述稳定文档与 `outputs/` 证据，不复制机器可读数字源。

## 3. `scripts/` 约定

三个层次，一个位置只承担一种职责：

| 位置 | 职责 | 约定 |
| --- | --- | --- |
| `scripts/` 顶层 | 被冻结产物引用的历史入口 + 全局工具（构建器、审计、图） | 顶层扁平 **169** 个入口（166 `*.py` + 3 `*.ps1`）；**不物理搬动**：`outputs/week2/SHA256SUMS`、`outputs/week3/SHA256SUMS` 与 `manifest.json` 里记的是这些路径，搬动即破坏可追溯性 |
| `scripts/production/` | **当前生产流程**，按职责分七类 | `jobs/`（提交/队列/监守）、`ingest/`（回收与导入）、`validation/`（QC/身份/证据门）、`ensembles/`（候选/覆盖/去重/恢复/采样）、`analysis/`（排序/学习/成本/合规）、`release/`（产物/镜像/归档/收口）、`wp3/`（**WP3 redox 生产清单与状态链审计**：P1v/P1a/P2 的腿结构、构象数、核时与可交付矩阵） |
| `scripts/wp_production/` | **历史入口兼容层**（HISTORICAL_ENTRY） | 每个 `*.py` 都是转发文件：在本模块命名空间内 exec 真实实现。删除即让一个已登记路径悬空 |
| `scripts/v2/` | **v1.3 阶段的只读审计脚本（历史批次，2 个）** | `a00_audit.py`（A00-v1.3 本地证据冻结、跨代对账、72 态注册表）与 `a13_verify.py`（v1.3 精化核验：证据根、全源哈希、操作数可比性）。两者均只读、不启动量化计算、只写 `outputs/physics_completion_v2/a00_v1_3/` |
| `scripts/wp4_li_coordination/` | **WP4 C1 条件配位工作目录（12 个脚本，按阶段自成目录）** | 方法带 `build_c1_method_band.py`（基于既有 128 点审计）、C1 redox 标签与配体交换结合项 `build_c1_redox_labels.py`、腿证据与 state identity `build_c1_state_evidence.py`、既有波函数上的给体位 ESP 极小 `build_esp_sites.py`、两个配位诱导反转的强制案例 `build_flip_cases.py`、motif 枚举与下批 DFT 预算申请 `build_motif_enumeration.py`、Wave 1 包组装/重建 `build_wave1_package.py` / `rebuild_wave1_package.py`、授权记录 `build_wp4_authorization_v1.py`、Slurm 头规范化 `normalise_slurm_headers.py`、ORCA C1 驱动 `orca_c1.py`、核验 `verify_wp4.py`。**不在 `scripts/production/` 的六分类内，故不进 `registry.json`** | WP4 C1 审计与证据 → `outputs/physics_completion/li_coordination/**` |

- **命名族**：`build_*`（生成器，多数带 `--check`）、`run_*`（执行器 / 队列）、
  `audit_*` 与 `check_*`（审计与校验）、`make_*`（图与提交包）、`freeze_gates.py`（冻结门）。
- **依赖方向单向**：实现层（`scripts/production/**`）**不得** import 或把 `scripts/wp_production/`
  当常规路径；反向（兼容层 → 实现层）才是允许方向。这是兼容层**可退休**的技术前提，
  由 `test_production_does_not_depend_on_the_compatibility_layer` 钉住（`_paths.py` 的
  「找不到就退回旧目录」兜底与 `build_script_index.py` 生成兼容入口两处除外）。
- **仓库根定位**：`scripts/production/` 下的脚本一律 `import _paths` 并取
  `_paths.REPO_ROOT`（按 `pyproject.toml` + `src/electrolyte_ranking/` 定位，与目录深度解耦）；
  跨分类调用同类脚本用 `_paths.script_path("<name>.py")`。不再写 `parents[N]`。
- **强制索引**（全部由 `tests/` 钉住，不许只靠自觉）：
  1. 新增顶层入口必须登记到 `scripts/README.md`（`tests/test_scripts_index.py`）；
  2. `scripts/production/SCRIPT_INDEX.md` 与 `scripts/wp_production/README.md` 是**生成物**，
     由 `scripts/production/build_script_index.py` 写出；`--check` 不一致即失败
     （`tests/test_repo_layout.py::test_production_layout_contract_holds`）；
  3. 每个生产脚本必须在 §3.1 出现（`test_layout_doc_covers_every_production_script`）。
  4. **提交前跑提交范围校验**（t16，非阻塞）：`python scripts/production/validation/check_commit_scope.py --staged --allow group=<你的组>`，
     并核对 `git status --short` 只列出自己的路径。2026-11-26 的 `f2cd883` 用**不带路径**的
     `git commit -F -` 提交了整个共享索引，把 wp0 已 `git add` 未 commit 的 t4 文件一并带走
     （实测 **37 = 12 外来 + 25 自有（24 wp3 + 1 仓库骨架文档）**）。Lead 裁决 **不做 rebase**，
     改为强制 path-scoped 提交（`git commit -m … -- <paths>`）。**默认不装 pre-commit 钩子**：
     钩子不随仓库分发（需 `core.hooksPath` 配置），默认拦截还可能卡住队友的无关提交；
     等本轮冲刺收尾再议。校验脚本只读、可离线复算（`--staged` / `--commit <sha>` / `--self-audit`）。
     **控制台输出一律 ASCII**（`VERDICT: CLEAN` / `VERDICT: FOREIGN=<n>`），Windows GBK 终端不会乱码；
     `--json` 也用 ASCII 转义。其它需要输出中文的脚本请显式设 `PYTHONIOENCODING=utf-8`，
     否则 `cp936` 控制台会显示成乱码（脚本本身写 UTF-8 文件没问题）。各组成员示例：
     `--allow group=wp3`（WP3）/ `group=wp2_labels`（WP2）/ `group=t4_wp0c`（WP0-C）/
     `group=wp0_evidence`（WP0 证据）/ `group=wp4_li`（WP4）/ `group=wp5_ml`（WP5）/ `group=config_shared`（共享配置）。
     **并发纪律**：核验自己的提交一律用**显式 sha**（`--commit <sha>`），不要用 `--commit HEAD`——
     共享工作树里 HEAD 会被队友的提交顶掉（2026-11-26 实测：`26c0d1c` 落地后 HEAD 很快变成
     WP2 的 `fec4d8d`，用 HEAD 核验会核到别人头上）。脚本对 `--commit HEAD` 会在 stderr 打一行
     提醒并解析出当前 sha，报告标签也用解析后的 sha；这条提醒是工具级保险，不能替代写 sha 的习惯。
     **目录写法**：`--allow` 的目录参数要写成 `dir/*`；`dir/` 与「仓库里已存在的 `dir`」会被脚本
     自动归一成 `dir/*` 并在 stderr 打 note，不存在又无通配符的路径保留字面值并打 WARNING
     （提示写 `dir/*`）。原因：WP2 写 `--allow outputs/physics_completion/candidates/` 时，
     fnmatch 只匹配该字符串本身、不匹配子路径，自家 7 条全被报 FOREIGN——一次误报就足以让人
     以为提交越界。`--list-groups` 会打印这条规则与三种 `--allow` 语法。
     **改 scope registry 要加共享组**：`commit_scopes.json` 属 `config_shared` 组，改它的提交要在
     `--allow` 里加 `group=config_shared`；只传业务组会如实报 1 条 FOREIGN（fail-closed），
     stderr 会打 `HINT: … add --allow group=config_shared` 指路。
     **三条提交形状规则**（2026-11-26 WP2 事故复盘，Lead 采纳）：
     1. **只按文件名 `git add`**，不用目录级 pathspec（`git add -- <dir>/`）。目录级 add 会把
        当次该目录下所有变更一次性挂上索引，敞口大小由目录内容决定，而不是由你要提交的内容决定。
     2. **`git add` 与 `git commit` 必须紧邻执行**，中间不跑构建 / `--check` / pytest 等长验证。
        验证要嘛放在 add 之前（对工作树），要嘛放在 commit 之后（对已提交内容）。
        实测反例：某次 19:20 `add`、19:26 `commit`，中间跑了 6 轮验证，队友在此期间看到
        3 条自有路径挂在索引里。
     3. **提交前双核对**（已有）：`check_commit_scope.py --staged` + `git status --short`
        只列出自己的路径。
     **所有人都要注意：暂存区是共享的**——你 `git add` 的东西会在别人 `commit` 时被一起带走
     （`f2cd883` 正是这样把 wp0 已 `add` 未 `commit` 的 12 个文件卷走的）。"先挂上去、等会儿
     再提交"这个动作本身就有风险，不是无害的中间态。
- **`registry.json`** 是「旧路径 → 新路径 + 分类」的唯一权威表；生成器、兼容入口、索引都从它派生。

### 3.1 `scripts/production/` 逐脚本职责

新阶段（physics_completion_v1）生产链的每个 `*.py` 一行在这里登记，由 `tests/test_repo_layout.py` 强制覆盖：
分类目录下若新增脚本而没写进本表，测试即失败。表格第一列是 `<分类>/<文件名>`，
真实路径是 `scripts/production/<分类>/<文件名>`。非 Python 的跟踪文件见本表之后。

| 脚本（`.py`） | 职责 | 主要输入 → 输出 |
| --- | --- | --- |
| `wp3/build_wp3_status_audit.py` | **WP3 状态链审计（零新增计算）**：把现有账本读成「六个 redox 量（P1v/P1a/P2 × 氧化/还原）哪些真能交付」的证据表。逐腿把「SCF → 几何（五项阈值）→ 频率 → 身份 → 成员 QC」判成 fail-closed 三态（证据缺失记 UNKNOWN，绝不写 PASS）；频率段用 ORCA 日志里的原子数核对 `n_freq == 3N`；同时把 `outputs/phase2_p1a` 的 r2SCAN-3c/无频率/无阴离子记录登记为 pilot，禁止冒充生产 P1a | `production_ensemble_structures.csv` + `production_ensemble_labels.csv` + `cost/production_cost_ledger.csv` + `outputs/phase2_p1a/**` + 腿日志 → `outputs/physics_completion/production/wp3_status_audit_v1.{json,md}` |
| `wp3/build_wp3_manifest_v1.py` | **WP3 生产 manifest（已授权）**：按 `electrolyte_ranking.wp3_production` 的契约生成 12 分子 × {M, M_plus, M_minus} 的腿清单（气相 P1v 单点 / P1a 弛豫 / SMD 还原轴），构象数用已登记策略（首轮每态 3、采样审计 4 分子扩到 6），核时用成本账本**实测中位数**、无实测项显式标 assumption；分 Tier 1/2/3 与 20% 救援预留；已存在的 SMD M/M_plus 腿标记复用而不是重算；`manifest_hash` 是**规范内容哈希**（排除自指、sort_keys、与换行无关），`--verify` 重建后比对规范哈希/腿哈希并打印字节 sha256 与 CRLF 计数；以 LF 写盘使工作树字节 = git blob 字节 | 成本账本 + `production_ensemble_labels.csv` + 冻结配置 → `outputs/physics_completion/production/wp3_manifest_v1.{json,md}` |
| `wp3/build_wp3_authorization_v1.py` | **WP3 授权记录生成器**：把 Lead 2026-11-26 裁决（额度 1177.8 core-h、Tier 1 + 救援、pilot 8 腿 +25% 继续门槛、CREST=b（不装）、b742 之后 ≤4 并发腿、气相阴离子有界表述、t13 只读回填）落成可机读记录，并登记 manifest/audit/契约模块/测试的**规范内容哈希 + 文件字节 sha256**；构建时硬校验「腿清单哈希 == 授权版本」，任何范围改动直接失败 | `wp3_manifest_v1.json` + `wp3_status_audit_v1.json` + 契约模块 → `outputs/physics_completion/production/wp3_authorization_v1.{json,md}` |
| `wp3/build_wp3_pilot_package.py` | **授权分段 pilot 包组装器（只组装不提交）**：2 分子（C01 DMC / C08 DME）× {气相 M Opt+AnFreq, SMD M− Opt+AnFreq, 气相 M+ 单点, 气相 M− 单点} = 8 腿，分两波（单点必须落在 wave A 的气相 M 极小上）；起点可追溯（气相 M 用已登记 GFN2 采样层最低盆地，SMD M− 用 GFN2 阴离子 Opt 末几何）；每腿写 `job.inp`/`geom.xyz`/`start.xyz`/`inputs.sha256`，模型核时逐腿标注来源 | `work/sampling/**` + `work/wp3_production_20261126/xtb_anion/**` → `work/wp3_production_20261126/pilot_package/**` |
| `validation/check_commit_scope.py` | **提交范围校验（t16，非阻塞、只读）**：按 `commit_scopes.json` 的白名单分组（fnmatch，按书写顺序取第一个命中）判定路径归属；`--staged` 提交前自检暂存区、`--commit <sha>` 事后审计某次提交、`--self-audit` 复算账本里登记的事故计数与外来清单；foreign 非空退出 1、用法错误退出 2、合并提交显式报 `merge_commit_no_paths`。不 add、不改索引、不装钩子 | `git diff --cached` / `git show --name-only` + `validation/commit_scopes.json` → 逐路径 allowed/foreign 报告 + 退出码 |
| `wp3/record_wp3_pilot_submission.py` | **pilot 提交事实入库器**：把 pilot 包导出到入库目录（work/=scratch，规则见 t12），并把作业号、数组、依赖关系（`afterany:4592091:4592244`，排在 b742 之后）、提交时集群占用快照、集群侧 `sha256sum -c` 结果、wave A/B 腿清单与 +25% 门槛写进提交记录 | `pilot_package/**` → `outputs/physics_completion/production/wp3_pilot_v1/{jobs/**,pilot_manifest.json,wp3_pilot_submission_v1.json}` |
| `wp3/build_wp3_pilot_qc.py` | **pilot wave A 的 QC 与成本核算（只读）**：逐腿判 fail-closed 七项（Slurm COMPLETED+ExitCode、ORCA 正常终止、`OPTIMIZATION RUN DONE`、五项几何阈值全 YES、AnFreq 完整+虚频 0、热化学 Gibbs、连通性与起点一致）；核时用 `sacct Elapsed×AllocCPUS`，与 pilot 模型锚点比 τ；不收敛腿的核时单列为「失败尝试」，不当收敛成本；产物无易变字段、`--check` 逐字节复算 | `work/wp3_production_20261126/pilot_results/**` + `sacct_elapsed.csv` → `outputs/physics_completion/production/wp3_pilot_qc_v1.{json,md}` |
| `wp3/build_wp3_anion_retry_package.py` | **SMD 阴离子腿重跑包（Lead 2026-11-28 批准的协议变更）**：只组装 `DMC/DME × SMD M−` 两条腿，`%geom MaxIter 800`、起点用 **SMD 中性几何**、4 核/腿、判据不放松（五项阈值+AnFreq+热化学+连通性）；包内 `inputs.sha256` 自包含（geom/job.inp/start），失败尝试的核时（7.2/6.9）只作历史记录、不进成本认证 | `work/wp2prod/<NAME>/M/<NAME>_M_opt.xyz` + `pilot_package` 失败证据 → `work/wp3_production_20261126/anion_retry_v1/**` |
| `wp3/build_wp3_anion_retry_qc.py` | **SMD 阴离子重跑 QC（job 4662751）**：复用 pilot QC 的同一解析/判定（不复制解析器），输出逐腿状态、**实际循环数**、梯度/MAX step、AnFreq 是否出现、虚频（以频率表负频为准——ORCA 的 `Total number of imaginary perturbations` 不是振动虚频）、CP-SCF 响应失败单列；成本按实测记录、失败尝试不认证模型 | `work/.../anion_retry_results/**` + sacct → `outputs/physics_completion/production/wp3_anion_retry_qc_v1.{json,md}` |
| `wp3/build_wp3_anion_diag_a_package.py` | **A 档诊断包（Lead 2026-11-29 批准）**：两条 SMD M− 腿各做一次**同几何 AnFreq 重启**（`VeryTightSCF` + `Moread` 复用保存的 gbw，不重做 Opt）；登记 `scf_tolerance_tightened: TightSCF->VeryTightSCF` 与触发原因；DMC 用于确认 CP-SCF 能否出频率，DME 用于判别 −41 cm⁻¹ 是数值噪声还是真鞍点（漂移>5 cm⁻¹ 或消失=数值；稳定 −41±2=真鞍点）；gbw 不复制进本地包（体积），提交脚本在集群侧从重跑目录拷贝 | `work/.../anion_retry_results/*/job.xyz` + `anion_retry_v1/jobs/*/job.gbw` → `work/wp3_production_20261126/anion_diag_a_v1/**` |
| `wp3/build_wp3_anion_diag_a_qc.py` | **A 档诊断 QC（4666761）**：几何五项取自重跑腿、频率/热化学取自同几何 VeryTightSCF 重启，合并后走同一 fail-closed 门；实测 TightSCF→VeryTightSCF 能量差（登记用）；DME 虚频判据：漂移 >5 cm⁻¹=数值、稳定 −41±2=真鞍点 | `anion_retry_results/**` + `anion_diag_a_results/**` → `outputs/physics_completion/production/wp3_anion_diag_a_qc_v1.{json,md}` |
| `wp3/build_wp3_anion_saddle_c_package.py` | **C 档鞍点逃逸包（Lead 2026-11-29 预批，最多 2 次）**：解析 diag A 的 mode 6 向量，沿其位移（最大单原子 0.20 Å，sign=+1/-1）后 `Opt+AnFreq`；每次重新过五项+0 虚频；第 2 次仍不行报 `SADDLE_PERSISTS` 并停 | `anion_diag_a_results/**` → `work/wp3_production_20261126/anion_saddle_c_v1/**` |
| `wp3/build_wp3_anion_saddle_c_qc.py` | **C 档 attempt 1 QC（4667848）**：判鞍点是否被模式位移消除；给出总圈数、五项、虚频数/最低频率、与鞍点源结构的 max/mean 位移与 ΔE；仍有虚频 ⇒ `SADDLE_PERSISTS`（按 Lead 指示 attempt 2 不提交） | `anion_saddle_c_results/**` + 重跑几何 → `outputs/physics_completion/production/wp3_anion_saddle_c_qc_v1.{json,md}` |
| `wp3/build_wp3_tier1_leg_status.py` | **Tier 1 八腿最终可用性清单（Lead 2026-11-30 裁决）**：从 pilot manifest + 四份 QC 产物汇总 USABLE_MARKED / UNUSABLE / NOT_RUN；DME SMD M− 记为 `SADDLE_PERSISTS`（无稳定极小点、不再重试）并写入决策统计排除与成本模型单列标记；wave B 未提交的 4 条记为 NOT_RUN（不得当可用） | 上述 QC 产物 → `outputs/physics_completion/production/wp3_tier1_leg_status_v1.{json,md}` |
| `wp3/build_wp3_wave_b_package.py` | **wave B 4 条气相单点包（Lead 2026-11-30 授权）**：起点取 wave A 已 HURRAY 的气相 M 末几何，只做 SP（不 Opt/Freq），2 核/条、array 1-4；DME 的 M− 照跑（气相与 SMD 不同势能面），异常只报不救 | `work/.../pilot_results/*_gas_M_opt_freq/job.xyz` → `work/wp3_production_20261126/wave_b_v1/**` |
| `wp3/build_wp3_wave_b_qc.py` | **wave B 4 条气相单点 QC（4704463）**：ORCA 正常终止 + SCF 圈数 + 电荷/多重度 + <S**2>；由气相 M 能量给垂直 IP/EA（EA<0 标 `unbound_anion`）；SP 腿无几何/频率判据 | `work/.../wave_b_results/*/job.out` + `pilot_results/*_gas_M_opt_freq/job.out` → `outputs/physics_completion/production/wp3_wave_b_qc_v1.{json,md}` |
| `jobs/run_wp2_queue.py` | 12 主集分子 × 5 腿 = **60 条腿**（{`M`,`M_tzvpd`,`M_plus`,`LiM_plus`,`LiM_2plus`}）的幂等队列器：统一调度、并发上限（3 worker × 4 核）、断点续跑、逐次开跑与周期复查 `smpd`；覆盖范围与 `physics_completion_set.csv` 的 `in_main=true` 集合由 `tests/test_wp2_queue_scope.py` 钉死 | 队列登记表 → `work/wp2prod/**` 现场 + `_queue_<NAME>_<STATE>.out` |
| `jobs/prepare_hpc_main_remaining.py` | 把队列 `missing` 的腿打成**超算任务包**（`tasks/<name>/<state>/` + `job.inp` + `geom.xyz` + `inputs.sha256`，17+18 分批 + `manifest.json` 记源文件 sha256）；只准备，不上传、不提交、不跑 ORCA | 队列 `inventory()` → `work/hpc_main_remaining_17_18/` |
| `jobs/submit_hpc_batch.py` | 受控提交已冻结的 HPC 包：提交前核验包清单、任务身份、输入哈希、并发上限与 Slurm 现有占用；提供只读预检，实际提交必须显式启用，防止观察超时造成重复投递 | 冻结任务包 + Slurm 现场 → 单次 `sbatch` 作业号与提交记录 |
| `ingest/import_hpc_numfreq.py` | 超算 NumFreq 结果的**只读校验 + 非覆盖导入**：拒收混用梯度（`Restart` 复用位移几何且最大位移 > 2e-6 Å）、源 Opt 未收敛 / 源已有频率、几何身份不符、热化学不完整；虚频结果写 `status=failed` / `qc_flag=imaginary_modes`（**退出码仍为 0，判定要读 status**）；逐文件登记 sha256 且不覆盖内容不同者 | `work/hpc_results/<job>/…` + `work/wp2prod/<name>/<state>/` → `<NAME>_<STATE>.{json,log,_opt.xyz}` + `hpc_import/provenance.json` |
| `ingest/import_hpc_opt_numfreq.py` | **自包含 HPC Opt+NumFreq 腿**的只读校验 + 非覆盖导入：默认只收冻结输入；仅 `--start-level continued_from_unconverged_opt_frame` 可额外带唯一且精确的 `%geom MaxIter 200 end`，其他值、重复行、其他来源或额外 directive 全部 fail-closed，原始输入仍参与 sha256 与逐行回显。另校验正常终止 + 优化收敛、无频率重启、起点/终点几何、3N 有限频率、完整热化学与收敛几何电子能；虚频记 `status=failed`，任务包哈希/manifest 不符即拒收 | 包内 `tasks/<NAME>/<STATE>/run/{job.log,job.xyz,job.inp,geom.xyz}` → `work/wp2prod/<name>/<state>/<NAME>_<STATE>.{json,log,opt.xyz,inp}` + `hpc_import/provenance.json` |
| `jobs/reopt_saddle.py` | 收敛到**鞍点**（虚频）的生产腿的**可复现逃逸**：解析该腿日志 NORMAL MODES 的虚频位移向量 → 把收敛几何沿它位移（最大单原子位移 = `--amplitude`，默认 0.20 Å）→ 写出扰动起点 + JSON（模式号/频率/符号/幅度/源日志与 opt.xyz 的 sha256/最大位移原子/方案 §6.3 原文）；**先校验该模式确为虚频**，否则拒收；`--leg-dir` 可指向 `work/wp2prod/_saddle_attempt1/` 冻结现场以复现历史输入；`--run` 才起本机 ORCA（超算路线：扰动几何打包 → `import_hpc_opt_numfreq.py` 导入） | 腿 `work/wp2prod/<NAME>/<STATE>/{<NAME>_<STATE>.log,_opt.xyz}` → `work/wp2prod/_reopt/<NAME>_<STATE>_perturbed_s<±>_a<amp>.{xyz,json}` |
| `ingest/fold_anfreq_into_ledger.py` | **协议 v1.3 折入器**：把全 cohort 的 `AnFreq`（解析 Hessian）结果写回生产账本。每条腿取**自己冻结收敛几何**上的 AnFreq 日志（无 Opt，几何不得移动），复用生产同一个 `run_wp2_production` 解析器读热化学，重算虚频并改写 `level`（只写实际关键字）、`frequency_hessian`、`protocol_version`；**仍带虚频的腿写 `status=failed`**，绝不冒充可验收；旧 NumFreq 行连同日志存 `superseded_numfreq/`（v1.2 ④：两种 Hessian 算法不得静默混用）；**幂等**——目标态标志检查（`protocol_version==1.3` 且 `frequency_hessian==analytical_hessian` 时直接跳过整轮折入）+ **快照 first-copy-wins**（`superseded_numfreq/*.json`/`*.log`、`pre_rescue.json` 三处均只写一次，永不覆盖首份快照），防止二次运行或重导 NumFreq 行后二次折入静默销毁敏感性证据；默认预览、`--apply` 才写；另有 `--rescue-leg` 模式接管「救援收敛几何上的 AnFreq 频率单点」（非 Opt+freq、非 continuation 的第三形态，如 TMP/LiM_plus c04，stage 进 `anfreq_rescue/`、旧 failed 行存 `pre_rescue.json`，同样 first-copy-wins）；回归测试 `tests/test_fold_anfreq_into_ledger.py`（4 条：折两遍快照不变、重导 NumFreq 后二次折入快照仍为原件、救援两遍 pre_rescue 不变、同 rescue 日志幂等跳过） | `work/hpc_anfreq_cohort_20261016/{local_runs,hpc_runs}/<MOL>_<STATE>/job.log` → `work/wp2prod/<NAME>/<STATE>/<NAME>_<STATE>.json` + `superseded_numfreq/` + `anfreq_rescue/` |
| `ensembles/build_production_ensemble_manifest.py` | **生产级 48 态系综候选清单 + HPC 分块包生成器**（方案 §6.1/§6.2）：primary（含中性 M 槽→M_tzvpd 映射）+ 池合并 → 6 kcal/mol 窗口 → 连接/Li 齿数/重原子 RMSD(0.35Å) 去重 → 每态≤3 含 primary；新结构一律冻结 v1.3 语法（Opt VeryTightOpt AnFreq def2-TZVPD）；`--build-packages work --chunk 18` 产出≤18 元素分块包；round2（3→6 审计）候选只登记不开包；扭转级去重推迟到 DFT 后 | 冻结池 + `work/wp2prod/**` → `outputs/physics_completion/ensembles/production_ensemble_{candidates.csv,manifest.json}` + `work/hpc_production_ensemble_r1_*/` |
| `ingest/import_ensemble_structures.py` | **系综结构专用导入器（primary 账本防火墙）**：只读 `work/wp2prod`，唯一写入 `production_ensemble_structures.csv`；逐结构九查（sha256/AnFreq 关键字/正常终止/VeryTight 五阈值/charge-mult/3N 频率+零虚频/G 恒等式/连接不变/Li 齿数与片段）+ Hessian 帧不变量几何联动；四态语义（pending/technical_complete_qc_failed+failure_class/computed/superseded）；`--fetch` 取回（含远端字节 sha）、`--build-reopt`（仅 strict_reopt_required，含 package manifest）、`--build-continuation`（max-cycles 独立续算，轨迹最低能帧+MaxIter 200）；`--build-r2-followup`（round-2 审计腿跟随：严格重优化 / 续算 `%geom MaxIter 200` / 技术重试，成员保留 `round2_audit_extra`，包名递增 `r2_reopt<N>`）、`--build-li-round2-legs`（第二轮 Li 新盆地 → 生产腿，只打包实测新盆地并逐字节核验起点） | `work/hpc_production_ensemble_r1_*/tasks/**` → `outputs/physics_completion/ensembles/production_ensemble_structures.csv` |
| `jobs/ensemble_hpc_io.py` | 经受策略保护的 WHU HPC 命令桥核验终态 Slurm 作业，逐文件远端/本地 SHA256 对账后保存不可变快照、收据与来源指针；不在本机运行 ORCA/xtB，也不把技术完成当 QC 通过 | 远端数组任务 `run` / `attempts` → `work/hpc_production_ensemble_r1_*/tasks/**/snapshots/**` |
| `ensembles/build_production_ensemble_aggregator.py` | **生产级 48 态系综聚合器**：只读 QC 结构账本；每 molecule×slot 只收 computed 成员、primary 恒在（N=1 记 pool_limited）；DFT 后去重（连接/Li 齿数/RMSD 0.35Å/扭转）；log-sum-exp 数值稳定实现 G_ensemble 公式（298.15K、gᵢ=1、温度一致、权重和=1）；输出权重表/去重表/48 行标签/索引（含输入哈希与 stale 检测） | `production_ensemble_structures.csv` → `production_ensemble_{weights,dedup,labels}.csv` + `production_ensemble_index.json` |
| `ensembles/build_sampling_audit_3to6.py` | **3→6 采样审计计划**（§6.1/v1.4 §5.2）：四审计分子×四主态逐态统计池内 6 kcal/mol 窗口的独立极小真实数，判定 `executable` / `executable_partial` / `sampling_limited`；不足 6 只登记真实上限不凑数；Li 态标记需第二轮 motif 搜索；产出 CSV+MD+索引，`--check` 只读 | 冻结池 + 结构账本 → `sampling/sampling_audit_3to6.csv` + `.md` + `sampling_audit_index.json` |
| `ensembles/build_tolerance_preregistration.py` | 采样容差预注册稿：三条候选依据 + 所需证据，不选数值（由用户裁决）；当前差异仅作参考 | `sampling/tolerance_preregistration_draft.md` |
| `ensembles/build_sampling_ceiling_classification.py` | ceiling 缺口四分类（容差未冻结，只描述差异；跨账本矛盾 WARNING） | `sampling/sampling_ceiling_classification.{csv,md}` |
| `ensembles/build_sampling_3to6_diff.py` | **3→6 采样差异报告**（§6.1 / v1.4.2 第 4 条；按用户 2026-10-19 决定**只报差异、不判采样收敛**）：预注册四审计分子×四主态的比较量与口径（`G_ensemble`、氧化轴 `G(M_plus)−G(M)`、Li 条件轴 `G(LiM_2plus)−G(LiM_plus)`、审计集 Top-k 与 selection regret，主 k=2、辅助 k=1/3——审计集只有 4 个分子），round-1 侧从生产系综标签填，ceiling 侧在无生产 DFT 腿时**留空并写原因（绝不补零）**；GFN2 1.00 kcal/mol 只作筛选阈值；产出 CSV×3 + MD + 索引，`--check` 只读 | `ensembles/production_ensemble_labels.csv` + `sampling/sampling_audit_3to6.csv` + `ensembles/production_ensemble_manifest.json` → `sampling/sampling_3to6_diff{,_axes,_selection}.csv` + `.md` + `sampling_3to6_diff_index.json` |
| `jobs/run_wp2_production.py` | 生产级 Opt+NumFreq 驱动（`M` / `M_plus` / `LiM_plus` / `LiM_2plus`） | 起始几何 → ORCA 输入/日志/几何（`work/wp2prod/`） |
| `jobs/run_wp2_extra.py` | 与带电腿**基组一致**的中性腿 `M_tzvpd`（def2-TZVPD）驱动 | 中性几何 → ORCA 现场（`work/wp2prod/`） |
| `jobs/run_batch.py` | 12 主集分子 × 4 主态的 xTB/ORCA 批量驱动与公共工具（几何、ORCA/xTB 路径、片段分析）；`ORCA_CORES` 定义处 | 分子/态清单 → `work/pilot12/**` |
| `jobs/run_method_audit.py` | WP1 的 128 单点 / 32 弛豫腿本机方法审计驱动 | 审计清单 → `work/audit/**` |
| `jobs/run_pair_recheck.py` | 靶向复核执行器：在已登记的生产 Opt 几何上跑 S3/S4 单点（不重优化、不算频率），串行、每作业 2 核 | 计划表 `job_plan.csv` → 仓库外 `work/recheck/<record_id>/` 现场 |
| `jobs/run_to_closure.py` | 队列收尾：把已 computed 的腿折进 production_ledger / 四分子闭环表 / 标签 / week37–44 镜像，未齐的腿留空并显式列出；**折入前先跑关键 pair 第二泛函靶向复核**（重建计划 → 在已登记的生产 Opt 几何上补跑 S3/S4 单点 → 折进 `recheck_results.csv`），腿一落地 ready 行就变多、不补跑则收口链 ABORT；`--check`/`--dry-run`/`--commit`/`--require-complete`/`--skip-recheck` | `work/wp2prod/**` + `work/recheck/**` + 生成器 → 交付层 CSV |
| `jobs/supervisor_policy.py` | 监守收敛判据（纯函数，有单测）：`--computed-count` 按队列 `inventory()` 口径数已 computed 的腿，`--decide` 判断继续 / 完成 / 停摆或轮数上限而停 | 队列快照 → `done`/`continue`/`stop_stalled`/`stop_round_cap` |
| `ingest/emit_wp2.py` | 把 `work/wp2prod/**` 已跑完的状态**折进生成器**：确定性重打 `WP2_PRODUCTION_LEDGER` 等补丁块 | 生产现场 + 生成器基线 → `scripts/build_physics_completion_batch.py` |
| `validation/wp2_progress.py` | 只读 12×5 现场 payload 与固化 production ledger，分离 runtime computed、四主态严格科学验收与固化交付；生成聚合 sha256 与 stale 判定 | `work/wp2prod/**` + production ledger → 内存快照（供 compliance 使用） |
| `validation/orca_derivative_policy.py` | 机器强制的 ORCA 导数策略（纯函数，有单测）：禁止 `NumGrad`（数值一阶导），保留冻结协议里的 `NumFreq`（在支持的 DFT 方法上由解析梯度构造数值 Hessian）；`AnFreq` 属独立的二阶导/协议变更，需显式记录兼容性研究；另校验优化收敛层级（normal/tight/verytight）与 verytight 阈值 | ORCA 输入文本 → 通过/拒收结论（fail-closed） |
| `ingest/emit_wp1.py` | 把 WP1 方法审计矩阵折进生成器（读带 SECTION 标记的 `wp1_audit_src.txt`） | `wp1_audit_src.txt` + 生成器基线 → 生成器补丁块 |
| `ingest/emit_pair_recheck.py` | 靶向复核**手工折步**：把 `work/recheck/` 的原始单点折成 `recheck_results.csv`（逐行带几何 sha256）；输入在仓库外，故不进收口链 | `work/recheck/**` → `outputs/physics_completion/pair_evidence/targeted_recheck/recheck_results.csv` |
| `validation/check_wp2_anchors.py` | 复核 `emit_wp2.py` 的补丁锚点在当前生成器基线里唯一存在 | 生成器基线 → 锚点自检结论 |
| `jobs/make_commit_msg.py` | 按当前已落地子集生成提交信息 | 交付层状态 → `work/_wp2_commit_msg.txt` |
| `analysis/build_compute_provenance.py` | 逐作业复现证据清单 + 从各自 `.log` 推导 `failure_reason`（派生层） | `work/wp2prod/**` + 生产 ledger → `outputs/physics_completion/provenance/**` |
| `analysis/build_wp2_closure.py` | 四分子四态闭环 + 翻转持续性 + 逐作业复现证据（派生层） | 生产 ledger → `outputs/physics_completion/closure/**` |
| `analysis/build_plan_compliance.py` | 方案 4-14 节逐条合规台账：状态与数字全部从产物现算（四分子闭环 / 方法审计 / 翻转持续性 / 锚点审计 / AL 预算），源码里不写死；作为「都做完没有」的机器可查答案 | 交付层 CSV → `outputs/physics_completion/compliance/**` |
| `validation/build_state_identity_qc.py` | 方案 6.3 态身份 QC：读被 gitignore 的 `work/wp2prod/**` 里原始 ORCA 日志的**最后一段**布居块，现算 fragment charge/spin（Mulliken + Loewdin 双分区，两个分区不一致就记 ambiguous）与 Li 的 Mayer bonded valence；Li-给体**键级**与 Li-给体**接触距离（Angstrom）**分列登记（弱接触低于 ORCA 打印阈值时留空、不补零），按结果前冻结阈值分成 intact / Li_centered / mixed / ambiguous / fragmented / no_li 六张分表；frontier 定位显式登记为 not_computed（派生层） | 原始日志 + production_ledger → `outputs/physics_completion/state_identity/**` |
| `analysis/build_anchor_condition_audit.py` | 方案 8(a)/8(c) 锚点条件元数据并表 + 检索协议执行状态：把四组既有锚点源里本就有的条件列（溶剂 / 盐与浓度 / 温度 / 扫描速率 / 误差来源 / 原始标度与数值 / 页码表号 / primary 源状态）并到一张 87 行表，缺的字段留空并写明原因、绝不补 0；同时断言检索协议已登记**且已执行**（executed=true + 执行记录在盘上），本轮新命中可纳入 0 条、按 §6 停止规则保留 external-validity limitation，tier_1 保持 0（派生层） | data/anchors/** + data/references/anchor_retrieval_{protocol,execution}.md → `outputs/physics_completion/anchor/**` |
| `ensembles/build_wp2_sampling.py` | 气相 GFN2 构象筛选层（派生层） | 生产 ledger → `outputs/physics_completion/sampling/**` |
| `analysis/build_wp2_cost_scenarios.py` | 方案 11：按类中位 / p90 与剩余成本低-中-高情景（派生层） | 生产 ledger → `outputs/physics_completion/cost/**` |
| `analysis/build_pair_recheck_plan.py` | 方案 5.3 / 11：关键 pair 第二泛函靶向复核的**结果前预注册** + 复核跑完后只读 `recheck_results.csv`、现算逐 (pair, 设定) 的 delta | 规则/对象/设定/几何来源 → `targeted_recheck/` 计划与验收层 |
| `analysis/build_descriptor_analysis.py` | 方案 §7.3 描述符层（派生层，零新增计算）：donor type / chelation / flexibility / functionalization / 廉价 ESP 报**全部**检验（含不显著），Holm 与 BH 并列，TPSA 仅探索性；n=12 不拟合多参数模型 | 冻结产物 → `outputs/physics_completion/pair_evidence/descriptor_analysis.{csv,md}` |
| `ensembles/build_li_motif_sampling_plan.py` | 方案 6.1 / 执行第 3 步：四分子 Li 配位 motif 采样的结果前预注册（派生层，零新增计算） | 结构登记 → `outputs/physics_completion/li_motif_sampling/**` |
| `ensembles/build_li_motif_plan_round2.py` | **第二轮 Li motif 搜索预注册**（v1.4.2 项 5）：第一轮已对单一父几何穷举全部配位规则，8 个审计 Li 态仍只 1–2 个独立极小；第二轮空间＝同一冻结规则 × **冻结自由态构象池的其他中性盆地做替代父几何**（EMC 2/DEC 4/DME 6/TMP 3 盆地，sha256 磁盘核验）；登记 round-1 kept + 已核验父数＝诚实上界（去重可能合并，真实数只能执行后测）；零新增计算，执行为显式独立步骤 | 冻结池 + 第一轮 screen → `li_motif_sampling/li_motif_plan_round2.{csv,_index.json}` |
| `validation/build_frontier_identity_evidence.py` | **身份证据链装配（v3.1 第 2 项）**：每成员验证同一次执行的input/log/geometry/molden 四文件存在且记原始哈希；方法(wB97X-D4/def2-TZVPD)/SCF(TightSCF)/正常终止/电荷多重度与登记一致；自旋通道与声明波函数一致 → identity_qc_status=pending→verified；缺本地文件记 awaiting（不等于需重算） | `frontier/frontier_identity_evidence.csv` + `_index.json` |
| `validation/provenance_hash.py` | **来源哈希契约（2026-10-22 修复）**：文本产物按 CRLF→LF 归一化后取 sha256（git/平台稳定），二进制或未知后缀按原始字节；由 `sha256_artifact` 按后缀分派，**不允许调用方自选口径**。实测缺陷：726 个文本产物中 34 个带 CRLF，同一逻辑内容有两种哈希 | 库模块；契约串 `CONTRACT` 写进重冻记录 |
| `analysis/build_ensemble_cost_by_family.py` | **按族成本账（v3.1 第 5 项）**：区分**基础主态成本**（60 条主腿）与**完整系综标签获取成本**（额外/恢复/扭转腿）；按**唯一作业身份**（包+作业号+数组号）记账，同一次运行绝不计两次（run/ 与 snapshots/ 只取后者）；失败/取消腿保留实测 elapsed（取消=0 但绝不删除）；无终止时间戳记 in_flight_cost_unknown不计入总额；整族无时间戳（电子身份单点）如实登记为 missing 缺口，不估算 | `cost/ensemble_cost_by_family.csv` + `_index.json` |
| `release/refreeze_manifest.py` | **冻结清单可复现重冻 + 漂移分类**：`eol_recalibration`（同内容换口径）与 `content_change`（真实内容变化）分开记录；`--drop` 移除自引用产物（审计器输出不能冻在自己验证的清单里，无不动点）；`--check` 只读，任何漂移即失败 | `outputs/week26/provenance_refreeze_record.json` |
| `ensembles/build_torsion_probe_package.py` | **片段扭转与分批修复**：核实中心单键，只旋转其一侧共价片段；全原子拓扑保持等价映射 + proper Kabsch 拒绝刚体/对称等价。每批独立清单、任务分区无重复无缺失；修复包只纳入获批原候选，双键拒绝不替补。旧 11 起点不计独立新构象证据 | [修复记录](hpc_batch2_repair_20261022.md)；新 Job 3748336；`tests/test_build_torsion_probe_package.py` |
| `validation/build_torsion_registry.py` | **扭转自由度登记表（v3.1 第 4 项预检）**：从生产几何按共价半径邻接推导键/二面角；可旋转判据＝B-C 键不在 ≤7 元环内（环变形须另行登记，不等同扭转）；每条登记带源几何哈希。实测：AN 3 / DMC 10 / DMC_Li 12 / **DOL 0（五元环全刚性）** / EC 2 | `recovery/torsion_freedom_registry.csv` + `_index.json` |
| `validation/build_probe_routes.py` | **五态实测路由（v3.1 第 4 项的派生输出）**：probe_route 的六输入全部从数据推导（primary 登记行不算在途）；当前五态全部 preflight_required（池内无未用构象、无新独立 motif、无扭转自由度登记表）——下一步是候选/身份/对称去重/起点哈希预检，不是直接提交计算 | `recovery/probe_routes.csv` + `_index.json` |
| `validation/probe_route.py` | **五态逐态路由（v3.1 第 4 项，草案 B）**：在途→等待；身份未验→先验身份；预检三要素 None→preflight_required；优先级 unused_starts > new_li_motifs > eligible_torsions > independent_reproductions；全零→limited_no_registered_executable_probe（零=本次预检范围内无可执行候选，**不表示物理上不存在其他极小**） | 库模块（draft_* 仍须登记候选预算授权） |
| `analysis/wp5_formal_models.py` | **WP5 正式预测器（计划 v3.1 第 5 项）**：ridge_std（闭式解、仅可见行标准化）、krr_rbf（RBF 核岭回归）、gpr_rbf（GP 后验均值）三个**真实可执行**模型；超参冻结（gamma=1/7、lambda=1e-3、noise=1e-2，无逐回放调参）；纯函数——只见 (features, visible, labels)，无偷看；model_contract() 记录实际执行的模型/特征/可见集。替代旧的 kNN 邻近均值口径（邻近均值不再冒充模型契约） | 库模块；契约记入回放产物 |
| `validation/frontier_spin_qc.py` | **同自旋同轨道的正式 FMO 解析（计划 v3.1 草案 A）**：`formal_frontiers(log, symbols, wavefunction)` 按声明的波函数（R→单通道，U→alpha+beta）逐自旋通道输出 operator/spin/orbital_index + Li/给体 Löwdin 权重；原子组成/顺序与成员几何交叉核对；非物理逐原子权重拒绝（列和校验之上）；重复 FMO 块、缺通道、RO 未契约一律 raise | `frontier/frontier_spin_records.csv`（244 条自旋记录） |
| `validation/frontier_fmopop.py` | **ORCA `! FMOPop` 输出解析器**（Mulliken+Löwdin 双口径前沿布居）：解析每 operator 块（UHF 有 OP=0/1 两块）的原子行（`0-C 0.207071 0.189913 ...` 四列＝HOMO/LUMO 的 Mulliken/Loewdin），强制校验每列布居和≈1、块必须以闭合线结束、缺 operator 即 raise（fail-closed，绝不产出部分权重表）。`frontier_populations()` 输出 Li/给体的四列正式布居 | 库模块；产物列在 frontier_localization.csv |
| `validation/frontier_lowdin.py` | **Löwdin 轨道原子权重**（按计划算法）：从 AO 重叠矩阵做对称正交化，population=|S^(1/2)c|^2 后按原子求和；强制校验 AO 维度一致性/原子映射/有限性/Hermitian/正定谱/MO 归一化/布居和为 1，任何违反直接 raise（不静默回退到 |c|² 捷径） | 库模块 |
| `ensembles/build_bgroup_pilot_preregistration.py` | **B组试点预注册（未启动）**：AN/DMC 的 M_plus生产级覆盖诊断——方法结论由冻结池数据**自动推导**（两态池内构象已全部上过生产级 → 直接 DFT 多起点无候选 → 应改走相关扭转扫描，须另行登记）；停止条件冻结（每态≤2腿、双塌缩→production_single_basin生产级单盆地证据、不自动扩态）；预算 ~48 core-hours | `recovery/bgroup_pilot_preregistration.md` + `_index.json` |
| `analysis/build_recovery_budget_accounting.py` | **恢复包预算核算与终局报告**：按包实测 core-hours（从验证快照的 started/normal_termination 时间戳推、4 核/腿）、主账本合计、9 个 limited 态的终局原因分组（历史保留）、下一轮授权须知（预算余量、漂移态不可再算、预算尽态需另立版本） | `recovery/recovery_budget_accounting.md` + `_index.json` |
| `validation/strict_readiness.py` + `validation/strict_readiness_wiring.py` | **严格总闸门（逐项证据检查）**：`strict_readiness(labels, expected_keys, checks)` 按计划实现——不只数 48 个标签，而是检查六项必需要求（覆盖复核有效/电子身份全成员完整/采样审计完成/WP3 证据完整/WP5 全池评估/成本溯源完整）＋WP6 与扩样"触发后才检查"的条件；返回 `{complete, blocked_by}`，把缺口逐项列出而非一个布尔。wiring 层从磁盘产物**机械推导**每个布尔（缺失/不可解析/不完整一律 False，fail-closed），不接收任何手设标志 | 不写文件（库模块；wiring 打印 JSON） |
| `ensembles/run_second_search_emc.py` | **已执行的第二轮换方法搜索（仅 EMC\|M_plus）**：GFN2-xTB + ALPB(乙腈)、256 个 ETKDGv3 起点（首轮 64）、seed 20261022，`--opt tight`。预注册四要素写在模块文档里（方法改动轴、成本上限、停止规则、不回填旧池）。**结论：真新盆地 0**（两条与已有极小 RMSD 0.0102 / 0.1181）→ `search_method_exhausted`；且该态真实限制是 `species_drift_unrecoverable`（键图改变），换方法本就无效 | `recovery/strict_recovery_v2_emc_pool.csv` + `_index.json` |
| `ensembles/build_strict_recovery_report.py` | **恢复批次结果报告（只报告不改判）**：逐态列出系综状态、覆盖复核 verdict、搜索结论、注册起点数、每条恢复腿的**已用/允许尝试次数**与终局状态；另列「本轮无法恢复的态」与「尝试预算已用尽的腿（保留原因，不再自动重试）」。明确不把失败改写成通过、不清空 n_limited、不放宽阈值 | `recovery/strict_recovery_v1_report.md` + `_index.json` |
| `ensembles/build_second_search_preregistration.py` | 第二轮搜索方法预注册稿：本批恢复不了的 6 态 + 候选方法变更 + 预注册四要素（不选方法） | `recovery/second_search_preregistration_draft.md` |
| `ensembles/build_strict_recovery_manifest.py` | strict_recovery_v1 恢复批次登记：14 态、≤2 起点/态、28 腿上限、实测成本依据、停止条件；盆地双拼写规范化 | `recovery/strict_recovery_v1_manifest.{csv,md}` |
| `ensembles/recovery_roles.py` | **恢复角色/来源类型单一真源（2026-12 WP2-STRICT-48）**：`FIRST_CLASS_EXTRA_ROLES`（round1_extra / recovery_v1_start / recovery_v2_start）、`CEILING_ONLY_EXTRA_ROLES`、`START_SOURCE_KINDS`（枚举自**实际账本**，含 `production_leg:*` 前缀族与 `strict48_v2_start`）、`RECOVERY_PACKAGE_NAME_PATTERNS`＋`is_recovery_package_name`。四个消费者（聚合器 `load_candidates`/`latest_attempt_per_member`、覆盖复核 `_probe_starts`/角色过滤、导入器 role 集合）全部改为引用此模块并 **fail-closed**。历史事故：`recovery_v1_start` 曾从某份私有副本缺失，导致整条验收链静默卡死 | 库模块；`tests/test_recovery_role_registry.py` 守卫 |
| `ensembles/build_strict48_baseline.py` | **STRICT-48 基线快照（只读）**：记录 git HEAD、48 态计数（45 accepted / 2 limited / 1 provisional）、三目标态、DOL 守卫态、冻结协议/账本/代码 sha256，以及**基线即存在的 8 类既有测试失败**（不许静默） | `recovery/strict48_v2/baseline_snapshot.json` |
| `ensembles/analyze_strict48_p4_endpoints.py` | **P4 候选端点分析（决策依据）**：用仓库自己的冻结原语 `build_li_motifs.kabsch_rmsd`（**重原子、纯旋转、无反射**）比较各 `xtbopt.xyz` 与生产 primary。结论：6 候选/3 态全部塌回已知极小值（0.052–0.257 Å）⇒ `multi_basin_coverage` 不可用。**方法学教训**：全原子（含氢）口径会得到 0.38/0.63 的假"新盆地" | `recovery/strict48_v2/p4_endpoint_analysis.json` |
| `ensembles/simulate_strict48_wiring.py` | **端到端接线仿真（暂存账本、不写真实数据）**：注入 `computed` 复现成员 + resolved 复核，验证 `limited → accepted` 会真的发生，并测出反作弊边界（`kept_pool_evidence` 必须指向**复现成员**而非 primary） | `recovery/strict48_v2/wiring_simulation.json` |
| `ensembles/build_strict48_acceptance.py` | **48/48 验收门（15 项）**：行数/acceptance 分布/Gibbs 可算/298.15 K/权重和=1/协议单一/三目标态 resolved/DOL 守卫/历史失败保留。**未达即 exit 1**，且必须写出实际数值（45/46/47），是门不是格式化器 | `recovery/strict48_v2/strict48_acceptance_report.md` + `_gates.json` |
| `ensembles/finalize_strict48.py` | **收尾编排（默认 dry-run）**：唯一自洽顺序 `aggregator(pass1) → coverage_reviews → aggregator(pass2) → acceptance_gate`；单趟会让复核晚一个周期（即"算完数字不动"的形态）。需显式 `--apply` 才写账本 | 依次调用上述四个脚本 |
| `ensembles/build_strict48_v2_ec_reopt.py` | **EC reopt 包生成器**：依据 `member_next_action` 的 `reopt_from_own_converged_geometry`，起点取该腿**自己的收敛几何**（快照 `job.xyz`），不是原始扰动起点；产出 schema-2 包（HOLD / submitted=false）| `work/hpc_strict48_v2_ec_reopt_*/` |
| `ensembles/build_strict48_v2_dmc_repro.py` | **DMC 复现包生成器**：`single_basin_verified` 所需的真实 DFT 复现腿，起点为 P4 **原始扰动几何**（禁止用塌缩后的 `xtbopt.xyz`）；强制 LF 写入（`inputs.sha256` 被 `sha256sum -c` 消费，CRLF 会让每个数组元素在完整性门即死）| `work/hpc_strict48_v2_dmc_repro_*/` |
| `ensembles/build_strict48_v2_dmc_reopt.py` | **DMC reopt 包生成器（attempt 1）**：4 条腿在 attempt 0 已收敛（HURRAY、频率/热化学完整）但差一条冻结几何判据（TolE 或 max_step）；按 `member_next_action` 的 `reopt_from_own_converged_geometry`，起点取**该腿自己的收敛几何**（`run/job.xyz`），不是原始扰动起点 | `work/hpc_strict48_v2_dmc_reopt_*/` |
| `release/migrate_layout.py` | **分类迁移工具（默认 dry-run）**：`outputs/physics_completion/<sub>` → `computations/<wp>/<sub>`（24 项全覆盖、无 UNMAPPED），`outputs/week*` → `archive/historical_weeks/`（43 项）。只做物理移动，**不改路径字面量**——那是一个单独的「路径替换 + 跑绿」批次；`--apply` 后仓库会引用失效，故必须先替换再移动 | 移动目录；`--apply` 前打印计划 |
| `release/build_catalog.py` | **计算通讯录生成器**：从 `production_ensemble_structures.csv` + `production_ensemble_labels.csv` + `provenance/job_archive_manifest.csv` 生成 `catalog/{index.csv,index.json,aliases.csv}` 与 `views/by_{molecule,state,method,status,batch}/*.md`。`calc_key = pc1_{分子}_{态}_{方法}_{批次}`，`alias` 人读短名，`raw_ref` 指 `work/` 原始计算、`ledger_ref` 指账本行。不复制大文件、不手写内容 | `catalog/**`；`tests/test_catalog.py` 守卫 |
| `validation/build_frontier_localization.py` | frontier 定域分析：解析 Molden 出 HOMO/LUMO 组成与 frontier_class（阈值先冻结）；缺文件/解析失败如实登记 | `frontier/frontier_localization.csv` |
| `validation/build_frontier_legs.py` | frontier/电子身份腿清单：73 个计入系综成员、几何按 final_geometry_sha256 精确匹配、单点+Molden 输出（分析独立成步） | `frontier/frontier_legs.csv` |
| `ensembles/run_strict_recovery_search.py` | 恢复批次独立盆地搜索（本地 GFN2 筛选，Kabsch RMSD 去重，零结果也登记） | `recovery/strict_recovery_v1_search_pool.csv` |
| `ensembles/build_coverage_reviews.py` | 覆盖复核：limited→accepted 的唯一证据通道（派生 verdict，不重写历史失败，不清空 n_limited） | `recovery/coverage_reviews.csv` |
| `analysis/build_d6_preregistration_draft.py` | D6 预注册稿（草案）：四敏感态 Top-3 威胁、预注册四要素、默认限制报告分支；index 确定性 | `ensembles/d6_ranking_sensitive_preregistration_draft.{md,_index.json}` |
| `analysis/run_wp5_AB_replay.py` | WP5 A/B 验收回放：12 分子池四策略配对种子、16/20 停止预算、实测成本台账（B 携带 free 成本） | `active_learning/blind_replay/AB_*` |
| `analysis/build_wp5_target_pool.py` | WP5 A/B 验收目标池：最终 labels 派生的 12+12 行 free 氧化 / Li 条件移位目标，带 acceptance provenance；与 legacy demo 池分开 | `active_learning/blind_replay/target_pool_AB.{csv,_index.json}` |
| `analysis/build_wpb5_paired_comparison.py` | **WPB5-D7.2 配对比较**：按 (task, baseline, executed_model, repeat, n_T) 配对 knn_v1 vs model_v2，只让采集机制不同；结论只取 n_T=4–9（非耗尽带），n_T=12 排除；序列差异用顺序/τ-b 而非集合 Jaccard（累积序列的集合恒等） | `.../paired_comparison/{paired_comparison.json,paired_axis_summary.csv}` |
| `analysis/build_wpb5_stop_budget.py` | **WPB5-D7.1 停止预算重算**：复刻冻结规则（交集 ≥16/20、两点连续、排除 n_T≥n_pool），并输出剩余候选敏感性；每次运行都与 `wp5_replay_contract.empirical_stop_budget` 交叉校验，不一致即失败 | `.../task_difficulty/{stop_budget_recompute.json,stop_budget_axes.csv}` |
| `analysis/build_wpb5_task_difficulty.py` | **WPB5-D7.3 Task B 难度诊断**：H1 标签可学习性 / H2 信噪比（只用独立方法基，不用模型残差）/ H3 家族依赖 + LOFO / H4 采集代理 / H5 池规模 + 495 初始集穷举 / H6 决策目标契约澄清（D_coord 排序 vs 恢复的 S_Li 排序） | `.../task_difficulty/task_b_difficulty.json` |
| `analysis/build_wpb5_cost_identifiability.py` | **WPB5-D7.4 成本可识别性**：按作业/成本组件身份（不是分子名）建依赖集，抵消共享前置成本；未知组件系数非零则绝不抵消；只输出 EXACT/BOUNDED/UNKNOWN，BOUNDED 仅在边界可由现有证据推出时使用 | `.../cost_identifiability/{cost_identifiability.json,cost_identifiability_cases.csv}` |
| `extension/build_p2_p3_package.py` | **WPB5-P2/P3 四态扩池包**：FEC/VC/EA/TEGDME（P2）与 SN/MA/THTO/DEE（P3），每分子 `M`/`M_plus`/`LiM_plus`/`LiM_2plus` 四态；Li 给体优先级 `s_oxo > carbonyl > ether > nitrile`；链条 RDKit ETKDGv3(0xC0FFEE)+MMFF → xTB GFN2 → TZVPD Opt → AnFreq | `work/_pkg_p2_fourstate/`、`work/_pkg_p3_fourstate/` |
| `extension/build_p2_saddle_fix.py` | **P2 鞍点修复**：从频率运行的 `job.hess` 取最负虚频模态，沿该模态移 0.30 Å 再优化+频率（VC/LiM_plus、VC/LiM_2plus、EA/M_plus 三态） | `work/_pkg_p2_saddle_fix/` |
| `analysis/build_wpb7_feature_extraction.py` | **WPB7 T1**：从已有 ORCA 日志提取 23×4 态的 E_el/G/热校正/HOMO/LUMO/Li 配位几何（无新 DFT） | `.../wpb7_20261216/electronic_features.csv` |
| `analysis/build_wpb7_coordination_decomposition.py` | **WPB7 T2**：`D_coord=ΔG_bind(+)−ΔG_bind(0)` 恒等式与 `G=E+T` 闭合；电子/热/系综分解；竖直项登记待补 | `.../wpb7_20261216/coordination_decomposition.{csv,json}` |
| `analysis/build_wpb7_decision_model.py` | **WPB7 T3**：区间排序裕量 `M_k`、最坏 regret `R_max`、查询价值 `V(q)` | `.../wpb7_20261216/decision_model.json` |
| `analysis/build_wpb7_replay_validation.py` | **WPB7 T4**：冻结回放端点检查（M_k vs O_3/endpoint） | `.../wpb7_20261216/replay_validation.json` |
| `analysis/build_wpb7_h701_lofo.py` | **WPB7 H701**：留一家族 LOFO 检验电子结构/配位描述符对 `D_coord` 的预测（预注册门槛 0.8） | `.../wpb7_20261216/h701_lofo.json` |
| `analysis/build_wpb7_h703_policy.py` | **WPB7 H703**：V(q) 决策区间策略在冻结池上的回顾性检验，对照既有基线 | `.../wpb7_20261216/h703_policy.json` |
| `analysis/build_open_research_wp_a1.py` | **OPEN RESEARCH WP-A1**：统一物理响应数据库（23 分子 × 64 列）+ 响应分类/误差传播/清单 | `.../open_research/wp_a1_20261217/` |
| `analysis/build_open_research_repo_b_handoff.py` | **OPEN RESEARCH WP-A4 第二轮**：A×B 联合表（20/23 对齐介电、7 对齐 g_eff）+ 相关性汇总 | `.../open_research/wp_a4_20261217/{ab_merged.csv,ab_handoff_summary.json}` |
| `analysis/build_open_research_orp5_orbital_vs_free.py` | **OPEN RESEARCH OR-P5（探索性）**：轨道能口径 vs Gibbs 自由能口径的配位位移（n=23；r=0.382、比值 1.37、PS 符号冲突） | `.../open_research/wp_a5_20261217/orp5_orbital_vs_free.json` |
| `analysis/build_open_research_orp6_decomposition_ratios.py` | **OPEN RESEARCH OR-P6（预注册，零新计算）**：主集 12 的 `D_coord_ensemble = D_elec + D_thermal + C_ens`（`C_ens=-D_ens`）三项量级比；闭合通过、量级判据 FAIL（仅 2/12 两项均 ≥10%）、电子单列排序不等价（ρ=0.902、Top-6 换入 TMP/换出 SL） | `.../open_research/wp_a2_20261217/orp6_decomposition_ratios.{csv,json}` |
| `analysis/build_open_research_2_0_wp1_resource_audit.py` | **OPEN RESEARCH 2.0 WP1（零新计算）**：跨仓库身份注册表（32,612 InChIKey）+ 电子结构覆盖 + 14 协议兼容性 + A12/A23 对 W21-246/CORE239/ThermoML-2013 代表性（7/23、19/23、KS、Tanimoto） | `.../open_research_2_0/wp1_20261217/` |
| `analysis/build_open_research_2_0_wp2a_electronic_levels.py` | **OPEN RESEARCH 2.0 WP2A（零新计算，预注册）**：GFN2 vs B3LYP vs ORCA r2SCAN-3c 层级对照（239）；从原始 `job.out` 重解析 ORCA HOMO/LUMO/gap；垂直 IP/EA（27）；态合法性跨层（22，FAIL）；几何/方法效应（239） | `.../open_research_2_0/wp2a_20261217/` |
| `analysis/build_open_research_2_0_wp2b_ranking_boundary.py` | **OPEN RESEARCH 2.0 WP2B（零新计算，预注册）**：排序边界；CORE239 的能隙分箱翻转率（H2B-1 PASS 5/5）；B704 构象 single vs Boltzmann（偶极 PASS/极化率稳健）；分子级 bootstrap B=2000 | `.../open_research_2_0/wp2b_20261217/` |
| `analysis/build_open_research_2_0_wp2c_reduction_axis.py` | **OPEN RESEARCH 2.0 WP2C（零新计算，预注册）**：还原轴合法性审计；GFN2 四介质 legal 52/154/154/161、EA 与束缚态一致率 0.877（gas 0.588）；ORCA gas legal 0/28；弥散/稳定性证据缺失 → **不可判定** | `.../open_research_2_0/wp2c_20261217/` |
| `analysis/build_open_research_2_0_wp3a_dielectric_response.py` | **OPEN RESEARCH 2.0 WP3A（零新计算，预注册）**：连续介电响应；Born/Onsager 优于线性 ε（6/6）；free 排序稳定、Li 排序不稳（ρ≈0.83–0.85）；Li 响应幅度远大于 free；轨道 vs 垂直 IP 不可互换（比值 32、ρ=−0.29） | `.../open_research_2_0/wp3a_20261217/` |
| `analysis/build_open_research_2_0_wp3c_orp6_pairs.py` | **OPEN RESEARCH 2.0 WP3C（零新计算，OR-P6 后续）**：主集 12 的 66 对；E→S 翻转 6、S→Ens 8；Li 配位态主导 9/12；`D_ens=δ_M−δ_Mp−δ_Li1+δ_Li2` 最大残差 4.9e-7 eV；TMP/SL 机制（offset 7.66 kcal） | `.../open_research_2_0/wp3c_20261217/` |
| `analysis/build_open_research_2_0_wp3b_li_shift.py` | **OPEN RESEARCH 2.0 WP3B（零新计算，预注册）**：Li⁺ 配位；独立 227（有效 198）同层 GFN2 orbital vs 垂直 dSCF IP 一致（ρ=0.93、差 0.23 eV；4/4 介质）；Repo A D_coord 闭合、22/23 为正；OR-P5 仍 NOT_TESTED | `.../open_research_2_0/wp3b_20261217/` |
| `analysis/build_open_research_2_0_wp3d_explicit_local.py` | **OPEN RESEARCH 2.0 WP3D（零新计算，预注册）**：显式局域环境；Repo A C2 DME 第一壳层 |S_LiR−S_Li| 中位 0.214 eV、DME|DOL 稳健翻转；Repo B C1→C2 第二壳层 gas |ΔIP| 1.369、|ΔEA| 0.893 eV；DME 不挤掉 M（0/12） | `.../open_research_2_0/wp3d_20261217/` |
| `analysis/build_open_research_2_0_wp4_independent_validation.py` | **OPEN RESEARCH 2.0 WP4（零新计算，预注册）**：外部独立验证；Batt-P30K n=29,417：ρ(−HOMO,IP)=0.984；RX-392 n=380：IP↔ox 0.943、EA↔red −0.876；OR-P5 仍 NOT_TESTED；功效 n≈51.5、候选池 198 | `.../open_research_2_0/wp4_20261217/` |
| `analysis/build_open_research_2_0_wp5_layered_framework.py` | **OPEN RESEARCH 2.0 WP5（零新计算，综合协议）**：分层响应框架；19 条 law register（A/B/C/D 证据等级）；8 条标准 3 PARTIAL/5 PASS；**不宣称统一理论**；预测 P1–P5 | `.../open_research_2_0/wp5_20261217/` |
| `analysis/build_open_research_2_0_wp6_handoff.py` | **OPEN RESEARCH 2.0 WP6（零新计算，跨仓库接口）**：22 描述符目录（定义/单位/协议/域/成本/失效/泄漏/验证）；W21-246 分子表（46 列，不含 ε）；Repo A 23 表；目标政策与 manifest | `.../open_research_2_0/wp6_20261217/` |
| `analysis/build_open_research_2_0_wp7_pareto_interface.py` | **OPEN RESEARCH 2.0 WP7（零新计算，接口）**：INNOV6 v1/v2 13 候选合并；分层 Pareto（B-pure / AB-GFN2 / A-only S_f）；H7-1..4 PASS；无加权分数；MEIM ε 标 CRAFT_predicted | `.../open_research_2_0/wp7_20261217/` |
| `analysis/build_open_research_2_1_wp1_identity.py` | **OPEN RESEARCH 2.1 WP1（零新计算）**：CORE239/W21-246 身份并集 360；125 重合；27 salt +1 metal complex；4 name synonym +1 tautomer；81 provenance；target_* 泄漏隔离；8 适用域 | `.../open_research_2_1/wp1_20261217/` |
| `analysis/build_open_research_2_1_wp5_power.py` | **OPEN RESEARCH 2.1 WP5（零新计算，设计）**：OR-P5 效应量 CI、E1/E2/E4 功效；E1 n≈51.5、E2 n≈76.1、联合点 80/CI 105；逐分子比值不稳定；候选池缺口 552 新碳酸酯；成本以 legs 计 | `.../open_research_2_1/wp5_20261217/` |
| `analysis/build_open_research_2_1_wp4_ensemble.py` | **OPEN RESEARCH 2.1 WP4（零新计算）**：G_primary→G_min→G_ensemble 分解；TMP C_ref_D=+0.253 vs C_stat_D=−0.0107 eV；7/12 参考主导；历史 D_ens 高估统计 8/12；primary→ensemble 8/66 翻转 | `.../open_research_2_1/wp4_20261217/` |
| `analysis/build_open_research_2_1_wp2_transfer.py` | **OPEN RESEARCH 2.1 WP2（零新计算）**：静态映射 vs 差分响应；Pair A free HOMO/IP 静态 −0.981→响应 −0.370；Pair B 0.810→0.404；Pair C 0.947→0.930；SNR/残差框架；环境截距/家族/非线性检验；CORE239 方法静态边界 | `.../open_research_2_1/wp2_20261217/` |
| `analysis/build_open_research_2_1_wp3_origin.py` | **OPEN RESEARCH 2.1 WP3（零新计算）**：电荷态对照：neutral −0.058、M+ +4.578、LiM+ +3.388 eV；Li 电荷/距离弱、极化率子集负相关；Born 对 IP 比值 0.69 但不能套 HOMO；剔除 60 无给体/2 负电荷 Li 态 | `.../open_research_2_1/wp3_20261217/` |
| `analysis/build_open_research_2_1_wp6_state_validity.py` | **OPEN RESEARCH 2.1 WP6（零新计算）**：还原轴审计；GFN2 legal 52/154/154/161；ORCA gas 0/28、SMD 4/28；paired κ=0；9 项缺失证据；5 类失败分类；维持 NOT established | `.../open_research_2_1/wp6_20261217/` |
| `analysis/build_open_research_2_1_wp7_explicit.py` | **OPEN RESEARCH 2.1 WP7（零新计算）**：显式 C2 审计；DEC MISSING；S2/S4 h_method 0.18–0.74 eV、DEC|SL 符号翻转；C1→C2 |ΔIP| 1.37/|ΔEA| 0.89；非加和不可识别 | `.../open_research_2_1/wp7_20261217/` |
| `analysis/build_open_research_2_1_wp8_wp9.py` | **OPEN RESEARCH 2.1 WP8/WP9（零新计算）**：9 条前瞻性冻结预测、13 条竞争机制矩阵、10 个开放问题与 5 个新假设 | `.../open_research_2_1/wp8_20261217/`、`wp9_20261217/` |
| `analysis/build_open_research_2_1_manifest.py` | **OPEN RESEARCH 2.1 可复现清单**：汇总文档/脚本/测试/WP 输出与 SHA256，生成 `REPRODUCIBILITY_MANIFEST.json` | `REPRODUCIBILITY_MANIFEST.json` |
| `analysis/build_open_research_2_2_wp0_audit.py` | **OPEN RESEARCH 2.2 WP0（零新计算）**：2.1 独立复审；Pair A 均值截距解释更正（常数均值不改变 Pearson r）；M⁺ SOMO/开壳层 vs Li⁺ 闭壳层；TMP/OR-P5/还原/360/预测复算 | `.../open_research_2_2/wp0_20261217/` |
| `analysis/build_open_research_2_2_wp2_controls.py` | **OPEN RESEARCH 2.2 WP2（新 ORCA 计算）**：6 分子×7 对照×2 环境=84 SP；A 中性/B 点电荷/E 冻结构型/F 弛豫/D Na⁺/G 阳离子/H 远点电荷；r2SCAN-3c gas/SMD(water) | `.../open_research_2_2/wp2_20261217/`、`work/or_2_2/batch1/` |
| `analysis/build_open_research_2_2_wp1_wp2_analysis.py` | **OPEN RESEARCH 2.2 WP1/WP2 分析**：深芯参考共同势移 vs 内部重排；垂直 IP；几何/Na/点电荷差异 | `.../open_research_2_2/wp1_20261217/` |
| `analysis/build_open_research_2_2_wp3_predictions.py` | **OPEN RESEARCH 2.2 WP3**：检验 2.1 冻结预测；P3.1 新计算 PASS；生成 `INDEPENDENT_PREDICTION_RESULTS.csv` | `.../open_research_2_2/wp3_20261217/` |
| `analysis/build_open_research_2_2_wp7_candidate_audit.py` | **OPEN RESEARCH 2.2 WP7**：552 碳酸酯候选结构审计（552/552 ok，仅结构） | `.../open_research_2_2/wp7_20261217/` |
| `analysis/build_open_research_2_2_ledger.py` | **OPEN RESEARCH 2.2 HPC 台账**：84 个 ORCA 作业 walltime/核时/状态 | `HPC_RESOURCE_LEDGER.csv` |
| `analysis/build_open_research_2_2_summaries.py` | **OPEN RESEARCH 2.2 汇总**：WP4/5/6/8/9 summary + 6 条新预测登记 | `.../open_research_2_2/wp4..wp9/`、`INDEPENDENT_PREDICTION_REGISTER_2_2.csv` |
| `analysis/build_open_research_2_2_wp5_diag.py` | **OPEN RESEARCH 2.2 WP5 小规模还原诊断**：3 分子 wB97X-D4/ma-def2-TZVPP+STAB（gas/water）；gas EA 均负、DMC water EA +0.741 eV；AN/DME water SCF 失败 | `.../open_research_2_2/wp5_20261217/`、`work/or_2_2/wp5diag/` |
| `analysis/build_open_research_2_3_wp2301_2304_audit.py` | **OPEN RESEARCH 2.3 WP2301-2304（零新计算）**：2.2 复审/100 作业物理合法性/共同势移闭合/电势参考审计 | `.../open_research_2_3/wp2301..wp2304_20261218/` |
| `analysis/build_open_research_2_3_ghost_matched.py` | **OPEN RESEARCH 2.3 WP2305（新计算）**：ghost-Li 匹配空腔 + 点电荷；证明空腔不解释 3–4 eV；点电荷无反应场 | `.../open_research_2_3/wp2305_20261218/`、`work/or_2_3/wp2305_ghost/` |
| `analysis/build_open_research_2_3_wp2309_highlevel.py` | **OPEN RESEARCH 2.3 WP2309**：wB97X-D4/def2-TZVPD 共同势移复现（DMC/DME） | `.../open_research_2_3/wp2309_20261218/` |
| `analysis/build_open_research_2_4_wp2401_2402_audit.py` | **OPEN RESEARCH 2.4 WP2401/2402（零新计算）**：2.3 独立复审；深芯参考 69–210 eV 异常诊断（参考定义混用，非 bug）；同元素 C1s 估计量检验 | `.../open_research_2_4/wp2401_20261218/`、`.../wp2402_20261218/` |
| `analysis/build_open_research_2_4_wp2403_2409.py` | **OPEN RESEARCH 2.4 WP2403/2409**：同基组轨道 Hungarian 匹配（42 行）；ORCA/xtb/PySCF/Psi4/OpenMM/ASE/CREST 软件能力矩阵 | `.../wp2403_20261218/`、`.../wp2409_20261218/` |
| `analysis/build_open_research_2_4_wp2412_k.py` | **OPEN RESEARCH 2.4 WP2412（新计算）**：K⁺ 同 Li 几何/位置 DMC/DME gas/water 4 SP；Li≈Na≈K | `.../wp2412_20261218/`、`work/or_2_4/wp2412/` |
| `analysis/build_open_research_2_4_wp2421_2425_tensor.py` | **OPEN RESEARCH 2.4 WP2421–2425（新计算）**：6 分子 gas/water 极化率张量 12 SP + 各向异性；根目录 `POLARIZABILITY_TENSOR_PANEL.csv` | `.../wp2423_20261218/`、`work/or_2_4/wp2423/` |
| `analysis/build_open_research_2_4_wp2422_3d_field.py` | **OPEN RESEARCH 2.4 WP2422（新计算）**：DMC gas 三维外场 ±0.005 a.u. 7 SP；α_iso 46.82 vs 解析 46.80 | `.../wp2422_20261218/`、`work/or_2_4/wp2422/` |
| `analysis/build_open_research_2_4_wp2433_explicit.py` | **OPEN RESEARCH 2.4 WP2433（新计算）**：Li⁺·DMC/DME·(H₂O)₂ 显式第一壳层（xTB 几何 + r2SCAN-3c gas/water 4 SP） | `.../wp2433_20261218/`、`work/or_2_4/wp2433/` |
| `analysis/build_open_research_2_4_wp2446_dec.py` | **OPEN RESEARCH 2.4 WP2446**：DEC LiMR⁺ 鞍点虚频模 ± 位移 downhill 搜索（r2SCAN-3c Opt/Freq + wB97X-D4/def2-TZVPD SP） | `.../wp2446_20261218/`、`work/or_2_4/wp2446/` |
| `analysis/build_open_research_2_4_wp2450_retry.py` | **OPEN RESEARCH 2.4 WP2450（新计算）**：AN/DME 水相阴离子重试（正确 SMD(water)+STAB）；DMC 对照 | `.../wp2450_20261218/`、`work/or_2_4/wp2450/` |
| `analysis/build_open_research_2_4_hpc_ledger.py` | **OPEN RESEARCH 2.4 HPC 台账**：把 2.4 ORCA 作业追加到 `HPC_RESOURCE_LEDGER.csv`（walltime/核时/状态） | `HPC_RESOURCE_LEDGER.csv` |
| `analysis/build_open_research_2_4_manifest.py` | **OPEN RESEARCH 2.4 清单**：生成 `REPRODUCIBILITY_MANIFEST.json` 与 `SHA256SUMS.txt`（40 个核心/状态文件） | `REPRODUCIBILITY_MANIFEST.json`、`SHA256SUMS.txt` |
| `analysis/build_open_research_2_5.py` | **OPEN RESEARCH 2.5（零新计算）**：Q1 方法/几何/环境边界（P3.4 检验、代理误差/秩、成对区间、家族外留预警、反例）；Q2 匹配审计、有限场检查、资源成本表；输出 `docs/open_research_2_5/` 六件套与支持表 | `docs/open_research_2_5/` |
| `analysis/build_open_research_2_3_distance_scan.py` | **OPEN RESEARCH 2.3 WP2311**：Li+ 距离扫描 DMC/DME (1.6–2.5 Å, gas/water, 16 SP) | `.../open_research_2_3/wp2311_20261218/` || `analysis/build_open_research_wp_a3.py` | **OPEN RESEARCH WP-A3**：实验接口分类表（气相 IE/溶液估计/系列 onset/二次汇编；逐类物理定义与可比性） | `.../open_research/wp_a3_20261217/experimental_interface_table.csv` |
| `analysis/build_open_research_cross_repo_export.py` | **OPEN RESEARCH WP-A4**：CROSS_REPO_EXPORT 交接表（身份/方法/xTB 偶极/响应/几何/质量标志/适用边界） | `.../open_research/wp_a1_20261217/cross_repo_export.csv` |
| `analysis/build_wpb7_h702_pairs.py` | **WPB7 H702**：19 个台阶对检验区间裕量 `M_k` 能否预判升级后 Top-k 变化（准确率 0.632，FAIL） | `.../wpb7_20261216/h702_pairs.json` |
| `analysis/run_wp5_price_aware_replay.py` | **WPB5 价格感知采集**：复用冻结回放并把 `price_aware`（ranking_aware 分数 ÷ 实测 label 成本）作为新基线；冻结文件只读不改；两个 variant 的成本 key 带 variant 区分；按预注册比较成功成本 | `.../wpb5_full12_20261211/price_aware/{AB_round_summary.csv,price_aware_report.json}` |
| `analysis/build_p2_p3_extension_analysis.py` | **WPB5-P2/P3 判定**：对 `S_f`/`S_Li`/`D_coord` 三轴各出判定；参照池按阶段递增（15→19→23）；δ 运行时实测；同批缺失不插值 | `wpb5_p2_extension_20261215/extension.json`、`wpb5_p3_extension_20261215/extension.json` |
| `analysis/build_p1_li_analysis.py` | **WPB5-P1 判定**：按预注册对 `S_Li` 与 `D_coord` 各出判定；自检 `single_vs_ensemble` 偏差运行时实测；QC 0 虚频；不重算主集、不回改 P0 的 `S_f` 判定 | `wpb5_p1_li_20261215/S_Li_extension.json` |
| `extension/build_p1_li_package.py` | **WPB5-P1 Li 对包**：为 P0 的三个家族补 `LiM_plus`/`LiM_2plus`（6 label）；Li 放置复刻主集规则（给体 O + 1.9 Å × normalize(O−邻居均值)，对 DMC 羰基向量 cos=1.0000 校验）；链条 xTB GFN2（态电荷/多重度）→ TZVPD Opt → AnFreq | `work/_pkg_p1_li/`（HPC 包 `wpb5_p1_li_20261215`） |
| `analysis/build_p0_sf_analysis.py` | **WPB5-P0 判定**：按预注册算 3 个新分子的 `S_f`，判定扩池能否改善 free 轴可辨识性；自检分两层（A 冻结定义＝系综值 1e-6 eV；B 日志→Gibbs 管线在单 member 分子上复现冻结值）；单构象 vs 系综的偏差**运行时实测**（δ 来自主集），三向扫描不一致即降级 `FRAGILE` | `physics_completion/wpb5_p0_extension_20261214/{S_f_extension.json,S_f_extension.csv}` |
| `extension/build_p0_extension_package.py` | **WPB5-P0 扩池锚点包**：只买 ES/PS/HMDSO 的 free 对（`M`/`M_plus`），链条与主集同构两遍（prep AnFreq → evidence AnFreq），几何起点严格复刻 `RDKit ETKDGv3 seed 0xC0FFEE + MMFF → GFN2-xTB --opt`（`xtb` 参数取自冻结驱动）；几何强制 LF、逐任务 `inputs.sha256`、预注册 sha256 写进清单 | `work/wpb5_p0_extension_20261214/`（HPC 包；产物落 `physics_completion/wpb5_p0_extension_20261214/`） |
| `analysis/build_anfreq_cost_basis.py` | **AnFreq 48 态成本基（G3 分母）**：按每个 accepted 行**自身 `log_path`** 解析它来自哪条腿（中性 `M` 槽来自 `M_tzvpd` 腿，非 `M` 腿，48 态全为 TZVPD）；32 条 `hpc_runs` 腿取 sacct `TotalCPU`，本地腿取**同一腿**的集群复测 `TotalCPU`，仅有本地日志者以 `TOTAL RUN TIME × %pal nprocs` 记录并单列；`ledger_untouched=true`，未测即 MISSING 绝不估算 | `physics_completion/cost/anfreq_cost_basis.{csv,json}` |
| `analysis/build_wpb5_cost_reassessment.py` | **WPB5 G3 重评**：用 48/48 实测成本基对**已冻结回放**重新计价（不重跑、不改冻结产物），给出完整绝对成本分母、每次采集的真实花费、model_v2−knn_v1 的配对成本差；D7.4 的 5 个抵消案例在实测基上全部转为 EXACT；把 G3 从 NOT_ASSESSABLE（缺数据）改为可评估 + 无优势可认证（缺质量优势） | `.../wpb5_full12_20261211/cost_reassessment/{cost_reassessment.json,cost_reprice_summary.csv,paired_cost.csv,identifiability_cases.csv}` |
| `analysis/build_wpb5_information_value.py` | **WPB5-D7.5 查询信息价值（探索性）**：区分预测修正幅度 / 决策覆盖增益 / 成本归一化价值；说明为何 `|pred-true|` 在已查询行恒为 0（模型返回自身标签），改用未查询候选的预测修正；负值如实保留 | `.../information_value/information_value.json` |
| `analysis/build_wpb5_final_acceptance.py` | **WPB5-D8 三层严格验收**：G1 实验完整性（64 轴/138,240/11,520/64 + 身份/哈希/盲性）、G2 科学性能（按 task 判定，允许负结果）、G3 成本效益（NOT_ASSESSABLE 允许）；**三层绝不合并成一个布尔**，并重推 wp5_full_target_pool_evaluated / pool_extension / wp6_trigger | `.../final_acceptance/final_acceptance.json` |
| `analysis/wp5_replay_contract.py` | WP5 盲回放 v2 契约：sha256 稳定种子、配对初始集、16/20 逐点停止预算（排除耗尽池平凡解）、描述统计与停止预算分离 | 被 run_wp5_blind_replay.py 导入，无独立输出 |
| `analysis/run_wp5_blind_replay.py` | WP5 候选级盲回放：Acquirer 无完整标签（结构性盲）、精确 k=3 端点取池耗尽前一轮、逐候选预测落盘、ASSUMED_CONSTANT 成本口径 | `active_learning/blind_replay/*` |
| `analysis/build_gap_decision_support.py` | 14 个非 accepted 系综态的缺口决策证据：成员处置分布、**未用盆地**（池 relpath leaf 规范化 `r2_c13`/`c03`→`13`/`3` 与账本 basin 集合差，绝不硬编码）、RT ln(N_new/N_unique) 额外 bound、氧化轴 Top-3 排序敏感性、四档建议；不判收敛 | `ensembles/remaining_gaps_decision_support.{csv,md,_index.json}` |
| `validation/member_next_action.py` | 成员下一步处置的冻结判定契约（纯函数）：漂移凌驾一切且不可续算；技术故障不扣预算；预算按去重 (attempt, log) 对计数、两次即 limited；strict/verytight → 从自身收敛末几何重优化一次；max_cycles → 身份门后续算；导入器处置表由此派生。测试 10 项钉死三分支 | 被导入器导入，无独立输出 |
| `ensembles/run_li_motif_round2.py` | **第二轮 Li motif 搜索执行器**（v1.4.2 项 7 科学侧）：读预注册的第二轮计划，对每个磁盘哈希与登记值一致的中性 M 盆地做替代父几何（不一致 `parent_hash_stale` fail-closed，绝不换父或造结构），沿用冻结的枚举规则与保留规则（25 kJ/mol、同类重原子 RMSD 0.35 Å、每腿 ≤3）；每个保留 motif 与 round-1 保留结构逐对比，只有真不同的极小计入 `new_independent_basins`，给出**实测上限**（登记上限为启发式上界，不改动）；`--check` 复核 CSV/motif/父体/计划四层哈希（计划重建后旧执行记录判 STALE） | `li_motif_plan_round2.csv` + 冻结池 + round-1 screen → `li_motif_sampling/li_motif_round2_exec.{csv,md,_index.json}`、`work/limotif_r2/**` |
| `ensembles/screen_li_motifs.py` | 方案 6.1 / 执行第 3 步的**执行器**：复用 `build_li_motifs.py` 里冻结的枚举规则（给体识别 / 单齿 / 双齿 / ESP 补点），按每条腿自己的电荷与多重度跑气相 GFN2-xTB 筛选、按配位模式 + 重原子 RMSD 去重、每腿保留最多 3 个独立 motif；`--check` 核对落盘 CSV 与运行记录同版、父几何未被重跑 | 各腿自己的生产几何（去 Li 后作为父结构）+ `work/limotif/**` → `outputs/physics_completion/li_motif_sampling/li_motif_screen.{csv,json,md}` |
| `release/make_physics_completion_figures.py` | 方案 14 的六张主图（F59-F64）与图清单 | 交付层 CSV → `outputs/figures/**` |
| `release/build_physics_completion_deliverables.py` | 建交付镜像（仓库外 `成果输出（part2）/week37..week44`）：week44 收结题报告、协议、配置、样本、锚点审计、本骨架图、生成器源码、测试与全部 `outputs/physics_completion/**`；`--check` 逐文件复核 byte-identical | 仓库源路径 → 仓库外 part2 镜像 |
| `release/archive_raw_outputs.py` | 把 provenance 登记的原始作业文件打成**确定性、可复核的 zip 归档**（`--build` 默认落仓库外 `_compute_archive/`；`--check <zip>` 逐条复算 sha256）；并把当次 manifest 内嵌成 `_manifest/job_archive_manifest.csv`，让「这份 zip 对应哪一版登记表」自证、过期可判 | `job_archive_manifest.csv` + 仓库外原始日志 → `_compute_archive/*.zip` + `.index.csv` + `.README.md` |
| `ensembles/build_wp2_ensemble_free_energies.py` | 方案 6.1 第 3 步 / 6.2：把两个**已登记**的筛选池（自由态构象池 + Li motif 池）在 xTB GFN2 `--ohess` 自由能层面折成 Boltzmann 系综（`G_state = -RT ln Q` 与布居平均 `G_avg` 两种口径并列、不互换），并给 EMC-GBL / EMC-SL 两对输出「同分子氧化轴」的四层配对台（`free_ionisation` 与 `Li_conditioned`）；虚频结构留行并排除出系综。**是筛选层不是生产 R4**，状态一律 `computed_screen_only` | 两登记池 + gitignore 的 `work/enso/**` → `outputs/physics_completion/ensembles/**` |
| `release/verify_archive.py` | 归档的**可重新解析性**核验：拿归档原始日志按仓库口径重算登记值，与 manifest 逐字段比对；`--ledger` 再重算交付账本；`--latest` 自动取最新归档并先打一行 `[freshness]`（内嵌登记表是否与仓库当前那份同版）；`--gate-when-complete` 是收口链里的**结题门禁**（只在 20/20 时先重建归档再要求同版 + 0 不符，没跑完时只提示）；缺条目/哈希不符/数值不符 → 退出码 1 | `*.zip` + `job_archive_manifest.csv`（+ `production_ledger.csv`） → 核验结论 |

| `ensembles/build_p4_screening_adjudication.py` | **P4 筛选结果判定器**（P4「回收后判定」这半侧，此前无消费者）：逐元素读 `xtbopt.log`（=stdout）/`xtbopt.xyz`/`.xtboptok`/`candidate.json`；三条件判收敛（`.xtboptok` 存在 + xyz 非空 + 日志含 `GEOMETRY OPTIMIZATION CONVERGED`）；**双源交叉校验**能量（stdout 的 `\| TOTAL ENERGY … Eh \|` 与 `xtbopt.xyz` 第 2 行的 ` energy:`，差 >1e-6 Eh 即记 problem）；按该态**冻结参考**算相对能并套 **6 kcal/mol 窗口**（`M`/`M_plus` = 该态筛选池最小值；`LiM_plus`/`LiM_2plus` = 该态生产几何这个**固定父级**，并断言同态内反推参考恒定）；与已登记极小的**等价性复用聚合器原语与容差**（`bond_adjacency` + `find_topology_mappings` WL/回溯 → Kabsch RMSD < 0.35 → 扭转 ≤ 10° → Li 供体 → 镜像/手性），**不另写原子映射**；缺值/失败形态如实记 `not_run_yet`/`technical_incomplete`（不冒充成功）；`--json` 写出 + `--check` 逐字节复核（**只读**） | 包内 `tasks/<state>/<cand>/{xtbopt.log,xtbopt.xyz,.xtboptok,candidate.json}` + 两个登记池 → `--json` 结果集 |
| `validation/evidence_gate.py` | 2026-10-27 执行方案的**只读证据状态机**：`next_action(Evidence)` 按已验证证据给出唯一下一步（hold/submit_once/reconcile/wait/fetch/qc/settle/rebuild/report），已有提交尝试时**绝不**回落自动提交分支；`qc_results_complete`＝「每腿都有明确判定」而非「都通过」；`batch_is_exactly_activated()` 三方核对激活登记/candidates/tasks.txt **恰好等于两条激活任务**（混入即拒）；`sacct_terminal_states()` 非终态返回空、不编造 | Evidence 适配器（真实证据填充） → NextAction |
| `analysis/batch_cost_settlement.py` | 2026-10-27 执行方案的**sacct 费用结算**：`allocated_core_hours()` 按**精确数组元素 ID** 匹配（父数组与 `.batch`/`.extern` 不重复计费）；缺记录即 `MISSING` 拒绝结算（不补零）；同元素多条记录拒绝简单相加（须核对重启）；结果 = **AllocCPUS × ElapsedRaw** 分配核时（非 TotalCPU） | sacct `-P` 输出 + 期望元素集 → Decimal 核时 |
| `jobs/build_dol_ec_recovery_package.py` | **dol_ec_recovery_v1 schema-2 生产包构建器**（2026-10-27 裁定授权的 2 腿：DOL/EC 各一条 ring-pucker 起点，`orca_production_12h_v1` 4c×12h×2=96 CH 走 512 额度）：产出可发现、可执行的新包 `work/hpc_dol_ec_recovery_v1_20261027/`（旧 draft 不动、不可提交）；fail-closed 断言：成员键集＝激活登记集＝candidates p4v2 行集且**恰为 2**；每任务几何＝**原始扰动 p4v2 几何**（sha256 须等于激活登记，绝不用塌缩末几何）；冻结生产方法（wB97X-D4/def2-TZVPD Opt VeryTightOpt AnFreq SMD 4 procs）；`recovery_v1_start` 角色（聚合器全名匹配 + 覆盖复核前缀匹配都认） | `config/recovery_start_activation_v1.json` + P4 包原始几何 → `work/hpc_dol_ec_recovery_v1_20261027/`（含 batch sbatch / tasks.txt / attempts 账本） |
| `jobs/build_ec_recovery_package.py` | **EC v2 HOLD 包生成器（2026-10-29 L03，design-only）**：`ec_v2_p4` 为唯一 active 元素（schema-2 单数组 0-0、4 核 × 4 h、16 CH 预留、`attempts_ledger.json`、完整 SHA 闭包）；`ec_v2_p7` 只写 `reserve/` 模板、不进任务清单与批次；`--check` 只读复核字节闭包/HOLD/合同；拒绝覆盖已存在包 |
| `jobs/settle_ec_campaign.py` | **EC 单元素结算器（正式保留）**：核验快照 → 绑授权/输入哈希 → 冻结 QC 词表 → `AllocCPUS×ElapsedRaw` 结真实 core-hour → 写 `work/ec_recovery_v2_campaign/campaign_ledger.json`；每次只结算一个元素，`reserved` 与 `settled` 并列不覆盖历史；不写正式 labels、不推进 acceptance | `work/hpc_ec_recovery_v2_p{4,7}_authorized_20261029/` → `work/ec_recovery_v2_campaign/campaign_ledger.json` |
| `jobs/ec_recovery_contract.py` | **EC 下一轮机器合同（2026-10-29 L02，design-only）**：候选顺序固定 `ec_v2_p4 → ec_v2_p7`、一次一元素在飞、最多两次真实提交、16 CH/元素、32 CH 总量、`orca_production_4h_v1`（4 核 × 4 h，强制真实账本）；`next_candidate(history)` 只给出唯一可提交腿；`check_campaign_contract()` 对未登记候选/抢跑/低报预留/第三腿/超帽/在飞/错资源形状一律 `ContractViolation` 拒绝（fail-closed） |

| `jobs/apply_settlement_batch.py` | 结算批次的**唯一消费者**：`--ledger` + `--batch`，应用或 NO-OP 退出 0；拒绝时退出 1 且**一个字节都不写** | 结算批次 JSON + 账本 → 账本更新或明确拒收 |
| `jobs/close_remote_recovery_evidence.py` | 收口固定的远端日志/输入检查，**只解析新回收的字节**（不重解析历史、不推断未回收的内容） | 远端回收字节 → 检查结论 |
| `jobs/prepare_remote_final_checks.py` | 准备最后一批**有界**的调度/输出检查与 AN 来源取回；只准备，不上传、不提交、不起算 | 冻结清单 → 待取回清单 |
| `jobs/prepare_remote_recovery_followup.py` | 从冻结远端清单准备**有界、仅桥接**的取回（不扩范围、不提交作业） | 冻结远端清单 → 取回计划 |
| `jobs/run_coverage_generator_strict_sandbox.py` | 在**隔离的 strict 池输入**上运行历史覆盖生成器：沙箱内跑，不写生产产物（用于复核生成器在新输入下的行为） | 隔离 strict 池 → 沙箱输出目录 |
| `jobs/run_eight_terminal_admission.py` | 隔离的**八态覆盖**运行，保留完整终态义务视图（不把终态义务折叠成一个计数） | 八态成员集 → 覆盖与终态义务视图 |
| `validation/audit_strict_recovery.py` | 对 strict 恢复批次做**独立 primary 重解析**与只读的可执行恢复清单；不改变任何验收判定 | 原始日志 → 复核与清单 |
| `validation/build_strict_evidence_matrix.py` | 只读来源审计 + **48 态严格证据决策矩阵**：不批准规则、不晋级成员、不改生产产物；输出只落在 `docs/handoffs/` 评估件 | 冻结产物 → 证据矩阵 JSON/MD |
| `validation/rebuild_strict_isolated.py` | **零计算、fail-closed** 的 strict 重放，写入全新隔离目录；不写任何生产输出；48 态与每条结构账本行都建索引，资格判定在生产去重之前完成 | 冻结账本 → 隔离重建目录 |
| `validation/source_metadata_corrections.py` | **追加式**来源元数据更正，逐条绑定原始证据字节（不改历史条目） | 证据字节 → 更正记录 |
| `validation/verify_recovery_candidate_sources.py` | 只读地把既有提交字节绑到候选结果证明上（不提交、不重算） | 提交字节 + 候选证明 → 绑定核验结论 |
| `validation/build_a00_v2_snapshot.py` | **A00-v2 第 8/9 项**：72 个源文件的不可变快照 + 历史版本对账；源取证据矩阵的 `source_path` 列（不是注册表里那张派生矩阵自身）、pin 取 per-position `source_sha256`（72 个不同值），不把现文件复制进去就宣布历史恢复 | 72 源文件 + 证据矩阵 → `evidence/source_snapshots/snapshot_20261124/raw/**` + `source_manifest.csv` / `SHA256SUMS_source.txt` |
| `validation/build_a00_v2_registries.py` | **A00-v2 其余交付物（第 1–7、10 项）**：把 owner 2026-11-24 裁决落成可执行约束——两个独立状态不得合并（CHEMICAL_IDENTITY_AUDIT=PASS / EVIDENCE_RECORD_AUDIT=HOLD）、60 条 `opt_converged` 改 NOT_VERIFIED/OPT_SECTION_MISSING（既不判收敛也不判失败）、频率指针 EA\|LiM_2plus 归位 ⇒ 24/24 | owner 裁决 + 源矩阵/注册表 → `outputs/physics_completion_v2/a00_v2/**` + 快照目录登记 |
| `validation/build_a00_v2_historical_ledger.py` | **冻结后被写文件的逐文件历史恢复账本**：把 owner 要求的四问「何时 / 被谁 / 内容差异 / 能否回滚」落成机读账本，并复核失效 pin 下面的主张是否还在；口径全部现场重算，不抄任何 `.md` 里的旧数字 | `work/evidence18_strict_closure_20261116_codex/**` + 快照目录 → `evidence/source_snapshots/snapshot_20261124/historical_reconciliation/{HISTORICAL_REWRITE_LEDGER.csv,.md,CLAIM_PIN_STATUS.csv,HISTORICAL_REWRITE_SUMMARY.json}` |
| `validation/verify_a00_v2_snapshot.py` | **A00-v2 快照核验器（只读）**：一条命令回答五问，任何一项不达标即非零退出——72 源快照逐条重算必须 72 OK、入库 blob 字节（`git cat-file -p`）必须等于记录的 `snapshot_sha256`（防换行归一化改证据）、`work/` 与 `post_drift_reference` 基线一致等；FAIL 表示有人又写了 `work/evidence18…` 或基线缺失 | 快照目录 + `work/evidence18…` → `SNAPSHOT_INTEGRITY_VERIFY.json` |
| `validation/opt_converged_qc.py` | **库模块（无独立产物）**：Opt 收敛 QC 三态（PASS / FAIL / UNKNOWN）的 fail-closed **单一真源**；背景是 `opt_converged` 曾被硬编码成 `true` 而 60 条规范日志根本不含 Opt 段，本模块提供 `classify_file()` 供 `build_wp0b_opt_qc_audit.py` 等重读日志判定 | Opt 日志文本 → 三态判定（进程内，不写文件） |
| `validation/build_wp0b_opt_qc_audit.py` | **WP0-B：把 `opt_converged` 从「声称」重判成三态**：对 60 条主生产腿逐位置找规范日志（`job_archive_manifest.csv` 中 `cohort == wp2_production` 且 `job_id` 不含 `_saddle_attempt1`），用 `opt_converged_qc.classify_file()` 重读日志判 PASS/FAIL/UNKNOWN，并给每个位置定协议层级 | `free_states/production_qc.csv` + `provenance/job_archive_manifest.csv` + 原始日志 → `outputs/physics_completion_v2/wp0b_opt_qc/**` |
| `validation/build_wp0c_thermo_definition_audit.py` | **WP0-C：DEC\|M 的 adiabatic 声明撤回 + 每分子「这个数到底是什么」账本**：实证 `C03\|M` 的几何是 GFN2-xTB 极小点（`work/pilot12/C03/xtb_M/xtbopt.xyz`，`gnorm 8.85e-4`，该子树下没有任何 DFT Opt 日志），据此按实际计算定义修正列语义 | `free_states/{production_redox.csv,production_ledger.csv}` + `job_archive_manifest.csv` + 日志 → `outputs/physics_completion_v2/wp0c_dec_adiabatic/**` |
| `validation/build_wp0d_hold_adjudication.py` | **WP0-D：C17 版本化元数据修正 + C04 零计算对账 + 扩展集 24 位置标签矩阵**：全量只读 / 版本化，**不改任何冻结表或标签**；C17 的 HOLD 结论用同表 `li_o_ang` 等数值逐条给出依据 | 冻结表 + `a00_v1_3/A13_evidence_roots.csv` + `A5_EVIDENCE.csv` → `outputs/physics_completion_v2/wp0d_hold_adjudication/**` |
| `validation/build_wp0d2_change_control.py` | **t18 B/C 段：SN 四位置裁决落地 + C04 正式口径入档**（纯追加，**不碰任何冻结表**）；t18 的 A 段（改生产表 + 改生成器）单独执行，须 `--check` 与 pytest 同时全绿才允许提交 | 冻结表 + t18 裁决 → `outputs/physics_completion_v2/wp0d_hold_adjudication/**`（v2 派生） |
| `validation/build_wp3f_geometry_backfill.py` | **t13：既有 SMD 腿五项几何数值回填 + Opt 收敛证据可恢复性探针（只读）**：当规范腿日志无 Opt 段时，尝试用 `.engrad` / `_trj.xyz`（注释带能量）/ `_opt.xyz` 复算 ORCA 收敛表五个数——把「UNKNOWN 是索引没接上」与「证据真的不存在」区分开 | `ensembles/production_ensemble_labels.csv` + `free_states/production_ledger.csv` + `job_archive_manifest.csv` + `GEOMETRY_PROVENANCE_V3_AUTHORITATIVE.csv` → `outputs/physics_completion/production/strict_geometry_backfill_v1.csv` + `WP3F_geometry_backfill_report.md` |
| `validation/build_geometry_provenance_reconciliation.py` | **几何来源表冲突消解（t14 第 1 项）**：`work/evidence18_strict_closure_20261116_codex/` 里两张表对同一批 60 条主生产腿给出互不相同的「几何优化等级」统计，本脚本逐 `position_id` 对账、判定权威并写版本化结论 | `work/evidence18_strict_closure_20261116_codex/**` → `config/geometry_provenance_reconciliation_v1.{json,md}` |
| `validation/build_geometry_source_attribution.py` | **几何来源归属对账（t14 第 1 项续篇，并入 t13 的 producer_opt_evidence）**：逐原子比对腿日志起始坐标与生产者日志末几何（不只看文件名）判定该腿实际用的几何是 `geometry_opt_input` 还是别的，并数出 t13 的 PARTIAL 有多少能升级为「可归属」；不改 acceptance/label 表、不改 t13 的 CSV、不写 `work/` | `outputs/week4/t2_opt_freq/**` + `GEOMETRY_PROVENANCE_V3_AUTHORITATIVE.csv` → `config/geometry_source_attribution_v1.{json,md}` |
| `validation/build_legacy_replay_repro_disposition.py` | **遗留主动学习回放字节漂移的定性（t10 → Lead 合并进 t14 第 4 项）**：`candidate_rounds.csv`（mtime 2026-11-07）与 `_index.json` / `round_summary.csv` / `axis_endpoint.csv`（2026-10-29）不同批，本脚本判定哪一批权威、把非权威一侧**降级为历史**（不覆盖），并产出明确标注 "reproduction, not authoritative" 的副本 | `outputs/physics_completion/active_learning/blind_replay/**` → `blind_replay/REPRODUCTION_DISPOSITION.md` + `blind_replay/repro_20261126/{_index.json,**}` |
| `validation/build_a03_cost_audit.py` | **A03 计算成本审计（只读 + 离线分析 + 本地工程）**：边界写死在代码里——不提交 HPC、不运行 ORCA/xTB、不改冻结阈值与正式生产表；未知成本一律留空**绝不填 0**，估算/规划情景靠 `cost_class` / `total_rollup` / `value_grade` 三列与 `actual` 汇总隔离 | `cost/cost_ledger.csv` + `cost/cost_scenario_index.json` + 原始作业日志 → `outputs/physics_completion_v2/a03_cost_audit/**` |
| `validation/regen_batch_to_staging.py` | **受限进程下的批生成器重生成辅助（docs/68 §2.1）**：review venv 能算但不能写 `电解液溶剂HB-Code/` 子树，本工具只调用生成器的 `build_all()`，把**指定的**相对路径写到 `--out`（可写区，如工作区根 `_staging/gen_out/`），由调用方把变了的文件拷回仓库、再用 review venv `--check` 逐字节复核；**不**决定哪些文件该更新、**不**改写仓库 | 生成器 `build_all()` + 指定路径清单 → `--out` 下的镜像文件（仓库内不直接写入） |
| `validation/build_wp6_microsolvation_package.py` | **WP6（t11）显式微溶剂化执行包（REQUEST-ONLY）**：按 WP5 A2 轴逐 pair 状态选出 12 分子三档（2 个 provisional 配位翻转参与者 / 11 个 UNRESOLVED 参与者 / 家族覆盖），把新量 `S_LiR = G_ens(LiMR_2plus) − G_ens(LiMR_plus)` 定义成与既有 `S_Li` **同构**，预注册「翻转在 C2 是否存活」判据与 QC 清单，列出两条预注册风险（DME 可能把 M 挤掉 → 先做 motif 筛），并按既有 LiM 腿的**实测** core-h 外推 24 腿预算；**不提交任何 DFT**（`submitted_jobs = 0`） | `ensembles/production_ensemble_labels.csv` + `active_learning/wp5_v3/independent_uncertainty_pairs.csv` + `cost/production_cost_ledger.csv` + 方法冻结 → `outputs/physics_completion/explicit_solvation/**` |
| `validation/build_wp6_step0_motif_screen.py` | **WP6（t11）Step 0 motif 筛（本地 GFN2-xTB，无 HPC）**：回答「DME 会不会把 M 从 Li 上挤掉」——1:1 motif 与给体身份取自**冻结生产几何**（零计算；C=O / S=O / P=O 终端双键按键长判别，不当成阴离子 O），再用双向括号优化 [Li·M·DME]⁺（A：生产几何 + DME 落在 Li⁺ 球面；B：Li 先占 DME、M 放远），按 **A/B 能量差**而非只看接触判定位移；检出质子迁移（这些分子没有可解离质子）的腿自动换更远/反向起点重试，仍不可用则标 `INVALID_PROTON_TRANSFER` | `work/wp2prod/<NAME>/LiM_plus/*_opt.xyz` → `outputs/physics_completion/explicit_solvation/wp6_step0_{1to1_motifs.csv,dme_screen.csv,report.md,status.json}` + `wp6_step0_structures/**`（xTB scratch 落仓外 `_local/`，不入库） |
| `validation/build_wp6_tier1_package.py` | **WP6（t11）Tier 1 HPC 执行包（4 分子 × 2 态 = 8 腿）**：`LiMR_plus` 取 **Step 0 中能量最低的 [Li·M·DME]⁺ xTB 几何**作 DFT 起点，`LiMR_2plus` 复用同一骨架改电荷/多重度（无二价阳离子几何，由 DFT 优化松弛——不得读作已收敛的二价态）；按冻结生产方法写 `job.inp`（wB97X-D4/def2-TZVPD/Opt VeryTightOpt AnFreq/SMD/TightSCF/SlowConv、`%pal nprocs 4`）、逐腿 `inputs.sha256`、array joblist 与 wave1/wave2/dications 三份 sbatch（4 核/腿，在飞 ≤16 CPU）。**多重度不是自由选项**：二价阳离子电子数为奇数，必须是 doublet，singlet 会被 ORCA 直接拒绝（`multiplicity (1) is odd and number of electrons (N) is odd -> impossible`）；`check_parity()` 现在拒绝构造 `N-(M-1)` 为奇数的腿 | Step 0 产物 + `wp6_budget_request.json` → `outputs/physics_completion/explicit_solvation/tier1_package/**`（含 `tier1_submission_record.json` 提交取证） |
| `validation/build_a00_v2_recheck.py` | **A00-v2 recheck 生成器（t25 缺口 #3 → t37 从 `work/` 迁入）**：源文件留在 `work/a00_v2_recheck_20261128_codex/build_recheck.py` 不删；迁入版只把仓库根改为 `parents[3]` 并新增 `--check`：只读校验既有 **28/28 artifact rows** 与 18 行 `DELIVERY_SHA256.csv`，`code_bindings` 的合法漂移（t26/t30 改了被 pin 的 QC 源码）单列为 warning；**不重跑生成、不改任何旧 pin、不写盘** | `evidence/source_snapshots/snapshot_20261124/**` + `outputs/physics_completion_v2/a00_v2/**` → 既有 `outputs/physics_completion_v2/a00_v2_recheck_20261128_codex_v2/**`（immutable，已存在即拒绝重建） |
| `validation/finalize_a00_v2_recheck.py` | **A00-v2 最终绑定器（同上迁移）**：复核 `INDEPENDENT_REVIEW.json`、交付清单、频率解析与基线锚点后写 `FINAL_SHA256_MANIFEST.json`；目标已存在即 `FileExistsError`；`--check` 复用 build 的只读校验（28/28 + 交付清单），默认行为保持不变 | 既有 recheck 产物 → `FINAL_SHA256_MANIFEST.json`（immutable） |
| `validation/build_a00_v2_recheck.py` | **A00-v2 recheck 生成器（t25 缺口 #3 → t37 从 `work/` 迁入）**：源文件留在 `work/a00_v2_recheck_20261128_codex/build_recheck.py` 不删；迁入版只把仓库根改为 `parents[3]` 并新增 `--check`：只读校验既有 **28/28 artifact rows** 与 18 行 `DELIVERY_SHA256.csv`，`code_bindings` 的合法漂移（t26/t30 改了被 pin 的 QC 源码）单列为 warning；**不重跑生成、不改任何旧 pin、不写盘** | `evidence/source_snapshots/snapshot_20261124/**` + `outputs/physics_completion_v2/a00_v2/**` → 既有 `outputs/physics_completion_v2/a00_v2_recheck_20261128_codex_v2/**`（immutable，已存在即拒绝重建） |
| `validation/finalize_a00_v2_recheck.py` | **A00-v2 最终绑定器（同上迁移）**：复核 `INDEPENDENT_REVIEW.json`、交付清单、频率解析与基线锚点后写 `FINAL_SHA256_MANIFEST.json`；目标已存在即 `FileExistsError`；`--check` 复用 build 的只读校验（28/28 + 交付清单），默认行为保持不变 | 既有 recheck 产物 → `FINAL_SHA256_MANIFEST.json`（immutable） |
| `ensembles/build_48_recovery_decisions.py` | 从**冻结隔离证据**派生 48 态恢复路径（零计算），只给路径与依据，不晋级 | 隔离证据 → 恢复路径表 |
| `ensembles/finalize_bounded_recovery_findings.py` | 对固定的本地来源发现做分类，**不把任何候选晋级** | 本地来源发现 → 分类结论 |
| `ensembles/finish_bounded_recovery_inventory.py` | 把固定清单里**未标注**的本地日志与归档成员一次性补全（只补登记，不改判定） | 固定清单 → 补全后的清单 |
| `ensembles/scan_bounded_recovery_sources.py` | 对 37 态**已列出的**来源族做一次有界本地扫描；只清点证据，绝不登记成员、绝不提交作业、绝不扩范围 | 来源族清单 → 证据清点 |
| `ensembles/scan_unindexed_recovery_logs.py` | 只读扫描**不在 strict 索引里**的生产系综原始作业日志，按冻结容差阶梯分类 | 原始日志 → 扫描结果 JSON |
| `ensembles/write_recovery_closeout.py` | 写出具体收口结论与**一份有界、未提交**的证据提案（提案 ≠ 授权） | 收口事实 → 收口报告 + 提案 |
| `analysis/build_cost_release.py` | 最终候选入口：调用唯一消费者后建拆分 rollup 与附录索引；**拒绝覆盖内容不同**的既有产物 | 结算批次 + 账本 → rollup + 附录索引 |
| `analysis/analyze_wp5_replay.py` | **WP5 v3 主动学习回放的事后分析**：回放本身由 `run_wp5_AB_replay.py` 产生，本脚本只读两套运行目录（`blind_replay`=历史 `knn_v1` 对照、`blind_replay_model_v2`=acquisition 接上执行模型），产出 `n_T → {tau_b, O_k, R_k}` 曲线（含 Jaccard）与获取策略检查，不重跑回放 | 两套回放目录 + 目标池 → `active_learning/wp5_v3/{replay_curves.csv,replay_budgets.csv,acquisition_check.csv,replay_index.json}` |
| `analysis/build_wp5_delta_learning.py` | **WP5 v3 Δ-learning：直接预测 vs 位移学习，在同一条件下比较**——direct 以 `S_Li` 为标签；shift 学配位位移 `S_Li − S_f` 再加回 `S_f`（注意位移不是裸的双态差，那个差本身就是 `S_Li`） | 冻结标签 + 特征 → `active_learning/wp5_v3/{delta_learning.csv,delta_learning_index.json}` |
| `analysis/build_wp5_uncertainty.py` | **WP5 v3 独立来源不确定性 + robust inversion + 决策指标**：取代冻结的三态表（后者用 `displacement.population_std_ev` 伸缩容差），把不确定性按独立来源分开估计并给出排序指标 | `blind_replay/target_pool_AB.csv` + 回放/标签 → `active_learning/wp5_v3/{independent_uncertainty_pairs.csv,independent_uncertainty_sources.csv,ranking_metrics.csv,uncertainty_index.json}` |

非 Python 的跟踪文件（第一列同样是 `<分类>/<文件名>`）：
`release/finalize_wp2.ps1`（一键收口链）、`jobs/supervise_pending.ps1`（无人值守监守）、
`jobs/watch_smpd.ps1`（轻量 smpd 看护）、`jobs/watch_supervisor.ps1`（监守看护：接住监守 `exit 3` 的信号）、
`ingest/wp1_audit_src.txt`（WP1 分段源码）、
`validation/commit_scopes.json`（t16 提交范围白名单分组 + 事故账本：`f2cd883` 的
`37 = 12 外来 + 25 自有（24 wp3 + 1 仓库骨架文档）`在这里被 pin 住，`check_commit_scope.py --self-audit` 复算）；
`README.md` 有两份，都是**生成物**（`scripts/production/build_script_index.py`）：
`scripts/production/SCRIPT_INDEX.md` 是按六分类的实现索引，`scripts/wp_production/README.md` 是兼容入口索引；
手写的流程说明（导数政策 / 收口链 / 队列纪律）在 `scripts/production/README.md`。
无人值守链的形状是**两个看护 + 一个监守**：`watch_smpd` 兜住 smpd 级联秒败，`watch_supervisor`
在「还有腿没算完、又没有活跃监守」时重新拉起监守，监守跑完队列后调 `run_to_closure.py --commit` 折入交付层。

**收口链只覆盖上表的一部分**：`finalize_wp2.ps1` 的步骤是 `emit_wp2.py` / `build_compute_provenance.py` / `build_state_identity_qc.py` / `build_anchor_condition_audit.py` / `build_wp2_sampling.py` / `build_li_motif_sampling_plan.py` / `build_wp2_ensemble_free_energies.py` / `build_wp2_closure.py` / `build_plan_compliance.py` / `build_wp2_cost_scenarios.py` / `build_pair_recheck_plan.py` / `make_physics_completion_figures.py` / `build_physics_completion_deliverables.py` / `verify_archive.py`。其余（`run_wp2_queue.py`、`run_wp2_production.py`、`run_wp2_extra.py`、`run_batch.py`、`run_method_audit.py`、`run_pair_recheck.py`、`emit_pair_recheck.py`、`archive_raw_outputs.py`、`screen_li_motifs.py`）**不是** `finalize_wp2.ps1` 的步骤，由无人值守链（`supervise_pending.ps1` → `run_to_closure.py`）或人工触发。

### 3.2 生成物文本规则（LF / 逐字节 / 易变字段 / 浮点）

由 `tests/test_generated_artefacts_lf.py` 钉住，五条都是踩过坑之后立的：

1. **生成的文本产物一律 LF**：builder 用 `newline="\n"`，CSV 用 `csv.DictWriter(..., lineterminator="\n")`
   （csv 默认是 CRLF）。`.gitattributes` 的 `* text=auto eol=lf` 会把工作树 CRLF 归一化成 LF 进 blob，
   于是「工作树 sha256 ≠ 克隆后 sha256」，而 `git status` 又看不到差异——t2 的 72 个源文件、
   WP3 pilot 的 `start.xyz`、wp3f 的 CSV/JSON 都是这个形态。确实需要二进制保留的目录用 `-text` 规则。
   **优先级**：生成文本默认 LF；**字节 pin 的证据目录例外**——用 `.gitattributes` 的 `-text`
   加上 `tests/test_generated_artefacts_lf.py` 的 `LF_EXEMPT_DIRS` 白名单（两侧必须**双向一致**，
   任一侧单独变化即 FAIL）；理由：把这类目录转 LF 等于重算并重核全部 pin，为风格规则重建证据链。
   `outputs/` 现存 **291 个**「工作树 CRLF、blob 已 LF」的历史产物（干净克隆不受影响），登记在
   `scripts/production/validation/lf_legacy_debt.txt`，测试按「只许缩小」盯住：新生成物不得再新增，
   清掉旧债时从清单删除即可。
   **blob 级口径要自带豁免**：非 `-text` 目录内 CRLF blob = **0**；另有 **37 个 CRLF blob 全部在**
   两个字节 pin 的 `-text` 目录内（`li_coordination` + `wp3_pilot_v1`，那是被 pin 的原始字节）。
   所以别用 `git ls-files --eol | grep -c i/crlf` 得到 37 就怀疑整条结论——测试会同时打印
   `blob_crlf_outside_pinned=0 blob_crlf_pinned=37`。债务清单是 `added_month <TAB> path` 两列，
   首列给出「首次进入 git 的月份」作为来源类别代理（当前 2026-09:139 / 2026-10:118 / 2026-11:34）。
   注：`.gitattributes` 里的 `binary` 等价于 `-text -diff -merge`（不只影响 diff）；需要原始字节
   保留时 `-text` 与 `binary` 都能达到目的，但同样必须在 `LF_EXEMPT_DIRS` 白名单里登记。
2. **`--check`/`--verify` 必须逐字节**：重建到内存、与磁盘字节比较，不一致给出行号并以非 0 退出；
   不允许"人工忽略"某个字段，也不允许用 `git status` 代替。
3. **易变字段用代码排除**：时间戳用 `SOURCE_DATE_EPOCH` 固定，或在比对时替换成占位符（wp3f 的
   `generated_utc` 就是这么做的）；排除逻辑必须写在代码里，不能靠人眼。pin 用产物 sha256，
   或去掉易变字段后的内容哈希。
4. **生成物里不得写裸 float repr，必须固定精度格式化**：写 CSV/JSON/MD 的浮点一律走显式格式
   （如 `%.9e` / `%.6f` / `round(x, n)` 后再格式化），**禁止**直接 `str(x)` / `f"{x}"` / `csv` 默认写出。
   原因：同一输入在不同解释器（或不同 C 运行库）上可能得到**差 1 ULP 的 double**，裸 repr 把这个
   差异写进产物，`--check` 就会跨环境假红——2026-11-26 的实例：`opt_evidence_calibration.csv` 的
   per-atom 复算在 3.12 与 3.10 上差最后一位（`…826` vs `…827`）。固定精度（9 位有效数字远粗于 ULP）
   让产物自己稳定；比较仍用原始 float，不影响判定。
5. **兜底才是「复算用生成时的解释器」**：第 4 条做不到时（第三方格式、无法改写的产物），才用
   「复算必须用仓库 `.venv`」作为环境约束；这是兜底，不是首选——把环境当契约远不如让产物自身稳定。

## 4. 收口链

`scripts/production/release/finalize_wp2.ps1` 一条命令跑完（旧路径 `scripts/wp_production/finalize_wp2.ps1` 是转发入口）：

anchors → emit-wp2 → generator → provenance → state-identity → anchor-condition → sampling → li-motif-plan → ensemble → closure → cost
→ recheck-plan → compliance → figures → mirror → site → freeze → clean-room → archive-verify → 各 `--check` → pytest。

`cost` / `recheck-plan` **必须**排在 `compliance` 之前：`build_plan_compliance.py` 的 §11 条目读
`cost/cost_scenario_acceptance.csv` + `cost/cost_scenario_index.json`，§5.1 条目读
`pair_evidence/targeted_recheck/job_plan.csv` + `recheck_results.csv`。顺序反了，它会读上一轮的状态，
同一轮里的 `--check` 就会报 `differs`（2026-10-11 四分子 20/20 时暴露）。

任一步非零即打印 `ABORT`，全绿才打印 `ALL GREEN`。日志重定向到 `work/_chainN.log`
（**不要**用 `Select-Object -First N` 接管道，会掐断链）。加 `-Commit` 才会提交。

> **折入前置（并发纪律）**：无人值守链收尾的 `run_to_closure.py` 在跑 `finalize_wp2.ps1` **之前**，先执行关键 pair 第二泛函靶向复核（`build_pair_recheck_plan.py` → `run_pair_recheck.py` → `emit_pair_recheck.py`），其中 `run_pair_recheck.py` **会起 ORCA**。因此折入只能在**没有任何 `orca.exe` 在跑**时执行，否则会与生产腿叠加、顶破「全机 2 个 ORCA 作业（各 4 核）」的上限；`finalize_wp2.ps1` 本身不含 ORCA 步骤。

## 5. 冻结与不可改

- `outputs/week2/SHA256SUMS`、`outputs/week3/SHA256SUMS`：只覆盖部分文件，**列表内的文件不可改**。
- `outputs/week37..week43` 不允许新增文件（生成器的 `--check` 会报 stray）。
- `outputs/physics_completion/**` 会被 `submission_sources()` 的 rglob 自动收进 week44 镜像。
- `README.md`、`docs/assets/data.js`、`docs/index.html` 是生成物，由生成器的 `--check` 复核。
- `outputs/_*/`（`_tools/`、`_weekNN_scratch/` 等）是历史试算暂存，被 `.gitignore` 忽略。

## 6. 行尾与编码

- `.gitattributes` 声明 `* text=auto eol=lf`：提交时归一化为 LF，检出按 LF。
- 生成器写文本必须显式 `newline=""`：`emit_wp2.py` 曾用默认换行在 Windows 上把生成物
  写成全 CRLF，产生噪声 diff 与告警。
- 工作区里仍有历史遗留的 CRLF 文本文件（多数是早期周次的 `outputs/**` 与 `src/**`）；
  仓库内的索引 blob 已是 LF，git 在下次 touch 时自动归一化，**不要**为统一行尾批量重写，
  否则会改动冻结产物的哈希。

## 7. 复现证据链落点

「派生数字能对回原始作业、且原始作业可被独立重算」这条主张的落点如下。只想要结论就读 CSV/JSON；
想独立取得并重算，走 §7.2、§7.3 的归档 + 核验两步。

### 7.1 入库的派生证据（在仓库内）

- `outputs/physics_completion/provenance/`
  - `job_archive_manifest.csv`：逐作业的原始文件清单与 sha256，以及从原始日志登记的关键值（能量 / 频率 / QC）。
  - `baseline_artifact_manifest.csv`：以方案基线提交 `d5217a1f` 的 **Git 对象**为时间边界，对当时已有关键派生产物逐字节计算
    sha256（不读今天的工作树冒充历史）；范围是根/配置/元数据关键文件与 gate1、phase2_p1a、week4-week7 的直属文件，
    嵌套原始作业树不在内。Git 对象取不到时只写 `unverifiable`，不猜哈希。
  - `derived_to_job_map.csv`：**派生值 → 作业 ID** 的映射（交付层每个数字该由哪个作业解释）。
  - `provenance_acceptance.csv`：证据链自检（缺文件 / 哈希不符 / 字段缺失）。
  - `provenance_index.json`：上述三者的机器可读索引；`provenance_summary.md` 是人读摘要。
  - `leg_reconciliation.csv`：**四分子 20 条腿的现场核对**——把「清单登记了哪些作业」与 `work/wp2prod/` 的磁盘事实对上；
    `duplicate_work_risk=true` 是唯一告警（磁盘上已有正常结束的原始输出、清单却没有 computed 作业行 = 重复计算的入口）。
    这条把方案第 1 步「提交前先核对正在运行 / 已完成未入库的作业」钉成可复核的检查。 **扫描范围提醒**：该表只扫 `work/wp2prod/<名>/<态>/`，对 `work/pilot/`、`work/pilot12/`、`work/audit/`、`work/recheck/` 里的同名单点**完全盲区**；`duplicate_work_risk=false` 只表示「wp2prod 现场内没有重复」，不等于「全机没有可复用的既有输出」。
- `outputs/physics_completion/pair_evidence/targeted_recheck/`
  - `recheck_results.csv`：第二泛函（S3/S4）靶向复核**原始层**结果，逐行带几何 sha256。
  - `job_plan.csv`、`selection_rule.json`、`selection_rule.md`：跑之前冻结的预注册层（对象、设定、几何来源、预算、选择规则）。
  - `acceptance.csv`、`recheck_pair_gaps.csv`：复核层验收与缺口登记。
  - 仓库内只有这些派生表，**没有原始 ORCA 输入/日志**。

### 7.2 仓库外的原始现场（不入库）

- 原始现场留在仓库外 `work/`：生产 `work/wp2prod/<NAME>/<STATE>/`、审计 `work/audit/`、
  靶向复核 `work/recheck/<record_id>/`（该 `<record_id>` 即 `recheck_results.csv` 的行标识）。
- `work/` 被 `.gitignore` 忽略，**永不入库**；它在交付里的替身是 §7.3 的确定性归档。

### 7.3 归档与「可重新解析」主张

- `archive_raw_outputs.py --build`：按 `job_archive_manifest.csv` 把登记的原始文件打成**确定性 zip 归档**，
  默认落在仓库外 `_compute_archive/`（附 `.index.csv` + `.README.md`）；`--check <zip>` 逐条复算 sha256。
  归档里**内嵌了建它时的那份 `_manifest/job_archive_manifest.csv`**：这份 zip 对应哪一版登记表由它自证，
  不靠猜（README 同时印出该登记表的 sha256 与行数）。
- `verify_archive.py --latest --ledger`：这是「归档可被重新解析」主张的核验器——拿归档里的原始日志，
  按**仓库口径**重算登记值，与 `job_archive_manifest.csv` 逐字段比对；`--ledger` 再用同一份归档重算交付账本
  `production_ledger.csv` 的数值列。缺条目 / sha256 不符 / 数值不符 → 退出码 1；`--limit N` 调试、
  `--strict` 把「算不出来」也算失败。开头先打一行 `[freshness]`：内嵌登记表与仓库当前那份同版即「新鲜」，
  不同版即「过期」。
- `--gate-when-complete` 是**结题门禁**（已进收口链）：只在队列 20/20 全 computed 时才动手——先重建归档，
  再要求它与当前登记表同版且逐字段核验 0 不符；队列没跑完时只打印一行提示、不算失败。
- 语义提示：生产在跑期间归档必然落后于 manifest，`verify_archive.py` 会报「登记晚于归档」的**预期漂移**；
  队列停掉后重建归档再核验才应回到 0 不符。所以门禁只在 20/20 时生效，针对的正是
  「拿着过期归档声称可复核」这种唯一不能容忍的情形；「归档能被重新解析」因此是**可执行、可复算**的断言，不是一句口号。

## 8. WP2 cheap 层的规范解释器（钉死 3.10）

WP2 的 cheap 层（`scripts/build_wp2_pool.py`、`scripts/run_wp2_pool_p0.py`）只支持**一个**解释器：

| 组件 | 版本 |
|---|---|
| Python | **3.10.11** |
| rdkit | **2026.09.1** |
| scipy | **1.15.3** |
| numpy | **2.2.6** |

**为什么必须钉死**：P0 几何由 RDKit ETKDG 嵌入生成，rdkit 换一个小版本就会改变嵌入结果，
进而改变 xTB 优化得到的几何与 P0 数值，与已提交的表**不再字节一致**。这是产物的可复现条件，不是偏好。

**`.venv`（Python 3.12）不受支持**，也不要把 scipy 装进 `.venv` 当替代路径：那样能得到「看起来一样」
的表，恰恰是最危险的失败。若将来确需变更，属版本化决定，且不得用于 WP2 产物生成。

**`.deps-wp2` 不是安装契约**：它是 `pip --target` 出来的依赖树，位于 git 仓库**之外**
（`<workspace>/.deps-wp2`），干净克隆里不存在。重建方式：

```powershell
pwsh ./scripts/bootstrap_wp2_env.ps1              # 校验 4 个 wheel 的 sha256 后重建
pwsh ./scripts/bootstrap_wp2_env.ps1 -VerifyOnly  # 只校验，不安装
$env:PYTHONPATH = '<workspace>/.deps-wp2'
```

脚本把 4 个 wheel 的 sha256 硬编码在自身里，并由 `tests/test_wp2_env_guard.py` 强制它与
`wp2_pool_manifest.json` 的 `runtime_environment.offline_wheels_sha256` 一致；任一不符即停、
打印 expected/actual，**什么都不安装**。脚本刻意保持 ASCII-only（Windows PowerShell 5.1
会把无 BOM 的 UTF-8 误读为 ANSI）。

**入口 fail-closed**：两个入口脚本在做任何事之前先比对解释器与 rdkit/numpy（P0 还要 scipy）版本，
不符则 `SystemExit` 并打印 bootstrap 指引。`run_wp2_pool_p0.py` 的 guard 排在
`import run_broad_pool_p0` **之前**，否则错误解释器会先死在 scipy 的裸 `ModuleNotFoundError` 上。
没有自动降级、没有 fallback。

## 9. 提交与验证约定（三条，2026-11-26 由实测事故提炼）

三条都是「本地看着对、共享分支上不成立」这一类失败。每条都附本仓的实测反例——它们不是流程洁癖，
而是三次真实事故的最小教训（`1f1a9c1`、`probe_root.txt`、`7f38175`/`f2cd883`）。

### 9.1 验证必须在**提交后状态**上再做一次；脚本与产物是同一个提交单元

- **规则**：`--check` 在工作树绿 **≠** HEAD 绿。改生成器时，**脚本与产物放进同一个提交**；
  `git commit` 之后**对 HEAD 状态再跑一次 `--check`**，才算收尾。
- **实测反例（t15，`1f1a9c1`）**：先在 `outputs/.../wp2_pool_manifest.json` 里加了字段、**漏了生成器**
  `scripts/build_wp2_pool.py`。工作树上 `--check` 退出 0（生成器新、manifest 也新，两边自洽），
  但在 HEAD 上重建只会得到**缺字段的 manifest**，与仓库那份比对失败 ⇒ **HEAD 是红的**。
  补齐提交 `e2c5a77` 后 HEAD 才绿。
- **为什么容易漏**：`--check` 比较的是「工作树 vs 内存重建」，工作树里两半都是新的——它**不可能**
  发现「旧产物 + 新脚本」这种组合，只有换到 HEAD 状态才暴露。
- **操作检查**：`git commit` 后立刻重跑 `--check`；或先 `git stash -u` / `git worktree add <tmp> HEAD`
  在干净检出上跑。任一方式红都不算收口。

### 9.2 探针/临时文件落 `_local/`（仓外），不要落仓库根

- **规则**：一次性探针、临时输出、调试脚本写到 `<workspace>/_local/`。它在 **git 仓库之外**
  （仓库内没有 `_local/`），所以不弄脏 `git status`、不触发布局契约测试、也不会被
  path-scoped 提交或别人的整索引提交卷走。
- **实测**：`E:\Claude Code\电解液溶剂-HB\_local` 存在，而 `电解液溶剂HB-Code\_local` **不存在**
  ⇒ 它是 **workspace 级**目录，不是仓库目录。
- **反例**：`probe_root.txt` 落在仓库根。代价是两层：①
  `tests/test_repo_layout.py::test_layout_doc_covers_every_top_level_entry` 要求**每个未被 gitignore
  的顶层条目**都登记进本骨架图（只有 `path.name.startswith(".")` 的豁免）⇒ 一个探针文件会直接把
  布局测试顶红，或迫使你往骨架图里登记垃圾条目；② 删除前必须核对绝对路径，多一步人为操作就多一次手误机会。
- **配套**：`_staging/` 也是仓外可写区，但它的用途是**中转**（review venv 写不进仓库子树时，
  先算到 `_staging` 再由 shell 拷回，见 `docs/68_generator_environment_and_known_gaps.md §2.1`）；
  **探针的默认落点仍是 `_local/`**。

### 9.3 `index.lock` 失败不是「重跑」信号——先核对，再用显式 pathspec 重试

- **规则**：遇到 `index.lock` / "may have crashed" 时，按顺序做三件事，**不要**立刻重跑：
  ① 确认自己的暂存内容是否完好（`git diff --cached --name-only`，与自己打算提交的清单逐项对齐）；
  ② 确认 HEAD 是否被别人推进、自己的改动是否已被别人的提交带走（`git log --oneline -3` +
  `git show --name-only <HEAD>`）；
  ③ 然后**带显式 pathspec** 重试：`git commit -F <msg> -- <paths>`，**不要**裸 `git commit`。
- **实测（t15）**：第一次提交因瞬态 lock 失败，同一时刻 HEAD 被别人推到 `7f38175`；核对后发现
  索引里还挂着**别人两条暂存路径**——若此时裸 `git commit`，那两条会被一起提交。
- **同类事故（t4）**：`git add` 之后、`commit` 之前，别人的整索引提交 `f2cd883` 把 t4 的 12 个文件
  一起带走（内容没错，但历史混在一起、提交信息里没有 t4 说明）。所以「add 与 commit 之间不留长窗口」，
  且**始终带 pathspec**。
- **通用推论**：提交**前后各跑一次** `git diff --cached --name-only`，与自己的文件清单不一致就停下核对，
  不要靠「应该没问题」。带反引号/特殊字符的多行提交说明走 `git commit -F <file>`——shell 会把反引号
  当命令替换，消息被吃出空洞（本仓 2026-11-26 有实例：内容无损，但说明残缺）。
- **共享文件的特例（2026-11-26 实测，本条自身就是例证）**：当目标文件里**已经有别人未提交的改动**时，
  `git commit -- <path>` 会把他的改动一起带走（path-scoped 只限定"哪些文件"，不限定"文件里的哪些行"）。
  正确做法：`git diff -- <path> > all.patch`，只取**自己那一段 hunk** 组成 `mine.patch`，
  `git apply --cached mine.patch` 把它单独塞进索引，确认 `git diff --cached` 只有自己那段后，
  **不带 pathspec** 地 `git commit`（提交索引），别人的工作树改动原样留下。
- **窗口不止在「add 与 commit 之间」——未暂存的工作树改动同样会被卷走（2026-11-26 实测）**：
  我在 `docs/65` 追加本节（**只在工作树、尚未 stage**）后，别人对同一文件执行
  `git commit -F <msg> -- <paths>`（paths 含 `docs/65`），**整份工作树文件**被提交 ⇒
  本节的 60 行进了他的提交 `feb9198`（内容无损，但提交信息里没有 t21 说明）。与 t4 的 `f2cd883`
  同族，区别是**被卷走的是未暂存改动**，不是索引内容。
  - **预防**：改共享文件前先 `git status --porcelain <file>`——**它不干净就是信号**（说明另有在飞的改动），
    此时要么等、要么按上一条只提交自己的 hunk；改完**立刻** stage+commit，不留空窗。
  - **事后核查**：`git log -1 -- <file>`、`git show HEAD:<file> | grep <自己的标记>`；确认内容在就直接登记，
    **不做 rebase/amend**（共享分支重排历史的风险大于收益，见 t4 裁决）。

## 10. CROSS-REPO 1.0（契约 v1.0.0，2026-12-18 新增）

- **统一根目录**：`docs/cross_repo_v1/`（契约、schema、审计报告、A_RELEASE）、
  `scripts/cross_repo_v1/`（export / validate / diff / make_synthetic 与公共模块）、
  `tests/cross_repo_v1/`（契约测试）、`outputs/cross_repo_v1/`（`export/` 正式只读包、
  `synthetic/` 最小合成包（标 SYNTHETIC）、`audits/` 审计输出）。
- 契约原始字节：`docs/cross_repo_v1/CROSS_REPO_CONTRACT_v1.md`（SHA256
  `cc4990709d5aa6f6b23bd37c324d58181f62f60e2012eba258261bfc58529942`）；schema：
  `docs/cross_repo_v1/schema/export_schema.json`；路径映射：`docs/cross_repo_v1/path_map.json`。
- 命令：`python -X utf8 scripts/cross_repo_v1/export.py --out outputs/cross_repo_v1/export`；
  `validate.py <pkg>`；`diff.py <old> <new>`；`make_synthetic.py --out outputs/cross_repo_v1/synthetic`。
  审计：`python -X utf8 scripts/cross_repo_v1/run_audits.py`（CR01–28 输出到
  `outputs/cross_repo_v1/audits/`）；脚本说明见 `scripts/cross_repo_v1/README.md`。
- 本目录只发布 A 侧电子态/计算来源的只读包；B 侧实验观测、折与模型由 B 自己维护。
  A 不修改 B 仓库、不改 main、不改写历史。

## 11. CROSS-REPO 1.1（v1.1 增量，2026-12-18 新增）

- 新根目录：`docs/cross_repo_v1_1/`（CR129–134 报告、增量发布说明、state）、
  `scripts/cross_repo_v1_1/`（Core 资格/选择规则/增量导出与校验）、`tests/cross_repo_v1_1/`、
  `outputs/cross_repo_v1_1/`（`metadata/` 首批元数据与阻塞表、`export/` 正式增量包）。
- v1.0 保持只读（`outputs/cross_repo_v1/export/`）；v1.1 只发布独立增量，B 按
  “原包→增量” 顺序读取，禁止原地覆盖；原包重演、严格重评、加入 2.4 三条轨道分开。
- 首批（本批）产物：`CORE_PROVENANCE.csv`、`METHOD_GEOMETRY_PAIRS.csv`、
  `QUANTITY_CLASSIFICATION.csv`、`CONTEXT_SELECTION.csv`、`QC_EXCLUSIONS.csv` 等；
  `docs/cross_repo_v1_1/CR129_134_REPORT.md`。脚本见 `scripts/cross_repo_v1_1/README.md`。

