# DESIGN-04 MASTER PLAN — Physics-Sufficiency-Guided Multiproperty Inverse Design of Electrolyte Solvents

- 日期：2026-12-17；分支 `design04`（从 `design03` `0e048bc` 切出）。
- 研究身份：第二仓库 `LittleAlety/electrolyte-solvent-dielectric-ml` 首席研究员。
- 本阶段目标：从回顾性分析转向**物理模型创新 + 独立预测 + 实际材料设计**。
- 规则：不修改第一仓库；不伪造数据/文献/MD/实验；保留 DESIGN-03 全部负结果
  （D3-G3 FAIL、D3-G5 FAIL、D3-G8 NOT_ACHIEVED、历史 G2 FAIL、历史 G5/G6 NOT_ACHIEVED、
  CRAFT-ε 训练重叠、综合 risk_score 不可靠、区间未校准、黏度联合证据不足）。

## 0. 历史基准核验（2026-12-17）

| 仓库 | 分支/提交 | 状态 |
|---|---|---|
| Repo B（本仓库） | `main` = `3f45f34`；`design02` = `617be6c`；`design03` = `0e048bc`；`origin/design03` = `0e048bc` | 已 fetch 核验，无更新 |
| Repo A | 本地仓库 HEAD = `c21d441`（OPEN RESEARCH 2.2 round 2）；2.1 基准 `0fcac62` | 只读；未修改 |
| Repo A 交接 | `data/design04/repoA_handoff/`（复制自 Repo A 2.1 WP1 目录，含 360 身份并集、81 条描述符溯源、8 组适用域、handoff 2.1/2.2） | 只读副本；文件哈希见 `outputs/design04/provenance/` |

数据与代码审计：见 `DESIGN03_INDEPENDENT_AUDIT.md`（WP04A）。

## 1. 冻结数据与划分（本阶段不得改动）

| 数据 | 文件 | 规模 | 角色 |
|---|---|---|---|
| 混合介电 dev | `outputs/b750_completion/mixtures/mixture_cm_corrected.csv` | 2,278 点 / 13 DOI / 36 对 / 31 分子 | 模型拟合 / 校准（训练） |
| 混合介电独立测试 | `outputs/design01/independent_mixture_testset.csv` | 2,788 点 / 22 DOI / 83 对 / 205 组 / 59 分子 | 独立确认（**禁止用于拟合/选模**） |
| innov3 new | `outputs/innovation/innov3_new_mixtures/new_mixture_predictions.csv` | 294 点 / 6 DOI / 20 对 | 次要诊断（不并入确认集） |
| 冻结设计任务 | `outputs/design01/inverse_design_tasks.csv` | 1,737 基础任务（测试集）× 3 预算 = 5,211 行 | 设计任务（独立测试 DOI） |
| dev 设计任务 | 本阶段按同一规则构造（`scripts/design04/build_dev_tasks.py`） | dev 曲线上的任务 | 风险模型训练/校准（**独立于测试 DOI**） |
| 纯组分介电 | `data/dielectric_v04.csv` | 248 行 / 247 分子（246 在 union360） | 纯组分 ε 预测 |
| 纯组分黏度 | `data/viscosity_v02.csv` | 42,941 行 / 1,228 分子（193 在 union360） | 纯组分黏度预测 |
| 二元黏度 | `outputs/design02/binary_viscosity_candidates.csv` | 111,664 行 / 2,114 对 / 786 DOI | 混合黏度 / 联合设计 |
| 第一仓库身份并集 | `data/design04/repoA_handoff/cross_repo_identity_union.csv` | 360 条（239+246，重叠 125） | InChIKey join 主表 |
| 第一仓库描述符 | `data/design04/repoA_handoff/{core239_microphysics.csv, w21_246_microphysics.csv, descriptor_provenance.csv, descriptor_applicability_domain.csv}` | 239 + 246 / 81 条溯源 / 8 组域 | A0–A7 消融 |

分层定义（沿用 DESIGN-01/03）：water=任一组分为水；protic=无水的 HBD>0 体系；aprotic=无水无 HBD。
身份规则：过滤 salt/ion pair 与 neutral metal complex（或显式分层）；不合并 tautomer 冲突
`OHLUUHNLEMFGTQ-UHFFFAOYSA-N` 的几何/电子态。

## 2. 误差与不确定性的区分（本阶段强制）

| 类型 | 定义 | 处理 |
|---|---|---|
| 组成恢复误差 | \|x_rec − x*\| 或可行域边界偏移 | 隐式函数传播 + 边界/多解检查 |
| 物性目标误差 | \|ε(x_rec) − P*\|（相对容差） | 一阶 + 二阶传播、模型误差项 |
| 参数误差 | 纯组分 ε/黏度 δ | 高斯 + 真实残差 + 相关/偏置 |
| 模型结构误差 | 混合规则失配、非理想超额项 | 残差模型 + 模型分歧（不使用目标曲线） |
| 实验测量误差 | 曲线/端点测量噪声 | 仅在有重复测量/不确定度列时建模；否则明示未含 |
| 插值误差 | 曲线插值/离散网格 | PCHIP vs 单调性 / 网格敏感性 |
| 可行域边界效应 | x 约束 [0.10,0.90]、目标不可达 | 显式标记 UNREACHABLE / BOUNDARY |

**禁止**：用目标体系未测混合曲线、真实设计误差或未来信息构造风险特征；
用独立测试集调参/选模；把回顾性插值称为前瞻验证。

## 3. 工作包与第一/二/三批执行

| WP | 内容 | 主产物 | 批次 |
|---|---|---|---|
| 04A | DESIGN-03 独立审计 | `DESIGN03_INDEPENDENT_AUDIT.md` | 1 |
| 04B | 隐函数误差传播扩展 + 风险预测 | `INVERSE_DESIGN_ERROR_THEORY.md` | 1 |
| 04C | 非理想介电物理模型 M0–M8 | `NONIDEAL_DIELECTRIC_MODEL.md` | 1 |
| 04D | 黏度数据恢复与模型、联合预测 | `VISCOSITY_DATA_AND_MODEL_REPORT.md` | 1 |
| 04E | 最小实验信息与可靠区间/conformal | `UNCERTAINTY_CALIBRATION_REPORT.md` | 2 |
| 04F | 第一仓库微观物理信息接入与 A0–A7 消融 | `CROSS_REPO_ABLATION_REPORT.md` | 1 |
| 04G | 可调用多物性逆向设计程序 | `MULTIPROPERTY_DESIGN_REPORT.md` + `scripts/design04/multiproperty_design.py` | 2 |
| 04H | 针对性 MD 机制验证 | `MD_MECHANISM_VALIDATION.md`（HPC；若阻塞则 BLOCKED） | 2 |
| 04I | 冻结候选配方与独立验证 | `FROZEN_CANDIDATE_FORMULATIONS.csv` + `PROSPECTIVE_EXPERIMENT_PROTOCOL.md` | 3 |
| 04J | 理论整合、查新与论文成果 | `NOVELTY_AND_COMPETING_RESEARCH.md` + 总报告/测试 | 3 |

## 4. 预注册验收标准（在查看确认集结果前冻结）

以下门槛按"开发集（dev）拟合/选模 → 独立测试集（22 DOI）确认"执行；不得事后降低。

| 门 | 内容 | 数值判据 | 判定规则 |
|---|---|---|---|
| **D4-G0** | 数据与代码审计 | 独立重算 ≥10 个 DESIGN-03 关键数字全部在容差内；既有 33 测试通过；无测试集泄漏/无伪造；数据哈希一致 | 全部满足 PASS；≤2 项不一致 PARTIAL；否则 FAIL |
| **D4-G1** | 真实误差传播模型独立预测价值 | 测试任务上：预测不确定性（含真实残差/偏差/二阶项）与真实 \|Δx\| 的 Spearman ρ ≥ 0.50；名义 80% 区间覆盖率 ∈ [0.70, 0.90]；CRPS 相对一阶高斯基线改善 ≥ 10% | 3/3 PASS；2/3 PARTIAL；否则 FAIL |
| **D4-G2** | 非理想介电模型超越公平强基线 | dev 上选最强基线 M0–M5；在独立测试集（全部/分层）上，至少一个预注册非理想模型（M6/M7/M8）**整体 RMSE 相对降低 ≥10% 且 protic 分层也 ≥10%**，配对 DOI-cluster bootstrap 95% CI 不跨 0；纯组分极限/对称性/量纲检查通过 | 满足 PASS；仅一个分层/方向满足且 CI 不跨 0 PARTIAL；否则 FAIL |
| **D4-G3** | 设计风险概率校准 | dev 训练 → 测试任务：Brier ≤ 0.20、ECE ≤ 0.10、校准斜率 ∈ [0.7, 1.3]（或截距 95% CI 含 0）；同时报告 D3-G3 原门槛（覆盖 ≥50% 命中 ≥90%）结果，未达则仍记 FAIL | 3/3 PASS；2/3 PARTIAL；否则 FAIL |
| **D4-G4** | 黏度 + 介电联合独立验证 | 严格匹配体系（**同 DOI/pair/T**，Tier A：同 x 实测；Tier B：同 DOI/pair/T 内 x 插值并标注）≥ **30 个不同体系**；留出体系上 log-黏度 MAE ≤ 0.20，且联合命中率 ≥ 0.60；分别报告 Tier A/B/C | 全部 PASS；≥10 体系且一项目标达标 PARTIAL；否则 FAIL |
| **D4-G5** | 第一仓库描述符独立价值 | 纯组分 ε（246 分子）与黏度（193 分子）上，按 scaffold/family 分组留出，A6 相对 A0 的 MAE 降低 ≥10% 且 95% CI 不跨 0；salt/complex/非法 Li 态按审计规则处理 | 两个任务均达标 PASS；一个达标 PARTIAL；否则 FAIL |
| **D4-G6** | 可调用多物性逆向设计程序 | CLI + Python API 端到端运行；输入 ε 目标/黏度上限/T/组成约束/风险容忍度；输出候选、组成区间、联合命中概率、可行域、来源、适用域、缺失信息、下一实验；自动化测试通过；至少一个输入产生 ≥1 个可验证候选 | 全部 PASS；程序运行但候选验证不足 PARTIAL；否则 FAIL |
| **D4-G7** | 冻结可检验候选配方 | 冻结 3–5 个二元候选（≥2 个化学体系），字段完整（身份/组成/T/物性目标/容差/模型版本/预测区间/判定门槛/实验方案）；完成文献已有配方审计 | 3–5 个且 ≥2 体系 PASS；1–2 个 PARTIAL；否则 FAIL |
| **D4-G8** | 真实前瞻/独立实验验证 | 依据冻结协议获得**前瞻新实验**或**冻结后获取的独立实验数据**（证据等级 1–2），命中预注册门槛 | 有 PASS；只有前瞻方案/无数据 NOT_ACHIEVED；模拟/回顾性最多 PARTIAL 且不得写成实验验证 |
| **D4-G9** | 理论创新与竞争研究审计 | 真实文献查新（≥12 个一手来源，含 CRAFT-ε、Lichtenecker/Looyenga/CM、Kirkwood–Fröhlich、Redlich–Kister、实验设计/主动学习、conformal、多物性电解液设计）；明确列出真正新增内容、与已有公式的区别、可证伪条件 | 满足 PASS；不完整 PARTIAL；否则 FAIL |

**历史门槛不变**：D3-G3 FAIL、D3-G5 FAIL、D3-G8 NOT_ACHIEVED、历史 G2 FAIL、历史 G5/G6
NOT_ACHIEVED 继续保留；本阶段任何新指标都不能改写它们。

## 5. 预先声明的假设

见 `DESIGN04_HYPOTHESIS_REGISTER.md`（H401–H410，与上述门对应；允许 FAIL/PARTIAL/
NOT_IDENTIFIABLE/BLOCKED）。

## 6. 统计标准（所有 WP 适用）

- 分组留出：DOI / 分子对 / 化学家族（scaffold）三层至少一层独立；不得随机按点划分。
- 区间：DOI-cluster bootstrap（≥2,000 次，固定种子）；报告效应量 + 95% CI + 有效样本量。
- 多重比较：每个 WP 的预注册主指标只 1–2 个；其余为探索性并明确标注，不做"挑显著"。
- 校准：Brier、ECE（10 分箱或自适应）、校准斜率/截距、风险—覆盖曲线、固定覆盖率命中、
  固定命中率覆盖率；**不得用"覆盖率很高但区间过宽"当作成功**。
- 预测区间 vs 设计命中概率分开报告；两者不得混用。
- 保留负结果、困难体系、UNREACHABLE/BOUNDARY 与 BLOCKED；不删除 hard systems。
- 随机种子：主种子 20261217；逐任务种子用 SHA-256 派生（跨进程确定）。
- 复现：脚本、输出、哈希、测试；所有关键数字可从原始数据重生成。

## 7. 目录与交付

- 文档：`docs/design04/`（本计划、假设登记、审计、理论、模型、黏度、校准、跨仓库、多物性、
  MD、候选协议、查新、门状态、负结果、完成报告）。
- 脚本：`scripts/design04/`；输出：`outputs/design04/`（按 WP 分子目录 + provenance/）；
  测试：`tests/test_design04*.py`；图：`docs/design04/figures/` 或 `outputs/design04/figures/`。
- 提交：仅 `design04` 分支；不合并 main；不修改第一仓库。

## 8. 诚实边界（预先声明）

- 不保证 D4-G1/G2/G4/G5/G7/G8 成功；FAIL/PARTIAL/NOT_ACHIEVED 一律保留。
- 无新实验时，D4-G8 只能 NOT_ACHIEVED（交付可执行实验方案 + 冻结预测）。
- MD 若因 HPC/力场/时间阻塞，记录具体阻塞原因，不用探索性未收敛轨迹冒充验证。
- 第一仓库描述符若冗余或无增益，必须报告物理原因并反馈。
- 回顾性盲测/独立 DOI 测试不能称为前瞻实验验证。


## 9. 执行状态（2026-12-17；不改变上方冻结标准）

- WP04A–WP04J 均已执行并交付；**D4-G0 PARTIAL、G1 PARTIAL、G2 FAIL、G3 PARTIAL、
  G4 PARTIAL、G5 FAIL、G6 PASS、G7 PASS、G8 NOT_ACHIEVED、G9 PASS**。
- WP04H 为 BLOCKED（环境缺极化力场/am1bcc；未运行新 MD）。
- 历史负结果全部保留；详见 `DESIGN04_COMPLETION_REPORT.md`、`DESIGN04_GATE_STATUS.csv`。
