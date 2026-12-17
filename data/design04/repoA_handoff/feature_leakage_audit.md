# Feature Leakage Audit（OPEN RESEARCH 2.1 WP1）

- 日期：2026-12-17；数据锚点：Repo B `617be6c`
- CORE239=239；W21-246=246；并集=360
- 身份：125 重合；4 个名称同义词；1 个 tautomer/SMILES 表示冲突；27 个 salt/ion pair + 1 个 neutral metal complex（均在 W21）

## 1. 目标列（绝不作特征）

- 所有 `target_*` 列（实验 ε、T、单位、frequency/evidence metadata）是标签/元数据，不得进入任何特征矩阵。
- `target_epsilon_measured` 是实验纯组分静态介电常数；它是 Repo B 的预测目标，不是分子描述符。
- 列清单：target_epsilon_T_K、target_epsilon_evidence_grade、target_epsilon_frequency_basis、target_epsilon_measured、target_epsilon_unit、target_state_evidence_path。

## 2. 上游生成审计（描述符是否使用目标 ε）

- **ORCA r2SCAN-3c 偶极/极化率/轨道**：由 ORCA 对中性分子气相计算；不读取实验 ε。分子几何来自 GFN2 优化（SP）或 ORCA 优化（Opt）；ε 仅作为标签合并进描述符表，不参与电子结构计算。
- **GFN2-xTB 轨道/IP/EA/Li 位移**：由 GFN2/ALPB 计算；ALPB 介质使用固定模型参数（gas/thf 7.58/benzaldehyde 18.0/water 80.4），**不是**该分子的实验 ε；不构成目标泄漏。但它们是条件/介质依赖描述符，使用时应与目标实验 ε 区分。
- **B3LYP/def2-SVP**：PySCF 历史层，用 GFN2 几何；不读取实验 ε。
- **结构/身份字段**：RDKit/来源元数据，不读取 ε。
- **选择偏倚（非特征泄漏）**：CORE239 是“phase-verified + 有可用 ε 标签”的分子集合；其成员资格与目标可用性相关，不是随机样本。W21-246 也包含 27 个 salt/ion pair、1 个 neutral metal complex 和 21 个 ionic_liquid_or_salt 家族。这些是样本/适用域问题，不是单列特征泄漏；但会影响泛化评估，必须报告。
- **排除的派生列**：本次 WP1 表未包含 `mu_sq_over_Vm`、`alpha_over_Vm`、`epsilon_band`、`association_class` 等可能使用摩尔体积/密度或 ε 元数据的列；若下游使用，需另做来源审计。
- **legality/EA 标签**：由 GFN2 EA 与阴离子 HOMO 派生，不是实验 ε 特征；但若用于预测还原稳定性/EA，它们与目标共享同一计算，属于标签‑特征耦合高风险；本阶段仅作审计标志，不作可靠预测特征。

## 3. 结论

- 本 WP1 的两张 microphysics 表中，没有任何电子结构描述符读取实验 ε；唯一的实验目标列已统一加 `target_` 前缀，禁止作为特征。
- 仍存在样本选择偏倚（CORE239 的 ε 可用性）与 salt/ion-pair 身份混合；下游 ML 评估应使用分组/留出协议并显式过滤 salt 或分层。
- 1 个 tautomer/SMILES 冲突（`OHLUUHNLEMFGTQ-UHFFFAOYSA-N`）在任何几何/电子态合并前必须解决质子化/微态问题。

