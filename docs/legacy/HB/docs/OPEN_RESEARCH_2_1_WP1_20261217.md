# OPEN RESEARCH 2.1 / WP1 报告：跨仓库分子身份、描述符与证据体系重建

- 日期：2026-12-17
- 问题归属：**跨仓库接口（P0）**
- 基线：Repo A `3d27995`；Repo B 只读锚点 `617be6c`；零新计算
- 脚本：`scripts/production/analysis/build_open_research_2_1_wp1_identity.py`
- 输出：`outputs/physics_completion/open_research_2_1/wp1_20261217/`

## 1. 必须产出（已生成）

| 文件 | 内容 |
|---|---|
| `core239_microphysics.csv` | CORE239 分子表（239 行；身份 + ORCA/GFN2/B3LYP 电子结构 + target ε 标签） |
| `w21_246_microphysics.csv` | W21-246 分子表（246 行；身份 + 结构/GFN2 轨道/IP/EA/Li 位移 + target ε） |
| `cross_repo_identity_union.csv` | CORE239 ∪ W21-246 **360** 条记录 |
| `descriptor_provenance.csv` | 81 条描述符 provenance（定义/单位/态/方法/环境/来源/泄漏类） |
| `descriptor_applicability_domain.csv` | 8 组描述符的适用域/禁用/失效/证据等级 |
| `identity_conflicts.csv` | 33 条身份/组成注意事项 |
| `feature_leakage_audit.md` | 目标泄漏与选择偏倚审计 |
| `CROSS_REPO_HANDOFF_2_1.md` | 给 Repo B 的 2.1 接口说明 |

## 2. 身份核验结果

- **CORE239 ∩ W21-246 = 125**；并集 **360**，与历史报告一致。
- 360 条记录的 `MolToInchiKey(RDKit canonical SMILES) == inchikey`：**360/360**。
- 125 个重合分子：形式电荷全部一致；4 个名称同义词（如 `1-Heptanol` vs `heptan-1-ol`），
  1 个 **tautomer/SMILES 表示冲突**（`OHLUUHNLEMFGTQ-UHFFFAOYSA-N`：
  `CNC(C)=O` vs `CN=C(C)O`），InChIKey 相同但质子/微态表示不同。
- W21 含 **27 个 salt/ion pair**（dot SMILES、含 +/− 或酸碱多组分）和 **1 个 neutral metal
  complex disconnected**（Iron pentacarbonyl，`[C]=O.[C]=O...Fe`，不是盐）；CORE239 无多组分。
- union 身份分类：neutral **332**、salt_or_ion_pair **27**、neutral_complex_disconnected **1**。
- 重要：`name` 不能当唯一键；tautomer 冲突未解决前不能合并其几何/电子态；
  salt/ion pair 与中性单分子必须分开。

## 3. 描述符与 provenance

- **CORE239**：ORCA r2SCAN-3c（GFN2 几何 SP 与 ORCA opt）偶极/极化率/HOMO/LUMO/gap；
  GFN2-xTB 偶极/极化率/HOMO/LUMO/gap；B3LYP/def2-SVP 历史层；以及 `target_*` ε 标签。
  - **ORCA gap 为 WP2A 从 `job.out` 重解析值**；不是旧的 `homo_lumo_gap_ev_v7`（那是 GFN2 gap）。
- **W21-246**：结构/家族/给体/可旋转键/构象数；GFN2 gas/water 的 free/Li 轨道；
  GFN2 垂直 dSCF IP/EA；`D_orb`/`D_IP`；环境响应幅度；GFN2 legality 标志；
  `target_*` ε 标签。含 salt/ion pair 与 neutral metal complex 标志。
- provenance 逐列记录：物理定义、单位、电子态、方法、环境、几何来源、源文件、
  生成器、是否使用实验目标、泄漏类别。共 81 条。
- 适用域按 8 组定义：身份、CORE ORCA、CORE GFN2/B3LYP、W21 轨道、W21 氧化还原、
  W21 legality、目标列、结构/QC 元数据；逐组给出允许/禁用/失效/验证状态/等级。

## 4. 目标泄漏审计（摘要，详见 `feature_leakage_audit.md`）

- **所有 `target_*` 列（实验 ε、温度、单位、frequency/evidence metadata）绝不作为特征**；
  在表中已统一加 `target_` 前缀。
- **电子结构描述符不读取实验 ε**：
  - ORCA/GFN2/B3LYP 描述符由电子结构计算得到；ε 只作为标签合并。
  - GFN2/ALPB 的介质使用固定模型参数（thf 7.58/benzaldehyde 18.0/water 80.4），
    不是该分子的实验 ε；是条件/介质描述符，使用时应与目标实验 ε 区分。
  - 结构/身份字段由 RDKit/来源元数据得到，不读取 ε。
- **选择偏倚（非单列特征泄漏）**：CORE239 是 phase-verified 且有 ε 标签的分子集合；
  成员资格与目标可用性相关，不是随机样本；W21 含 27 salt + 1 metal complex。
  下游应使用分组/留出与身份过滤。
- **排除的派生列**：未包含 `mu_sq_over_Vm`、`alpha_over_Vm`、`epsilon_band`、
  `association_class` 等可能使用摩尔体积/密度或 ε 元数据的列；如需使用，另做来源审计。
- **legality/EA 标签**：由 GFN2 计算派生；相对实验 ε 不是特征泄漏，但若预测还原稳定性/
  EA 则与目标共享同一计算，属于标签–特征耦合高风险；本阶段仅作审计标志，不作可靠预测特征。

## 5. 诚实边界

- 本 WP1 只做身份/描述符/provenance/泄漏审计；不产生新的物理机制结论，也不启动计算。
- 360 并集不是随机样本；CORE239 与 W21-246 的化学空间/方法覆盖不同；不可把并集当
  “完整化学空间”。
- `gfn2_state_legal_gas`/`gfn2_EA_*` 仍为 D/不可靠（沿用 WP2C）；不得在此表中当作
  独立验证过的还原轴描述符。
- W21 结构/QC 元数据（family、tags、status 等）不是电子结构物理量；只能用于分层/QC。
- 未改写历史负结果；Repo B 未被修改。

## 6. 下一步

- **WP2**：用本表研究“静态量高度相关但差分响应不相关”的方差/协方差机制；
  明确区分 Batt-P30K、RX-392、CORE239、W21-246、WPB 的不同定义，不混合显著性比较。
- **WP4/WP5**：复用严格系综数据与 OR-P5 效应量；先做参考构象分解与功效/独立设计。
- **WP3**：Li 配位响应为什么远大于 free：先用零新计算比较总电荷/极化/配位几何/距离，
  再设计最小区分性计算。
