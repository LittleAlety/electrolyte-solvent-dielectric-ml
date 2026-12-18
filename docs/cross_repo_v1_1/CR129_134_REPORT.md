# CROSS-REPO 1.1A 批次 A1（CR129–134，零新量化）

- 日期：2026-12-18；分支 `research/cross-repo-1.1a`（从 `research/cross-repo-1a` 末端
  `619844a` 建立）；父包 v1.0 保持只读（release `23149a3`，manifest SHA
  `6fde87c3...`）。
- 输出：`outputs/cross_repo_v1_1/metadata/`；脚本
  `scripts/cross_repo_v1_1/build_v1_1_metadata.py`；本批**零新量化**。

## CR129 — 17 个 Core 字段资格表

- **Core 17 = B 的 A1_ALL**：GFN2 5（dipole, polarizability, HOMO, LUMO, gap）、
  B3LYP 2（dipole, gap）、ORCA SP 5、ORCA Opt 5。没有把 legacy A6 或 Li 资格用于 Core。
- 逐项追溯（`CORE_PROVENANCE.csv`）：
  - GFN2-xTB（GFN2 几何，B100/WP2A，xTB 6.7.1pre）；
  - B3LYP/def2-SVP（PySCF，GFN2 几何，B100）；
  - ORCA r2SCAN-3c/def2-mTZVPP **SP**（ORCA 6.1.1，GFN2 几何，B700 描述符 + WP2A 重解析）；
  - ORCA r2SCAN-3c/def2-mTZVPP **Opt**（ORCA 6.1.1，ORCA opt 几何，B700 opt）。
  方法来自 provenance/观测的 `method/basis/software_version`，不是从字段名猜。
- 可用分母（`CORE_AVAILABILITY.csv`）：
  - 17 列中，除 GFN2 polarizability（213/239）与 B3LYP dipole/gap（234/239）外，
    其余 13 列均 **238/239**（缺 1 = NMA 互变异构隔离）。
  - **共同可用（全 17 列）= 210**，清单 `CORE_COMMON_AVAILABLE.csv`（210 行）。
  - 每个缺失分子的 ID 已在 `CORE_AVAILABILITY.csv.missing_molecule_ids` 列出。
- **Core ∩ B0 重叠 = 0**（`CORE_B0_OVERLAP.csv`）：B0 的结构列（A0_NUM 15 + family one-hot）
  均为 RDKit 结构/元数据，与 17 个电子结构列无同名列；B0 结构块见 B
  `scripts/design04/cross_repo_ablation.py`。
- **代数冗余（`CORE_ALGEBRAIC_REDUNDANCY.csv`）**：gap = LUMO − HOMO 在 GFN2 / ORCA SP /
  ORCA Opt 各 238 个分子上 **残差 0.0（IDENTITY_VERIFIED）**；B3LYP 只导出 gap、无 HOMO/LUMO，
  在导出内不可核验（NOT_TESTABLE_IN_EXPORT）。

## CR130 — 重复 / 多微态 / 多环境 / 跨构象

- `DUPLICATE_AUDIT_legal_eligible_true.csv`：按 (standard_inchikey, feature_id) 分组：
  6,975 个合法 QC-A 组，**多行 0、多微态 0、多环境 0、跨构象 0**；`all_rows_non_null` 同样全 0。
  → 没有重复/多状态/多环境/跨构象的合法行；但这不等于"未来安全"。
- `NMA_AUDIT.csv`：N-甲基乙酰胺 2 微态（`CNC(C)=O` / `CN=C(C)O`）；46 个特征行全部
  eligible=false（45 QC-B 冲突隔离 + 1 missing）；parent_smiles 保留 `CNC(C)=O`；未合并。
- `UNRESOLVED_IDENTITY_AUDIT.csv`：PS/SN/THTO/ES 仅简称、无结构；每行 8 个 A23 特征、
  eligible=0、source map 标 `a23_only_unresolved_structure`；不按简称合并。
- `STRICT_SELECTION_IMPACT.csv`：旧平均/严格选择可能受影响的键：
  NMA（旧 union canonical SMILES 混用；严格拆分 2 微态）、PS/SN/THTO/ES（未在 union，隔离）、
  4 个 name synonym（同一身份，无需平均）、4 组前缀碰撞（不同 full InChIKey，不是重复）。

## CR131 — DEC/EA、A23 列数、几何哈希、极化率覆盖

- `DEC_EA_TRACE.csv`：DEC（diethyl carbonate）A GFN2 0.506 D；EA（ethyl acetate）A GFN2
  2.254 D；DMC 0.579、AN 3.852 对照一致。审计线索 **DEC 0.852 D / EA 2.557 D** 在 A 当前表、
  v1.0 导出、B D04/D05 快照、B 1B 返回中均未找到 → **UNTRACED**；不平均、不填造。
- `A23_COLUMN_TRACE.csv`：A23 当前 15 列；A git 历史 15 列；无 23/27 列版本 → **UNTRACED**。
- `GEOMETRY_HASH_AUDIT.csv`：geometry_sha256 仅 **STRICT-48**（192 obs，48 状态 × 4 特征）有；
  CORE 4063、W21 7134、A23 184 观测的几何哈希为 null（历史处理表无逐分子几何文件）；
  不伪造哈希。
- `POLAR_COVERAGE_AUDIT.csv`：GFN2 极化率 missing 26/239；ORCA SP 与 ORCA Opt 0/239；
  26 缺失全部属于 GFN2（与 ORCA 覆盖无关）。
- `BLOCKERS.csv`：9 条（A23 23/27、DEC/EA 0.852/2.557、raw xTB Li Mulliken、几何哈希、
  A23-only 结构、NMA、L6/L8 覆盖、2.4 显式水壳层范围、2.5 不入 1.1 包）。

## CR132 — 方法×几何配对表

- `METHOD_GEOMETRY_PAIRS.csv`：23 行（C1–C5 对比 + 4 个缺失交叉格）：
  - C1 同几何（GFN2 几何）：GFN2 vs ORCA SP（5 性质）；
  - C2 同几何：B3LYP vs ORCA SP（dipole, gap）；
  - C3 同几何：GFN2 vs B3LYP（dipole, gap）；
  - C4 同方法（r2SCAN-3c）跨几何：ORCA SP（GFN2 几何）vs ORCA Opt（ORCA 几何）（5 性质）；
  - C5 联合差异：GFN2@GFN2geom vs ORCA-OPT@ORCAopt（只能报联合差异）；
  - 缺失格：GFN2@ORCA geom、B3LYP@ORCA geom、B3LYP polarizability/HOMO/LUMO（n_common=0），
    不得分离方法/几何。
- `QUANTITY_CLASSIFICATION.csv`：原始量（dipole、polarizability、HOMO、LUMO、A23 S_f/S_Li/
  D_electronic、ens g_min/g_ensemble）与派生量（gap、D_orb、D_IP、environment_amp、D_coord、
  D_thermal、D_ens、D_coord_positive、lowering、weight_sum、flags）分开，给 B 独立比较清单。

## CR133 — primary→min 与 min→ensemble

- `ENSEMBLE_BOUNDARY_AUDIT.csv`：
  - A23：12 main（真实 ensemble D_ens） + 11 extension（source D_ens=0 构造零）。
    v1.0 导出把 7 个已解析 extension 的 D_ens/D_coord/D_coord_positive 标 constructed（21 obs）；
    4 个 A23-only extension 因结构未解析被隔离（其 source D_ens 同为 0，但未作为测量）；
    合计 **11 个构造零分子**、**12 个真实系综**。D_coord_single（primary→min）保留。
  - STRICT-48：48 状态 = 12 分子 × 4 态；温度全部 **298.15 K**；weight_sum 全部 1.000000000000；
    pool_limited=true 23/48；acceptance=accepted 48/48。
  - 覆盖：STRICT 12/360 = **3.33%**，A23 23/360 = **6.39%**；B 的 L6 主面板覆盖
    3/87 ε、3/58 η（B RETURN_TO_A RTA-005）→ **不得以 3/87 覆盖推断全体**。
  - 异常 Li（62 零给体）、解离（2）、STAB 失败（2.4 的 AN/DME）、pool_limited 与溶剂参数
    使用（`SOLVENT_PARAMETER_USAGE.csv`：ALPB 7.58/18.0/80.4 与 SMD 均不是实验 ε）分开记录。
- 规则：`D_coord_single = D_electronic + D_thermal`（primary→min）；
  `D_ens = D_coord_single − D_coord`（min→ensemble）；`D_coord = S_Li − S_f`。

## CR134 — 选择规则冻结与首批交付

- `CONTEXT_SELECTION.csv`（11,573 行；规则版本 `v1.1-selection-1.0`）：
  **KEEP 6,975、REVIEW 131、EXCLUDE 4,467**；同一 (molecule, microstate, feature) 多个 KEEP
  = **0**（`CONTEXT_CONFLICTS.csv` 空）；KEEP 仅限唯一合法 QC-A 且值非空。
  - Core：KEEP 4,013 / EXCLUDE 50（NMA 17 + 缺失 33）；
  - neutral_environment：KEEP 1,519 / EXCLUDE 203；
  - li_coordination：KEEP 1,395 / EXCLUDE 2,295（零给体/非中性/缺失）；
  - negative_control：EXCLUDE 1,722；ensemble_state：KEEP 48（M 态）/ EXCLUDE 144（非目标态）；
  - a23_exploratory：REVIEW 131 / EXCLUDE 53。
- `QC_EXCLUSIONS.csv`：4,598 行逐条（4,467 EXCLUDE + 131 REVIEW；action、qc_grade、reason、rule_version）。
- 首批交付：`CORE_PROVENANCE.csv`、`METHOD_GEOMETRY_PAIRS.csv`、`QUANTITY_CLASSIFICATION.csv`、
  `CONTEXT_SELECTION.csv`、`QC_EXCLUSIONS.csv`、`CORE_AVAILABILITY.csv`、
  `CORE_COMMON_AVAILABLE.csv`、`CORE_B0_OVERLAP.csv`、`CORE_ALGEBRAIC_REDUNDANCY.csv`、
  `DUPLICATE_AUDIT_*`、`NMA_AUDIT.csv`、`UNRESOLVED_IDENTITY_AUDIT.csv`、
  `STRICT_SELECTION_IMPACT.csv`、`DEC_EA_TRACE.csv`、`A23_COLUMN_TRACE.csv`、
  `GEOMETRY_HASH_AUDIT.csv`、`POLAR_COVERAGE_AUDIT.csv`、`ENSEMBLE_BOUNDARY_AUDIT.csv`、
  `SOLVENT_PARAMETER_USAGE.csv`、`BLOCKERS.csv`。
- 自由选择：以上规则只依赖 A 的物理准入与 v1.0 冻结字段，不依赖 B 标签/成绩。
