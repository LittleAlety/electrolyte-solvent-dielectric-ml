# CR09–18 分子身份（CROSS-REPO 1.0 / A 侧）

- 日期：2026-12-18；输出：`outputs/cross_repo_v1/audits/`、`outputs/cross_repo_v1/export/`。
- 规则：以 **InChIKey** 为身份键；`name`/SMILES 不单独当唯一键；母体与微态分开；
  盐/配合物不自动去盐；互变异构冲突不合并几何/电子态。

## CR09 239 / 246 / 125 / 360 与母体/微态

- CORE239 = **239**；W21-246 = **246**；交集 = **125**；并集 = **360**（239+246−125）。
- 360 个 full standard InChIKey 全部唯一；RDKit 重算：**360/360** `MolToInchiKey(canonical SMILES)`
  与记录 InChIKey 一致，**360/360** canonical SMILES 往返一致（RDKit 版本见 `STRUCTURE_SNAPSHOT.csv`）。
- 连通性前 14 字符（InChIKey 第一块）唯一数 = **356**；4 组前缀碰撞：
  cis/trans-1,2-二氯乙烯、1-苯基-1-丙烯（E vs 未指定）、d-/dl-柠檬烯、cis-/trans-3-己烯。
  这是立体化学/结构差异，**不是重复记录**；本导出以 full InChIKey 作为 `molecule_id` 的身份键
  （360 个母体记录），并在 MICROSTATES 中保留立体/电子态差异。
- 导出：`MOLECULE_IDENTITY_MASTER` **364** 行 = 360 union 母体 + 4 个 A23-only（结构未解析）；
  `MICROSTATES` **401** 行 = 360 基础微态 + 1（NMA 互变异构拆成 2 个）+ 4（A23-only）
  + 36（STRICT-48 的 12 分子 × 3 个额外电子/配位态）。
- 结论：母体数 **364**（含 4 个未解析 A23-only；360 union 内为 360），微态数 **401**；
  不再把 48 个 STRICT-48 状态当作 48 个分子。

## CR10 盐、金属配合物、别名、重复

- `identity_class`：neutral 332、salt_or_ion_pair **27**、neutral_complex_disconnected **1**
  （Iron pentacarbonyl；W21）；CORE239 全部中性单分子。
- 别名：**4** 个 name synonym（同一 InChIKey、同一 SMILES，CORE/W21 名称不同）；已记录为
  alias，不产生重复分子。
- 重复检查：name 重复 0；canonical SMILES 重复 0；full InChIKey 重复 0；前缀碰撞 4（见上，非重复）。
- 盐/配合物在 out 导出中保留为独立实体与负对照（QC-C），不进入中性单分子主特征。
- 冲突报告：`CONFLICTS.csv`（27 salt + 1 complex + 4 alias + 1 tautomer + 62 invalid Li
  + 4 unresolved A23-only + 1 DEC/EA value conflict = 100 行）；人工复核入口见 `MANUAL_REVIEW.csv`。

## CR11 原始/规范结构与软件版本

- `STRUCTURE_SNAPSHOT.csv`：360 union 行含 CORE239 原始 SMILES、W21 原始 SMILES、union canonical
  SMILES、RDKit canonical SMILES、RDKit InChIKey、匹配标志、立体状态、identity_class、RDKit 版本；
  4 个 A23-only 行填入 empty 并标 `unresolved_structure`。
- 软件版本：RDKit 见快照；GFN2-xTB 6.7.1pre（B W23/W24/legality/B100 表）；ORCA 6.1.1
  （CORE ORCA SP/Opt、A23、STRICT-48）；PySCF（B B3LYP 历史层）。在
  `COMPUTATIONAL_OBSERVATIONS.csv` 的 `software_version` 逐条记录。
- 几何哈希：STRICT-48 观测从 `production_ensemble_structures.csv` 带 `final_geometry_sha256`；
  CORE/W21/A23 源表未携带几何文件 → `geometry_sha256=null`（原因写在 `reason`/`manifest`），
  不伪造哈希；A23/STRICT 的 3D 几何由各自协议（AnFreq/ensemble）生成。

## CR12 N-甲基乙酰胺（CORE239 vs W21）

- `OHLUUHNLEMFGTQ-UHFFFAOYSA-N`：CORE239 SMILES `CNC(C)=O`（酰胺） vs W21 SMILES `CN=C(C)O`
  （亚胺酸互变异构）；同一 standard InChIKey，但显式连接/质子位置不同。
- 处理：**禁止**按标准键直接拼几何/电子态；分子记录保留为实验母体（parent_smiles=`CNC(C)=O`）；
  MICROSTATES 建两个微态（`MS-OHLU...-01` 酰胺、`-02` 亚胺酸）；所有电子态特征
  （core/w21）在导出中 **null + QC-B + eligible=false**（missing_reason=`tautomer_conflict_unresolved`）。
  CORE239 的 core 特征 → -01；W21 的 w21 特征 → -02；不合并。
- `MANUAL_REVIEW.csv` REV-01；`CONFLICTS.csv` tautomer_conflict。

## CR13 冲突双身份/人工核验入口

- `MANUAL_REVIEW.csv`：NMA 冲突、4 个 A23-only 结构未解析、DEC/EA 0.852/2.557 值冲突、
  n-Hexane/Ethylcyclobutane 负 Li 态、A23 23/27 列版本问题。

## CR14 A23 23 条逐条映射

- `A23_MAP.csv`：23 行 → 19 个映射到 360 union（main 12 + extension 7），4 个 A23-only
  （PS、SN、THTO、ES）无结构 → `unresolved_structure`，所有 A23 特征 null/QC-B/eligible=false。
- 4 个 A23-only 也进入 identity master/microstates（母体 364 = 360 + 4），并在 SOURCE_MAP
  映射 A23 23/23（不丢记录）。

## CR15 STRICT-48：12 分子 × 4 主态

- `STRICT48_STATES.csv`：48 行 = 12 个 mol_id（C01…C17）× 4 个 state（M、M_plus、LiM_plus、LiM_2plus）；
  12 个唯一分子；每分子 4 态；**不是 48 个分子**。
- 状态电荷/多重度：M(0,1)、M_plus(+1,2)、LiM_plus(+1,1)、LiM_2plus(+2,2)；
  电子态/配位态作为独立 microstate ID（`MS-<ik>`、`-M_plus`、`-LiM_plus`、`-LiM_2plus`）；
  SOURCE_MAP 记录 `mol_id|state → microstate`；geometry_sha256 来自 structures 主成员。
- 12 个分子全部映射到 360 union（DMC/EMC/DEC/EC/PC/DME/DOL/GBL/SL/DMSO/AN/TMP）。

## CR16 构象/几何/电子态/方法区分

- `COMPUTATIONAL_OBSERVATIONS.csv` 的 `calc_id`/`context_id`/`geometry_source`/`environment`
  区分：GFN2 opt geom vs ORCA SP geom vs ORCA opt geom；gas vs ALPB thf/benz/water vs SMD(MeCN)；
  M vs M_plus vs LiM_plus vs LiM_2plus；A23 main ensemble vs extension single。
- 不混用 SP/Opt 几何；不混用 GFN2/ORCA/B3LYP 层级；跨状态 IP/EA 只作负对照（QC-C）；
  A23 扩展 D_ens 构造零不作为测量。

## CR17 连接断言

- `JOIN_ASSERTIONS.json`：239/246/125/360 方程成立；master 364、microstates 401、source_map 556；
  RDKit 匹配 360/360；STRICT 48/12/每分子 4；A23 23（19+4）；无 name/SMILES 重复；
  全部 true。`validate.py` 校验主外键、PK 唯一、单位、哈希、泄漏与隔离（13 类破坏测试全部拒绝）。

## CR18 导出表

- `MOLECULE_IDENTITY_MASTER.csv`、`MICROSTATES.csv`、`SOURCE_MAP.csv`、`CONFLICTS.csv`、
  `MANUAL_REVIEW.csv` 与 `IDENTITY_COUNTS.csv`、`STRUCTURE_SNAPSHOT.csv` 均为本次冻结版；
  详细机器可读值见 `outputs/cross_repo_v1/`。
