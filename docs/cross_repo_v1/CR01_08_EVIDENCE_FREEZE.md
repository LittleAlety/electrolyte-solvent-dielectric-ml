# CR01–08 证据冻结与依赖（CROSS-REPO 1.0 / A 侧）

- 日期：2026-12-18；机器可读输出：`outputs/cross_repo_v1/audits/`。
- A 侧基准：`e245f91cb6e9ba9f8deef6dda48ecfcd68d9a9a5`（OPEN RESEARCH 2.3 最终）；
  当前研究分支 `research/open-research-2.4` 已提交 `8346572`（2.4 最终）；本审计分支
  `research/cross-repo-1a` 从 `e245f91` 建立（首个提交 `d77063f`）。
- B 侧只读锚点：审计基准 `6b13726cf9faa270be48edbec02a8454380bd963`（存在）；历史
  D04 `f0fde1d`、D05 `cdf8f7e`、D06 `2521272`、D06.1 `be8bee9` 均存在；B 当前 HEAD
  `2521272`（design06 分支）、工作区未提交改动不作证据。

## CR01 受审版/当前版/祖先

- A：`e245f91` 是 `d77063f` 的祖先（`baseline_is_ancestor=true`）；`8346572` 在
  `research/open-research-2.4` 分支上存在（2.4 输出不在本分支，见 CR24/2.4 可用性）。
- B：`head=2521272`；`audit_baseline=6b13726` 存在；4 个设计锚点均存在。
- 全部 SHA 与日志见 `CR01_08_EVIDENCE_FREEZE.json`。

## CR02 原始文件索引与哈希

- `RAW_FILE_INDEX.csv`：A 侧 17 个 + B 侧 11 个 + B 的 A-handoff 副本 9 个，共 37 条；
  每条含 repo/path/role/exists/bytes/sha256。
- 关键 A 侧输入：`core239_microphysics.csv`（239）、`w21_246_microphysics.csv`（246）、
  `cross_repo_identity_union.csv`（360）、`identity_conflicts.csv`（33 条）、
  `descriptor_provenance.csv`（81）、`descriptor_applicability_domain.csv`（8）、
  `microphysics_handoff_A23.csv`（23）、`microphysics_handoff_246.csv`（46 列）、
  `production_ensemble_labels.csv`（48 行）、`production_ensemble_structures.csv`（256 行）。
- 关键 B 侧只读输入：`w23_orbital_medium_layer.csv`、`w23_redox_dscf_layer.csv`、
  `w24_condition_redox_layer.csv`、`redox_state_legality_registry.csv`、
  `w21_li_coordination_layer.csv`、`outputs/design01/core239_inchikeys.json`、
  `outputs/b700/orca_r2scan3c_descriptors.csv`、`outputs/design04/cross_repo/*`。

## CR03 审计提到的 9/9 副本

- B 仓库 `data/design04/repoA_handoff/` 共 **9 个** A-handoff 副本；实际路径逐条见
  `COPY_9_OF_9_AUDIT.csv`。
- **9/9 与预期 A 源字节一致**：7 个与 A 的 `open_research_2_1/wp1_20261217/` 文件一致；
  `CROSS_REPO_HANDOFF_2_1.md`、`CROSS_REPO_HANDOFF_2_2.md` 与 A 根目录版本一致。
- 发现 A 内部版本漂移：A 的 `wp1_20261217/CROSS_REPO_HANDOFF_2_1.md`
  （`a50ea0f0...`）与根 `CROSS_REPO_HANDOFF_2_1.md`（`60bd40bc...`，B 副本同）不同；
  B 拿到的是根目录（较新）版本。归为 **doc_only**（见 `IMPACTED_LIST.csv`）。
- B 的 A-handoff 副本中**未包含** `microphysics_handoff_A23.csv`（9 文件里没有）；
  A23 的 23/27 列版本问题在 B 副本中也无法核对（见 CR25）。

## CR04 依赖图

- `DEPENDENCY_GRAPH.csv`：22 条边，覆盖
  B W23/W24/legality → A `w21_246_microphysics.csv` → 2.4 export；
  B B700/core239 keys + A WP2A levels → A `core239_microphysics.csv` → export；
  A23 → export；STRICT-48 labels/structures → export（含 geometry_sha256）；
  B `w21_li_coordination_layer.csv` → CONFLICTS（仅 QC 证据，**不作特征**）；
  contract → export contract copy；export.py → manifest。
- 关键隔离：`w21_li_coordination_layer.csv` 只用于 invalid-Li 冲突证据，不进入
  FEATURE_VALUES；2.4 分支输出不进入本 export（另见 `TWO_POINT_FOUR_AVAILABILITY.csv`）。

## CR05 表头/列数/单位/符号

- `HEADER_UNIT_AUDIT.csv`：7 个源表头检查（全部 OK），70 个特征的单位与 2.1 溯源比较：
  **42 MATCH、0 MISMATCH、28 NA**（NA 为 A23/STRICT/source 无 2.1 provenance 行）。
- 源表列数：CORE239 34、W21-246 51、union 360 18、A23 15、handoff246 46、
  STRICT labels 28、STRICT structures 40。错误/缺失列：无。
- 符号约定：`D_orb = HOMO_free − HOMO_Li`；`D_IP = IP_C1 − IP_free`；
  `D_coord = S_Li − S_f`；`D_coord_single = D_electronic + D_thermal`；
  `D_coord = D_coord_single − D_ens`；`D_ens` 扩展 11 分子为 constructed 0。
  单位：极矩 D、极化率 a.u.、轨道/IP/EA/A23 eV、STRICT Gibbs kcal/mol。
- 靶标列（实验 ε 等）**不在导出特征中**；详见 `LEAKAGE_FEATURE_AUDIT.csv`。

## CR06 历史脚本与当前定义

- `SCRIPT_DEFINITION_DIFF.csv`：
  - 2.0 `microphysics_handoff_246.csv`（46 列）→ 2.1 `w21_246_microphysics.csv`（51 列）：
    新增列（如 `in_core239`、`eligible_neutral_single` 等）与移除列（2.0 的 `repo_a_*` 等）
    逐列记录；共同列数值差异逐列计数（当前输出见 CSV）。
  - 2.1 WP2A 修复 `*_v7` gap：旧列是 GFN2 gap 误标为 ORCA，2.1 从 job.out 重解析 ORCA gap。
  - 2.4 export 把 2.1 旧列名迁移为 `core.* / w21.* / a23.* / ens.*`，数值不变，
    新增 QC/eligible/missing 语义与取整规则（见 CR28 与 `LEGACY_VALUE_DIFF.csv`）。
- `LEGACY_VALUE_DIFF.csv`：9,909 个可比数值中 **0 个不同**；701 个旧值在导出中为空
  （由 invalid-Li 屏蔽、tautomer 隔离、A23-only 隔离、缺失等规则解释，不是数值改写）。

## CR07 历史行数与身份数差异

- `COUNT_DIFF.csv`：22 项，**21 MATCH + 1 UNRESOLVED**：
  - MATCH：CORE239 239、W21 246、交集 125、并集 360、A23 23（19 映射 + 4 A23-only）、
    STRICT-48 48 状态/12 分子、27 盐 + 1 配合物、4 别名、1 互变异构、62 零给体
    （60 有值 + 2 无值）、156 有效中性给体、2 负 Li、GFN2 极化率缺失 26/239、
    ORCA SP/Opt 0/239、9/9 副本、2.2+2.3 台账 143、2.4 新作业 35。
  - UNRESOLVED：**A23 导出列数 23/27 的版本差异**——当前 A23 15 列；A git 历史仅 15 列；
    B 的 A-handoff 副本无 A23 表；未找到 23/27 列版本。保留为未查明，不硬凑。
- **2.4 可用性**：`TWO_POINT_FOUR_AVAILABILITY.csv` 14/14 文件在
  `research/open-research-2.4@8346572` 上可读；它们**不并入**本次 formal export
  （分支隔离；2.4 的 polar panel/K+/explicit/DEC/AN-DME 结果已复核，可供后续单独发布）。

## CR08 受影响清单

- `IMPACTED_LIST.csv`：15 项，分为 `doc_only`（3）、`numeric_error`（5）、
  `definition_diff`（4）、`unresolved`（3）。
- 关键判定：invalid-Li 62 与 negative-Li 2 是**数值/物理错误**（已隔离）；
  2.2 水相阴离子缺 SMD 是**输入错误**（2.4 已说明并重试）；盐/配合物、A23 扩展 D_ens
  是**定义差异**；A23 23/27 列、DEC/EA 0.852/2.557、A23-only 结构是**未查明**。
