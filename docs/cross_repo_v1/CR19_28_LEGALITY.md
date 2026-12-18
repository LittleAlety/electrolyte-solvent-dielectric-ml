# CR19–28 物理合法性（CROSS-REPO 1.0 / A 侧）

- 日期：2026-12-18；输出：`outputs/cross_repo_v1/audits/`、`exports/`。
- 原则：区分给体位点、计算成功、目标配位、电子态与最终可用性；不把一个 legal 标志或单一
  电荷阈值当物理诊断；不把非目标态/失败态插补成合法观测。

## CR19 给体位点/计算成功/目标配位/电子态/可用性

- `LI_LEGALITY_COUNTS.csv`（实际文件 `outputs/cross_repo_v1/audits/LI_LEGALITY_COUNTS.csv`）：
  - W21 246；eligible neutral single 218；non-neutral single 28（27 盐 + 1 配合物）。
  - `donor_atoms=0` **62**；`donor_atoms>0` 184；62 全部落在 neutral single（交集 62），
    non-neutral ∩ zero-donor = 0。
  - Li 数值存在 239 / 缺失 7；zero-donor 中 **60 有数值、2 无值**（2-Fluoro-2-methylbutane、
    2-Methylbutane）；2 个负 Li Mulliken（n-Hexane、Ethylcyclobutane）属于 60 有值。
  - **156 个有效中性给体**（218−62）；其中 NMA 因互变异构冲突被隔离 → **155 个** Li 特征 eligible；
    1 个隔离。
  - B W21-Li 层 qc_status：intact 234、dissociated 2、not_available 9、loose 1。
- 不把 60 个零给体数值（即使有数值）当作目标 Li⁺ 配位；不把 donor_atoms=0 与 2 个负 Li 相加凑数；
  `QC_COUNTS.csv` 保留每一步分母、排除原因与交集。

## CR20 n-Hexane / Ethylcyclobutane 的 Li Mulliken 复核

- `LI_MULLIKEN_AUDIT.csv`：
  - Ethylcyclobutane：Li Mulliken **−7.7308574**；Li–C 1.179 Å；最近的 C；C1 电荷 +1；
    c1_status=dissociated；motif_class=none；donor_symbol=none；qc_status=dissociated。
  - n-Hexane：Li Mulliken **−8.13424081**；Li–C 1.148 Å；最近的 C；C1 电荷 +1；
    c1_status=dissociated；motif_class=none；donor_symbol=none；qc_status=dissociated。
  - 电子计数核对：C1 总电荷 +1；Li 中性 3 个电子；Li Mulliken ≈ −8 意味着 ~11 个电子在 Li 上，
    不是合法的 Li⁺–给体配合物（是解离/电荷定域异常）。
  - 元素索引/列偏移/原始输出：B 的 `w21_li_coordination_layer.csv` 是处理表；**未找到**原始
    xTB 输出（A/B committed tables 均无）；因此**无法**核对原始元素索引/列偏移/自旋；
    已按 `donor_atoms=0` + `motif_class=none` + `qc_status=dissociated` 隔离，**不依赖单一
    -8 阈值**做诊断；`status=UNVERIFIED_RAW_QUARANTINED`，`raw_output_available=false`。
  - 对照（DMC、AN）在有效 Li 配合物中正常（见 CSV 的 CONTROL_VALID 行）。

## CR21 合法性传递

- 导出实现（`export.py`）：
  - 62 个 invalid Li 分子（all donor_atoms=0）的所有 Li 依赖特征（含传递依赖 D_orb、D_IP、
    environment_amp_li、IP/EA C1）在 FEATURE_VALUES 中 **value=null、QC-D、eligible=false**，
    `missing_reason=illegal_li_state_no_donor_atoms`；
  - 原始 Li 值**不进入**导出（observations 也置 missing/QC-D），因此修改原始非法 Li 值不会
    改变导出（测试 `test_formal_export_reproducible_and_illegal_li_invariant`）；
  - 合法中性特征（free HOMO/LUMO/gap、environment_amp_free、core.*）对这些分子**保持可用**
    （eligible=true），不被 Li 非法性牵连；
  - 盐/配合物 28 个：QC-C、eligible=false（负对照），不进入主模型；
  - NMA 互变异构冲突与 4 个 A23-only：所有特征 null/非 eligible。
- 测试：`test_contract.py` 覆盖 illegal-Li leak、missing imputation、constructed fake zero 等。

## CR22 绝对轨道/SOMO/HOMO/跨电荷态 IP/EA/参考约定

- `core.*_homo_ev/lumo_ev/gap_ev` 是绝对轨道能（跨方法/跨电荷态参考依赖）；`gap` 是同 Hamiltonian
  轨道差。W21 `homo_li_*` 是 Li 配合物闭壳层 HOMO；`IP_C1/EA_C1` 是跨电荷态垂直 dSCF；
  `D_orb/D_IP` 是差值；`state_legal/homo_bound/ea_positive` 是 GFN2 审计标志。
- 跨电荷态 IP/EA 与 legality 在导出中 **QC-C、eligible=false**（负对照/审计），不进入主模型；
  `allowed_domain` 明确 "reduction axis NOT_ESTABLISHED"；不把 GFN2 EA 绝对符号当可靠标签。
- 参考约定：绝对轨道能仅在同一方法/电荷态内比较；跨方法仅排序/差值；总能量差/极化率/密度
  为规范不变量；Li 特异性 NOT_IDENTIFIABLE；还原轴 NOT_ESTABLISHED（保留 2.1–2.4 限制）。

## CR23 极化率缺失 26/239 的方法归属

- `POLAR_MISSING_AUDIT.csv`：
  - GFN2-xTB：**26/239** 缺失（10.88%）；
  - ORCA r2SCAN-3c SP（GFN2 几何）：**0/239** 缺失；
  - ORCA r2SCAN-3c Opt（ORCA 几何）：**0/239** 缺失。
- 即 26/239 缺失**全部是 GFN2 极化率**，与 ORCA SP/Opt 无关；不做插补；旧 `B_ORCA_POLAR`
  文档中 "213 non-null" 的说法仅对应 **GFN2** 列，不是 ORCA 列（定义/文档差异，见
  `IMPACTED_LIST.csv`）。

## CR24 DEC/EA 偶极与 DMC/AN 对照

- `DEC_EA_DIPOLE_AUDIT.csv`：
  - DEC（diethyl carbonate，`CCOC(=O)OCC`）：A GFN2 **0.506 D**；B3LYP 0.2207；ORCA SP 0.2882；
    ORCA Opt 0.1961；B D04 表 gfn2 0.506。
  - EA（ethyl acetate，`CCOC(C)=O`）：A GFN2 **2.254 D**；B3LYP 1.7862；ORCA SP 1.9152；
    ORCA Opt 1.8595；B D04 表 gfn2 2.254。
  - 审计线索的 **DEC 0.852 D / EA 2.557 D**：在 A 当前表、A 2.1 git 历史、B
    `outputs/design04/cross_repo/cross_repo_feature_table.csv`（当前/d04 快照）均**未找到**；
    按"未知保留双记录、不平均"处理（`CONFLICTS.csv` value_conflict_unresolved）。
  - 对照：DMC 0.579/0.421/0.353（GFN2/ORCA SP/Opt）；AN 3.852/4.055/4.078；均与 A 表一致。
  - 缩写按结构核实：DEC=diethyl carbonate；EA=ethyl acetate（本审计的 D 单位与 2.254 D
    匹配 ethyl acetate GFN2；若 EA 在其他上下文指 electron affinity，则单位不适用）。
  - 坐标哈希/几何来源/构象/方法/溶剂/程序版本：源表只记录 GFN2 opt 几何与 ORCA opt 几何，
    无逐分子几何哈希；构象为单点主几何；程序版本 GFN2-xTB 6.7.1pre / ORCA 6.1.1（见 provenance）。

## CR25 A23 导出列数 23/27 与字段字典

- `A23_COLUMN_AUDIT.csv`：当前 A23 文件 **15 列**；A git 历史（唯一引入提交 `cb13e23`）也是 15 列；
  B 的 A-handoff 副本不含 A23 表；未找到 23/27 列版本 → **UNRESOLVED_VERSION_DIFF**。
- `A23_FIELD_DICTIONARY.csv`：15 个字段的定义/单位/角色（S_f/S_Li/D_coord/D_coord_single/
  D_electronic/D_thermal/D_ens/D_coord_positive 等）；导出用统一命名 `a23.*`。

## CR26 扩展 11 分子 D_ens 构造零与 primary→min / min→ensemble

- `A23_ENSEMBLE_AUDIT.csv`：main 12（ensemble_labeled=yes）D_ens 为真实计算；extension 11
  （ensemble_labeled=no）D_ens=0 为 **constructed zero**。
- 导出：extension 的 D_ens/D_coord/D_coord_positive → observations `value_origin=constructed`、
  FEATURE_VALUES **null/QC-B/eligible=false**（missing_reason=`constructed_ensemble_zero_not_measured`）；
  只有 D_coord_single（primary→min）对 extension 保留；main 12 的 D_ens/D_coord 保留但
  QC-B、eligible=false（OR-P5/Gate1 未确认，仅敏感性/探索）。
- 定义：`D_coord_single = D_electronic + D_thermal`（primary→min）；
  `D_ens = D_coord_single − D_coord`（min→ensemble）；`D_coord = S_Li − S_f`。
- `pool_limited`：STRICT-48 的 coverage/pool_limited 保留；A23 extension 无 ensemble → 不称系综。

## CR27 目标 ε / 实验介质 / B 测试信息泄漏

- `LEAKAGE_FEATURE_AUDIT.csv`：70 个特征全部 `uses_target=false`；无 `target_*` 列进入
  FEATURE_CATALOG/FEATURE_VALUES（源表的 target_epsilon_* 被移除，仅作为 B 侧标签）。
- 特征类别：`none`（core/neutral W21/STRICT M）、`model_parameter_not_target`（ALPB thf/benz/water
  的固定介电参数，不是该分子的实验 ε）、`derived_li_proxy`（D_orb/D_IP）、`audit_negative_control`
  （IP/EA/legality）、`self_prediction_risk`（A23 S_f/S_Li/D_coord/D_ens：计算目标型量，
  不得用来预测自身/其派生量；QC-B、eligible=false）。
- 选择偏倚：CORE239 是"phase-verified + ε 可用"集合，不是随机样本；B 应分组/留出并报告。
- 未发现 A 特征读取 B 的测试折/测试标签；A 导出不含任何折信息。契约测试用合成 FOLD_MANIFEST
  演示折重叠拒绝。

## CR28 冻结主表、隔离表、缺失原因、覆盖与旧版逐行 diff

- 冻结：`outputs/cross_repo_v1/export/`（formal，manifest SHA 见 A_RELEASE/回执）；
  隔离：`CONFLICTS.csv`（100 行）+ `MANUAL_REVIEW.csv`；缺失原因：FEATURE_VALUES.missing_reason
  + `QC_COUNTS.csv`。
- `LEGACY_VALUE_DIFF.csv`：核心/W21 旧列→导出的 9,909 个可比数值中 **0 个不同**；
  701 个旧值在导出中为空（invalid-Li 屏蔽、NMA 隔离、A23-only 隔离、缺失等）；未从无原始
  文件处重算；缺失原始输出（如 Li Mulliken 原始 xTB）明确列出，不填。
- 覆盖：核心 239（GFN2/ORCA/B3LYP 多数完整，GFN2 极化率 213、B3LYP 235）；
  W21 246（中性 218/非中性 28；Li 156→155）；A23 23（main 12 + extension 7 + unresolved 4）；
  STRICT 48 状态/12 分子；详见 `QC_COUNTS.csv` 与 `A_RELEASE.md` 的覆盖分母。

## 2.4 输出可用性（核验）

- `TWO_POINT_FOUR_AVAILABILITY.csv`：14/14 关键 2.4 文件在 `research/open-research-2.4@8346572`
  可用（2.4 最终提交）；2.4 的 WP2401/2402/2403/2409/2412/2422/2423/2433/2446/2450
  结果已复核，但**不并入**本次 cross-repo export（分支隔离）；其中 2.4 极化率面板 6 分子
  可作为后续单独发布/新特征族（不在本次 formal 包）。
