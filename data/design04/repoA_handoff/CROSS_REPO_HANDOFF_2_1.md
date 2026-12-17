# CROSS_REPO_HANDOFF_2_1 — 分子身份、描述符、状态合法性与接口

- 日期：2026-12-17
- 第二仓库只读锚点：`617be6c`；第一仓库基准：`3d27995`；本阶段零新计算。
- 主要输出：`outputs/physics_completion/open_research_2_1/wp1_20261217/`、
  `wp6_20261217/`、`wp7_20261217/`，以及 2.0 的 `wp6_20261217/` handoff。

## 1. 身份并集（WP1）

- CORE239 ∩ W21-246 = **125**；并集 **360** 条记录（与历史 360 一致）。
- 360/360 `MolToInchiKey(canonical SMILES)==inchikey`。
- 125 重合：形式电荷一致；4 个名称同义词；1 个 tautomer/SMILES 表示冲突
  （`OHLUUHNLEMFGTQ-UHFFFAOYSA-N`：`CNC(C)=O` vs `CN=C(C)O`）。
- W21 含 **27 salt/ion pair + 1 neutral metal complex**（Iron pentacarbonyl）；
  CORE239 全为中性单分子。
- 以 InChIKey 为 join key；tautomer 冲突未解决前不合并几何/电子态；salt/complex 与
  中性单分子分开。

## 2. 交付文件

- `core239_microphysics.csv`（239）
- `w21_246_microphysics.csv`（246）
- `cross_repo_identity_union.csv`（360）
- `descriptor_provenance.csv`（81 条）
- `descriptor_applicability_domain.csv`（8 组）
- `identity_conflicts.csv`（33 条）
- `feature_leakage_audit.md`
- `CROSS_REPO_HANDOFF_2_1.md`（WP1 目录内版本）
- 2.0 `wp6_20261217/descriptor_catalog.csv`、`microphysics_handoff_246.csv`（46 列，
  不含 ε）、`microphysics_handoff_A23.csv`、`handoff_manifest.json`

## 3. 目标泄漏政策

- 所有 `target_*` 列（实验 ε、温度、单位、frequency/evidence metadata）**绝不作特征**；
  `microphysics_handoff_246.csv` 已不含 ε。
- 电子结构描述符不读取实验 ε；GFN2/ALPB 的固定介质参数不是目标分子实验 ε。
- 选择偏倚：CORE239 是 phase-verified + ε 可用集合，不是随机样本；W21 含 salt/complex；
  下游应分组/留出 + 身份过滤。
- `state_legality`/EA 是计算派生标签；用于还原稳定性预测时与目标共享计算，属高风险耦合。

## 4. 状态合法性（WP6/WP3）

- **还原轴不可判定**：GFN2 legal 52/154/154/161；ORCA gas legal 0/28、SMD 4/28；
  paired κ=0；EA 符号一致率 0.318；缺 diffuse/STAB/adiabatic/explicit EA。
- **Li 态 QC**：236 个三态分子中 60 个 donor_atoms=0、2 个 Li Mulliken 电荷约 −8；
  最终中性给体有效 n=156。下游不得把 donor-free/负 Li 电荷态作为 Li+ 配位。
- 详细清单见 `ELECTRONIC_STATE_VALIDITY_AUDIT.md`。

## 5. 物理接口与适用域

- **可用（带等级/域）**：GFN2 轨道/偶极/极化率/垂直 IP/EA；ORCA r2SCAN-3c 偶极/极化率/
  HOMO/LUMO/gap（重解析）；Li `D_orb`/`D_IP`（排序代理）；free/Li 环境幅度；
  结构/家族/给体元数据。
- **仅作排序代理**：`D_orb`、`D_IP`、GFN2 HOMO/LUMO/gap；绝对量级不可跨层互换。
- **不可靠/禁用**：GFN2 `EA`/legality 作为可靠还原标签；OR-P5 作为确认；
  `S_LiR`（PROVISIONAL，DEC missing）；盐/配合物混入中性分析。
- **A 级证据**：外部 Batt/RX 的轨道→IP→自由能排序链；不是 Li 配位。
- **目标列**：实验 ε 只作标签，不作输入；MEIM 的 ε 标 `CRAFT_predicted`。

## 6. 使用规则（给 Repo B）

1. 以 InChIKey join；过滤 salt/ion pair 与 neutral metal complex（或显式分层）。
2. 不混用 SP/Opt 几何、GFN2/ORCA/B3LYP 方法层；不混用 GFN2 垂直 dSCF 与 Gibbs。
3. 不把 `target_*` 放入特征；不用 `legality` 作为可靠标签。
4. 需要 Li 配位特征时，先按 WP3 QC 过滤；`D_orb`/`D_IP` 仅作排序/趋势。
5. 若要使用 C2 `S_LiR`，标注 PROVISIONAL、DEC missing、S2/S4 方法敏感性。
6. 不得用 Repo A 23 分子直接外推大空间；CORE239 选择偏倚必须报告。

## 7. 下一步接口

- Repo B 可用 2.1 的身份/QC 表修正训练集和分组验证；
- 用 `INDEPENDENT_PREDICTION_REGISTER.csv` 的 9 条预测做未来独立验证；
- 任何新标签/新计算前，先冻结协议、预算与 QC 门槛。
