# CROSS_REPO_HANDOFF_2_2 — 第一仓库微观物理接口与第二仓库 design03 读取

- 日期：2026-12-17
- 第一仓库基准：`0fcac62`；第二仓库已提交最新：`0e048bc`（`design03`，只读；工作区未提交改动不作证据）
- 本阶段零新计算（除 WP2 新 ORCA 首批，见 `HPC_RESOURCE_LEDGER.csv`）

## 1. 360 身份并集（L0–L4 分层）

基础文件：2.1 WP1 `outputs/physics_completion/open_research_2_1/wp1_20261217/`
（`core239_microphysics.csv` 239、`w21_246_microphysics.csv` 246、`cross_repo_identity_union.csv` 360、
`descriptor_provenance.csv` 81、`descriptor_applicability_domain.csv` 8 组、`identity_conflicts.csv` 33）。

分层：

| 层 | 内容 | 来源 | 状态 |
|---|---|---|---|
| **L0 静态电子结构** | ORCA r2SCAN-3c 偶极/极化率/HOMO/LUMO/gap（SP GFN2 geom 与 Opt ORCA geom）；GFN2；B3LYP | CORE239（239） | B（方法排序）；绝对量级不可跨层 |
| **L1 环境响应** | GFN2 gas/thf/benz/water free/Li HOMO/LUMO/gap；环境幅度 | W21-246 | B（同平台）；Li 排序不稳 |
| **L2 局域配位响应** | GFN2 D_orb/D_IP（gas/water）；Li/Na/点电荷新 ORCA 对照（6 分子） | W21-246 + 2.2 WP2 pilot | B/新计算；Li 特异性未分离 |
| **L3 构象统计** | Repo A STRICT-48：G_primary/G_min/G_ensemble；C_ref/C_stat/C_total | Repo A 12 分子 | B/条件（pool_limited） |
| **L4 电子态合法性与方法不确定性** | GFN2/ORCA legality；ORA diffuse/STAB missing；C2 PROVISIONAL；S2/S4 method axis | Repo B + Repo A | D/不可判定 |

**每条描述符必须记录**：物理定义、单位、方法、环境、电子态、来源、适用域、缺失原因、
质量控制、是否上游目标泄漏风险。2.1 `descriptor_provenance.csv` 已有 81 条；
2.2 新增新 ORCA 对照的元数据（`wp1_20261217/wp1_electrostatic_decomposition.csv` 字段：
charge/multiplicity/geometry/control/medium/job_dir 等）。

## 2. 独立标记（不得视为同质中性溶剂总体）

- **salt/ion pair** 27 个（W21；CORE 无）：identity_class=salt_or_ion_pair；
- **neutral metal complex** 1 个（Iron pentacarbonyl，disconnected）；
- **无效 Li 态**：60 个 donor_atoms=0、2 个 Li Mulliken 电荷≈−8（n-Hexane/Ethylcyclobutane）；
  最终中性给体有效 Li n=156；
- **身份冲突**：4 name synonym、1 tautomer（OHLUUHNLEMFGTQ...）、33 条 conflict 记录；
- **缺失**：GFN2 各介质有效数不同；ORCA 极化率 26/239 缺失；
- 360 不是同质样本；下游 ML 必须按 salt/complex/identity 分层或过滤。

## 3. 向第二仓库可安全用于消融的描述符子集

**可用（带等级/域）**：
- L0：ORCA r2SCAN-3c 偶极/极化率/HOMO/LUMO/gap（重解析，非旧 `*_v7`）；GFN2 偶极/极化率/轨道。
- L1：GFN2 环境幅度 free/Li；gas/water 轨道。
- L2：`D_orb`、`D_IP`（仅排序代理）；新 ORCA 6 分子对照仅作 pilot，不应直接加入 246/360 训练特征。
- L3：构象 `C_ref`/`C_stat`（仅 12 分子；不能直接给 360）。
- L4：legality/EA 仅带警告/审计，不作可靠标签。

**禁用/不推荐**：
- `target_*`（实验 ε 等）绝不作特征；`microphysics_handoff_246` 已不含 ε。
- 用 legality/EA 作可靠还原稳定性标签。
- 把 GFN2 `D_orb`/`D_IP` 当作 Gibbs 自由能或 Li 特异性确认。
- 把 2.2 的 6 分子 ORCA pilot 结论外推到 360。
- A23 外推大空间。

## 4. 读取第二仓库 `design03`（只读 `0e048bc`）

已提交文件（`docs/design03/`、`outputs/design03/`）：
- **D3-G3 FAIL**：覆盖 ≥50% 命中 ≥90% 未达；风险分 AUC 0.631（CI 跨 0.5）。
- **D3-G5 FAIL**：protic 物理修正未实现（无新模型/MD）；excess 3.14 vs 0.25。
- **D3-G6 PARTIAL**：ε-黏度联合仅 7 Tier-A 体系；联合命中 0.095；黏度瓶颈。
- **D3-G7 PASS_RETROSPECTIVE**：4 holdout DOI、189 任务；0 预算 0.598、1 预算 0.984
  （回顾性，非 prospective 实验验证）。
- **D3-G8 NOT_ACHIEVED**：无新实验。
- **D3-G9 PASS_PRELIMINARY**：仅 12 候选身份映射；**第一仓库证据未接入（本地 CSV 0 个）**；
  未计算联合加权总分；12 候选均缺第一仓库氧化/Li 配位证据。
- `DESIGN03_NEGATIVE_RESULTS.md` 明确保留全部负结果（目标导向选点、3 点 RK 0.999 上界、
  预测区间未校准、一阶传播尾部失效等）。
- `DESIGN03_DATA_PROVENANCE.md` / `SHA256SUMS.txt` 可复核。

**对接要点**：
1. 第一仓库现在可以按 InChIKey 提供 L0–L4 描述符，但必须带证据等级/适用域/QC；
2. 第二仓库的 D3-G9 预检明确“第一仓库证据未接入”，本 handoff 是补口；
3. 不得把气相 HOMO/垂直 IP 当真实电化学窗口；不得把纯组分 ε/黏度当电解液性能；
4. 第二仓库当前负结果（D3-G3、G5、G6）应保留，不能用第一仓库描述符“强行”改善；
   若消融无独立增益，也应报告物理原因（可能是冗余/家族/标签噪声/目标泄漏）。

## 5. 待第二仓库检验的新微观物理信息

- L0 静态描述符（ORCA/GFN2）对 ε 的独立增益（已有 2.0 handoff 的验证边界）。
- L1 环境响应（free/Li 幅度、gas→water 轨道变化）对 ε 的增益/冗余。
- L2 Li 配位 `D_orb`/`D_IP` 对新分子筛选的排序价值（仅排序）。
- L3 构象 `C_ref`/`C_stat` 是否影响 ML 标签/不确定性。
- L4 方法不确定性/legality 作为筛选可靠性标签（不能直接当物理真值）。

## 6. 诚实边界

- 以上 handoff 不宣称新电解液/新候选；所有分子为已知溶剂/候选。
- 不修改 Repo B；只读 `0e048bc` 已提交文件。
- 2.2 的新 ORCA 仅 6 分子 pilot；结论不外推。
