# OPEN RESEARCH 2.0 / WP6 报告：向 Repo B 提供微观物理接口

- 日期：2026-12-17
- 问题归属：**跨仓库接口**（只建立科学交接，不接管 Repo B 的研究任务）
- 数据：WP1–WP5 的已冻结产物 + Repo B @ `617be6c`；零新计算
- 脚本：`scripts/production/analysis/build_open_research_2_0_wp6_handoff.py`
- 输出：`outputs/physics_completion/open_research_2_0/wp6_20261217/`
  - `descriptor_catalog.csv`（22 个描述符/目标）
  - `microphysics_handoff_246.csv`（246 个 W21 分子 × 46 列）
  - `microphysics_handoff_A23.csv`（Repo A 23 分子）
  - `handoff_manifest.json`（SHA256/计数/目标政策）
  - `CROSS_REPO_HANDOFF_2_0.md`（给 Repo B 的使用说明）

## 1. 交付原则

1. **不宣称这些描述符能预测液相宏观性质**；液相/宏观验证属于 Repo B。
2. **目标泄漏控制**：`microphysics_handoff_246.csv` **不包含实验介电常数**；
   Repo B 自行 join 标签。`descriptor_catalog.csv` 显式把 `B_TARGET_EPS` 标为
   “目标/标签，不可当输入特征”。
3. 每个描述符都记录：物理定义、单位、协议、适用域、计算成本、已知失效条件、
   目标泄漏风险、独立验证状态、证据等级。
4. 证据等级沿用 WP5：A/B/C/D；A 只有外部排序链，不是 Li 配位。
5. A23 不外推到 W21-246/CORE239；`microphysics_handoff_246` 中 Repo A 列只对 19 个
   重合分子有值，其余为空。

## 2. 描述符分组

| 组 | 描述符 | 证据等级 | 适用域 |
|---|---|---|---|
| Repo A 响应 | `S_f`、`S_Li`、`D_coord`、`D_elec`、`D_thermal`、`D_ens` | C/B | Repo A 23 |
| Repo B 轨道/方法 | GFN2 HOMO/LUMO/gap、ORCA 偶极/极化率/轨道重构 gap、B3LYP 偶极/gap | B | W21-246 / CORE239 |
| Li 配位 | `D_orb`、`D_IP` | B | W21-246 |
| 环境响应 | free/Li 的 HOMO 环境幅度 | B | W21-246 |
| 态合法性/还原 | GFN2 EA、legality 标志 | **D（不可靠）** | W21-246 |
| 显式壳层 | `S_LiR` | C（PROVISIONAL） | 3 分子 |
| 目标 | 实验 ε | 目标（不入特征） | Repo B |

## 3. 使用建议（给 Repo B）

- **排序代理可用**：`D_orb`、`D_IP` 可作 Li 配位的排序/趋势代理；不可当绝对自由能、
  氧化起始电位或电化学窗口。
- **层级必须固定**：ORCA 偶极/极化率/轨道在 GFN2 几何或 ORCA 优化几何上不同；
  合并前确认 `protocol` / `geometry` 字段（catalog 有说明）。
- **态合法性/EA 只带警告**：`B_GFN2_EA`、`B_GFN2_STATE_LEGAL` 不能作为可靠还原稳定性
  标签；WP2C 已判定可靠还原轴未建立。
- **不要使用 `B_TARGET_EPS` 作为特征**；它只是目标。`microphysics_handoff_246`
  已排除 ε。
- **身份过滤**：merge 前检查 `identity_class`（含 salt/ion pair）；不要与中性单分子混入
  同一回归。
- **A 级证据的边界**：外部数据（Batt-P30K/RX-392）只支持“轨道→IP→自由能”排序链，
  不是 Li 配位，也不是 Repo A 协议。

## 4. 已知失效条件（必读）

- GFN2 绝对 HOMO/LUMO 与 ORCA 差数 eV；IP 差 ~4.8 eV；绝对量级不可跨层互换。
- GFN2 EA 与 ORCA 符号冲突（27 中仅 9 同号）；EA/HOMO/legal 不自洽。
- `OR-P5` 的“自由能 vs 轨道”仍 EXPLORATORY；外部链不能替代 Li 态 Gibbs 确认。
- A23 不代表 W21-246/CORE239；`A_S_f` 等列只对 19 个重合分子有值。
- `S_LiR` 只有 3 分子且 PROVISIONAL，不是溶剂化自由能。
- 所有显式微溶剂化/环境响应结果只适用于其协议与适用域；不预测宏观介电常数。

## 5. 验证状态与证据等级（摘要）

- **A**：外部独立数据排序链（WP4 H4-1/2/3）；
- **B**：方法层级、能隙控制翻转、Born/Onsager、Li 响应、同层 orbital↔IP、Li 主导 D_ens；
- **C**：Repo A 23 响应、显式 C2、W21 结构描述符；
- **D**：态合法性/还原轴、GFN2 EA。
- 目标列：实验 ε（B_TARGET_EPS）只作标签。

## 6. 诚实结论

1. 本接口交付的是“带定义、适用域、失效条件、泄漏风险、证据等级”的分子描述符，
   不是液相性质预测器。
2. 最可靠的可迁移结论是外部排序链；最不可靠的是还原轴/态合法性；
   两者都必须在 Repo B 中按各自边界使用。
3. 未修改 Repo B 仓库；所有文件位于 Repo A 的 WP6 输出目录，Repo B 可按 InChIKey 读取。
4. 未启动新计算；历史负结果不变。
