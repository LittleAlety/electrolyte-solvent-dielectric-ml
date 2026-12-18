# OPEN RESEARCH 2.0 / WP1：跨仓库资源与分子空间代表性审计

- 日期：2026-12-17
- 问题归属：**跨仓库接口（P0）**，为 Q1/Q2 提供资源边界，不直接产生新物理结论
- 仓库锚点：
  - Repo A `codex/wpb5-d6-d8-20261212` @ `bfcd3ef`
  - Repo B `design03` @ `617be6c`（只读；工作区脏 976 行、有未提交 `docs/design03/`，**不作为证据**）
- 性质：零新计算，纯已有资源审计与覆盖统计
- 脚本：`scripts/production/analysis/build_open_research_2_0_wp1_resource_audit.py`
- 输出目录：`outputs/physics_completion/open_research_2_0/wp1_20261217/`

## 1. 交付文件

| 文件 | 内容 |
|---|---|
| `molecule_universe.csv` | 跨仓库去重分子身份注册表（32,612 个 InChIKey）+ 各资源成员/态/协议标志 |
| `electronic_structure_coverage.csv` | 逐分子电子结构物理量覆盖与协议 |
| `protocol_compatibility.csv` | 14 个资源/协议的兼容性表（相对 Repo A 协议） |
| `resource_audit_summary.json` | 机器可读汇总（与报告数字一致） |
| `chemical_space_representativeness.md` | Repo A 12/23 与 Repo B 大空间的代表性分析 |
| `CROSS_REPO_RESOURCE_AUDIT.md` | 资源审计总报告（含缺口与对后续 WP 的约束） |

## 2. 实际盘点（去重）

- 跨仓库并集：**32,612** 个唯一 InChIKey。
- 身份分类：neutral 30,870；salt_or_ion_pair 1,113；charged 3；unknown 626
  （unknown 主要来自无 SMILES 的 `orbital_second_source` 563 与 ThermoML-2013 相关 62/63）。
- 主要资源集（唯一分子）：
  - Repo A：23（12 main + 11 extension）
  - CORE239 / ORCA239：239（两者 InChIKey 完全一致）
  - W21-246：246（与 CORE239 交集仅 125，**非包含关系**）
  - W23/W24 多介质/氧化还原/条件层：各 246
  - ORCA 垂直三态（w24_2）：28
  - B3LYP/def2-SVP 历史层：235
  - ThermoML-2013：2,013；Dielectric-v04：247
  - redox_merged（wB97X-V/def2-TZVPPD/SMD 18.5）：29,868（29,911 行）
  - legality registry：246 个分子 / 1,028 行；four-core union：31,949；orbital second source：912

## 3. 电子结构物理量覆盖率（对 32,612 宇宙）

| 能力 | 覆盖分子数 | 占比 |
|---|---:|---:|
| HOMO/LUMO/gap | 30,775 | 94.37% |
| 垂直 IP/EA | 30,034 | 92.09% |
| 偶极 | 30,049 | 92.14% |
| 极化率 | 255 | 0.78% |
| Li⁺ 配位 | 250 | 0.77% |
| 介电环境轨道响应 | 252 | 0.77% |
| 介电环境氧化还原响应 | 252 | 0.77% |
| 构象系综 | 12 | 0.04% |
| 几何（显式记录） | 392 | 1.20% |
| 实验 ε | 247 | 0.76% |
| 态合法性标签 | 246 | 0.75% |
| ThermoML 密度/折射率 | 2,013 | 6.17% |

**重要口径**：高覆盖率来自 29,868 个 `redox_merged` 外部 DFT 分子（wB97X-V，非同一协议）与
xTB 层；它不是“第一仓库已有高质量电子结构数据”的同义词。极化率（255）、Li 配位（250）、
构象系综（12）、显式几何（392）是明显的窄覆盖。

## 4. 代表性（对 A12/A23 的核心判断）

| 参照 | A23 覆盖 | A12 覆盖 |
|---|---:|---:|
| W21-246 | 19/23（82.6%） | 12/12 |
| CORE239 / ORCA239 | **7/23（30.4%）** | **3/12** |
| ThermoML-2013 | 18/23 | 12/12 |
| Dielectric-v04 | 20/23 | 12/12 |

- 家族缺口：A23 的 siloxane、sulfite、sultone 三族不在 W21-246；W21-246 中的
  alcohol（52）、other（47）、aromatic_hydrocarbon（29）、ionic_liquid_or_salt（21）、
  halogenated（14）等在 A23 中完全没有对应分子。**A23 不是 W21-246 的随机子样本。**
- Morgan(r=2, 2048bit) Tanimoto：A23 对 W21-246 的最大相似度中位仅 **0.38**；
  W21-246 中只有 38/246 被任一 A23 分子以 ≥0.4 覆盖，24/246 以 ≥0.5；
  A23 对 CORE239 的最大相似度中位 0.29，26/239 以 ≥0.4 覆盖。
- 结论：**不能用 A12/A23 的结论直接代表 W21-246 或 CORE239/ORCA239**；所有“迁移性”
  必须分层、显式验证（WP2A/WP4）。

## 5. 协议兼容性（关键限制）

- Repo A：wB97X-D4/def2-TZVPD/SMD(MeCN)/AnFreq qRRHO 的**绝热 Gibbs 自由能**。
- Repo B W23/W24：GFN2-xTB/ALPB 的**垂直轨道能/dSCF IP-EA**；W23-246 的 242 有效只对应
  gas-free 有效，3 个介质不是 Gibbs 自由能。
- Repo B ORCA239：气相中性 r2SCAN-3c/def2-mTZVPP 的偶极/极化率/gap，不是氧化还原/溶剂化量。
- Repo B w24_2：ORCA r2SCAN-3c/SMD(MeCN) 的**垂直**三态 dSCF（27/28 有效），与 A 的
  绝热自由能不相等；可用于层级/定义迁移，不能数值合并。
- redox_merged：wB97X-V/def2-TZVPPD/SMD(18.5) 的外部自由能数据；与 A 协议不同。
- 结论：**不同协议的数值不可直接拼接成同一“测量”**；只能做明确标注的层级/趋势对照。

## 6. 对后续工作包的硬约束

1. **WP2A**：层级迁移必须先分层（CORE239 ORCA/B3LYP/GFN2；W21-246 xTB；A23 高层锚点），
   不得把 A23 当 239/246 的代表样本。
2. **WP2B**：分子对不能视为独立样本；按家族/能隙/方法/构象分层并保留分子级不确定性。
3. **WP2C**：`anion_unbound`/legality 显示大量未束缚/不合法态；在物理定义解决前，不用负 EA
   做氧化还原窗口结论。
4. **WP3A**：W23 多介质数据是 GFN2-xTB/ALPB 轨道能响应（242/246 有效），不是实验 ε，
   也不是氧化还原 Gibbs 响应；先核对原始量定义。
5. **WP3B**：246 个 C1/C2 Li 配位层可做机制/趋势与 OR-P5 的独立确认设计，但 GFN2 轨道能
   不能当作 Repo A 的自由能；OR-P5 仍需独立确认。
6. **WP4**：独立验证样本先冻结；优先零新计算复用 ORCA239/246；新计算需预注册+功效分析。
7. **WP5/6/7**：描述符必须带定义/单位/协议/适用域/失效条件/泄漏风险/验证状态；不宣称
   可预测液相宏观性质。

## 7. 诚实边界

- 本 WP 只建立“有什么、覆盖多少、能不能比”的资源地图；**数据量不等于科学进展**。
- Repo B 的 976 行工作区改动和未提交 `docs/design03/` 仅被记录，不被引用为证据。
- 未启动任何新计算；H701–H703 保持 FAIL；OR-P6 保持 FAIL；T6 不启动。
