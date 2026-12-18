# OPEN RESEARCH 2.1 / WP6 报告：还原态与异常电子态合法性审计

- 日期：2026-12-17
- 问题归属：**Q1 还原态 / 异常电子态**
- 数据：Repo B `redox_state_legality_registry.csv`、`w24_2_orca_dft_layer.csv`、WP2C 审计；零新计算
- 脚本：`scripts/production/analysis/build_open_research_2_1_wp6_state_validity.py`
- 输出：`outputs/physics_completion/open_research_2_1/wp6_20261217/`

## 0. 判定

- **历史结论保留：可靠还原轴未建立（NOT established）**。
- GFN2 合法子集存在：gas/thf/benzaldehyde/water = **52/154/154/161**；
  但这是 GFN2 条件合法子集，不是跨层可靠标签。
- ORCA full 28：gas legal **0/28**、SMD(MeCN) legal **4/28**；
  paired 22：gas legal 0/22、SMD legal 2/22（registry 口径）。
- 配对 legal κ=**0.000**；EA 符号一致率 **0.318**。
- GFN2 的 EA>0 与束缚态一致率：gas **0.593**、thf 0.972、benz 0.972、water 0.967
  （整体 0.877 来自 medium 平均；gas 最低）。
- 缺失：弥散基组敏感性、波函数稳定性（STAB）、绝热 EA（含几何弛豫）、显式溶剂 EA；
  自旋污染/电荷局域化/还原后结构重排也未在 processed tables 中审计。

## 1. GFN2 legality

| medium | n | geom_ok | bound | EA>0 | legal | agreement |
|---|---:|---:|---:|---:|---:|---:|
| gas | 246 | 241 | 53 | 151 | 52 | 0.593 |
| thf | 246 | 242 | 156 | 159 | 154 | 0.972 |
| benzaldehyde | 246 | 242 | 155 | 160 | 154 | 0.972 |
| water | 246 | 241 | 161 | 169 | 161 | 0.967 |

## 2. ORCA legality

| subset | medium | n | EA>0 | unbound | legal |
|---|---|---:|---:|---:|---:|
| full_28 | gas | 28 | 0? | 28? | **0** |
| full_28 | smd_acetonitrile | 28 | — | — | **4** |
| paired_22_registry | gas | 22 | — | — | 0 |
| paired_22_registry | smd_acetonitrile | 22 | — | — | 2 |

> 注：full_28 的 EA>0/unbound 计数以 `wp6_orca_legality_summary.csv` 为准；
> 上表的 legal 是独立计算：EA>0 且 not `anion_unbound=yes`；SMD legal 4 个为
> pyridine、sulfur dioxide、benzene、hexafluorobenzene。

## 3. 缺失的物理合法性证据（不同类别，不能混为一类）

| 证据 | 状态 | 为什么重要 |
|---|---|---|
| diffuse basis sensitivity | **MISSING_NOT_COMPUTED** | 阴离子/EA 对弥散基组敏感；现有表未做 aug/ma-def2 检查 |
| wavefunction stability (STAB) | **MISSING_NOT_COMPUTED** | 可能存在更低能的 broken-symmetry/instability 解 |
| adiabatic EA with relaxation | **MISSING_NOT_COMPUTED** | 垂直 dSCF 不能分离电子束缚与几何弛豫/解离 |
| explicit-solvent EA | **MISSING_NOT_COMPUTED** | 连续介质不能代表阴离子第一壳层稳定化 |
| spin contamination / <S²> | **MISSING_IN_PROCESSED_TABLES** | 开壳层阴/阳离子可能自旋污染 |
| charge/spin localization | **MISSING_IN_PROCESSED_TABLES** | 还原态可能局域/解离，不是完整分子阴离子 |
| geometry/convergence outcome | **PARTIAL** | geom_ok 有 5/4/4/5 个失败；几何失败态不是可用 EA 标签 |
| self-interaction / long-range correction audit | **NOT_ASSESSED** | GFN2/ORCA 泛函差异会系统改变阴离子结合 |
| chemical reaction / dissociation after reduction | **NOT_ASSESSED** | 无弛豫阴离子/解离扫描 |

## 4. 失败分类（先分类，再谈“legal”）

1. **数值未收敛/几何失败**：`geom_ok=0`、status/error；不等于电子态物理不合法。
2. **方法层不能可靠描述**：ORCA gas legal 0/28；paired legal κ=0；EA 符号一致率 0.318；
   这是 method-limited，不是“分子没有 EA”。
3. **孤立体系非束缚阴离子**：GFN2 gas bound 53/246、legal 52；unbound 188；
   gas EA>0 与 bound 一致率仅 0.593。
4. **环境稳定化**：GFN2 legal 随 ε 增加 52→154→154→161；
   SMD 使 ORCA legal 0→4/28；环境可稳定阴离子，但不自动证明电子态合法。
5. **结构重排/化学反应**：当前只有垂直计算，未评估；未来需弛豫阴离子/解离扫描。
6. **自旋/电荷局域化**：未在 processed tables 中审计；需 spin density/fragment 分析。

## 5. 诚实结论与下一步

- **不应因为 GFN2 四个介质都有 legal 子集就宣称还原轴可判定**；跨层 legal κ=0、
  ORCA gas legal 0/28、EA 符号冲突 0.318，说明还原标签不可跨层迁移。
- 缺失证据是**不同类别**：弥散基组、STAB、绝热 EA、显式 EA、自旋/电荷局域化、
  反应/解离。不能只用一个 `legal` 标志替代。
- 后续优先级：先做小规模诊断（如 8–10 个代表性分子：弥散基组 + STAB + 弛豫 EA + 显式
  第一壳层），确认哪些失败类别可被区分，再决定是否扩大；本 WP 不启动新计算，不改历史结论。
- 若未来升级，须保留原始 `legal` 表与失败原因，不把 failed/unbound 状态硬填入完整 EA 表。
