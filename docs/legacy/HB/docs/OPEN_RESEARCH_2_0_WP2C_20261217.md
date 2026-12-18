# OPEN RESEARCH 2.0 / WP2C 报告：还原轴状态合法性与可判定性（Q1）

- 日期：2026-12-17
- 问题归属：**Q1（孤立分子电子结构性质；还原轴）**
- 预注册：`docs/OPEN_RESEARCH_2_0_PREREG_WP2C_20261217.md`
- 数据：Repo B @ `617be6c`（只读），零新计算
- 脚本：`scripts/production/analysis/build_open_research_2_0_wp2c_reduction_axis.py`
- 输出：`outputs/physics_completion/open_research_2_0/wp2c_20261217/`

## 0. 判定汇总

| 假设/规则 | 判据 | 结果 | 判定 |
|---|---|---|---|
| **H2C-1** | GFN2 的 legal 比例与 EA 中位数随 ε 非减 | legal 比例 0.211 → 0.626 → 0.626 → 0.654；EA 中位 1.75 → 3.57 → 3.77 → 4.07 eV | **PASS** |
| **H2C-2** | ORCA gas legal≥5 且跨层 legal 一致率≥0.90、κ≥0.60 | ORCA gas legal **0/28**；paired 22：GFN2 1/22、ORCA 0/22，一致率 0.955、κ 0.000 | **FAIL** |
| **H2C-3** | GFN2 的 `bound` 与 `EA>0` 一致率≥0.90 | 全体 **0.877**；gas 仅 0.588 | **FAIL** |
| **H2C-4** | 弥散基组 / 波函数稳定性证据 | 在本次审计的还原态数据与生成脚本中**均无**（`MISSING_NOT_COMPUTED`） | 硬缺口 |
| 可靠还原轴（决策规则） | legal≥5 ∧ 跨层一致 ∧ EA-束缚自洽 ∧ 弥散/稳定性证据 | 多条不满足 | **不可判定** |

## 1. GFN2 四介质：合法还原态集合（246 分子）

定义：`legal = geom_ok ∧ anion_unbound=no ∧ EA>0`；EA 为中性几何上的垂直 dSCF 差。

| 介质 | ε | n | geom_ok | unbound=yes | bound | EA>0 | legal | legal 比例 | EA 中位 (eV) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| gas | 1.0 | 246 | 241 | 188 | 53 | 151 | 52 | 0.211 | 1.75 |
| thf | 7.58 | 246 | 242 | 86 | 156 | 159 | 154 | 0.626 | 3.57 |
| benzaldehyde | 18.0 | 246 | 242 | 87 | 155 | 160 | 154 | 0.626 | 3.77 |
| water | 80.4 | 246 | 241 | 80 | 161 | 169 | 161 | 0.654 | 4.07 |

**H2C-1 PASS**：高介电环境显著稳定阴离子（未束缚数 188→80，legal 52→161，EA 中位 1.75→4.07）。这与“连续介质影响态合法性”一致；但只说明 GFN2 层的环境趋势，不能说明 GFN2 的绝对值正确。

## 2. ORCA 层（w24_2，28 分子）

| 介质 | n | geom_ok | unbound=yes | bound | EA>0 | legal | legal 比例 | EA 中位 (eV) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| gas | 28 | 27 | 27 | 0 | 1 | 0 | 0.000 | −2.83 |
| SMD(MeCN) | 28 | 27 | 19 | 8 | 6 | 4 | 0.143 | −0.70 |

- ORCA gas 27 个有效分子**全部** `anion_unbound=yes`；EA 中位 −2.83 eV。
- SMD 把部分阴离子拉回束缚（unbound 27→19，bound 0→8），但 legal 仍仅 4/28。
- 与 22 个 paired registry 分子的交集：GFN2 legal 1/22、ORCA legal 0/22；SMD 配对 2/22。

## 3. 跨层 paired（22 个 gas 分子）

- legal：GFN2 1/22、ORCA 0/22；一致率 0.955、Cohen κ 0.000。
- `ea_positive`：一致率 0.318、κ≈0.000（GFN2 15/22 为正，ORCA 0/22 为正）。
- 结论：**ORCA 层没有足够的合法还原态（gas 0/22，SMD 也仅 4/28 / 配对 2/22）以支撑还原轴**；跨层一致率/κ 也不满足预注册门槛。

## 4. EA 符号 vs 阴离子束缚态（H2C-3）——FAIL

GFN2 全体 246×4 行：`bound == ea_pos` 的一致率 **0.877**（阈值 0.90）。

| 介质 | n | 一致率 | unbound=yes | EA>0 | legal |
|---|---:|---:|---:|---:|---:|
| gas | 240 | **0.588** | 188 | 151 | 52 |
| thf | 240 | 0.979 | 86 | 159 | 154 |
| benzaldehyde | 241 | 0.975 | 87 | 160 | 154 |
| water | 241 | 0.967 | 80 | 169 | 161 |

- **Gas 尤其严重**：大量“阴离子 HOMO 已未束缚（>0）”的分子同时给出 **EA>0**。
  例如 N-methylaniline（gas）：anion HOMO +0.4388 eV，但 EA=2.67 eV。
- 这说明“阴离子 HOMO 符号”“dSCF EA 符号”“legal 门禁”不是同一物理量的等价表达；
  在 gas 相用 GFN2 的 EA>0 去认定“束缚还原态”是不可靠的。

## 5. 状态身份 / 几何 / 缺失证据

- **电荷/多重度**（领域定义）：neutral 0/1、cation +1/2、anion −1/2；
  `state_identity_audit.csv` 记录了来源。电荷与自旋多重度本身在生成脚本中明确定义。
- **几何失败**：GFN2 gas 5、thf 4、benzaldehyde 4、water 5；ORCA gas 1、SMD 1。
  几何 QC 只覆盖生成时的阴离子相位状态，不是更严格的稳定性/弛豫验证。
- **缺失证据（不猜）**：
  - 弥散基组敏感性：**MISSING_NOT_COMPUTED**
  - 波函数稳定性分析（/STAB、二阶稳定化等）：**MISSING_NOT_COMPUTED**
  - 绝热 EA（含几何弛豫/ZPE）：**MISSING_NOT_COMPUTED**
  - 显式溶剂 EA：**MISSING_NOT_COMPUTED**
- 关键词审计只覆盖本次还原态数据与生成脚本
  （`w23_redox_dscf_layer.csv`、`w24_2_orca_dft_layer.csv`、legality registry、
  `w23_redox_dscf.py`、`w24_2_orca_dft.py`、`w33_bound_state_gate.py`），
  不是全仓库全文检索；但足以说明**当前还原轴产物没有这些证据**。

## 6. 最终判定：可靠还原轴是否建立？

按预注册决策规则，逐条检查：

| 条件 | 结果 |
|---|---|
| legal 子集 ≥5（ORCA 层） | **否**（gas 0/28，SMD 4/28；配对 gas 0/22） |
| 跨层 legal 一致率≥0.90 且 κ≥0.60 | **否**（一致率 0.955 但 κ=0） |
| EA 与阴离子束缚态自洽率≥0.90 | **否**（0.877；gas 0.588） |
| 弥散基组证据 | **否**（MISSING） |
| 波函数稳定性证据 | **否**（MISSING） |

→ **可靠还原轴未建立，保留“不可判定”。**

- GFN2 的 legal 子集（gas/thf/benzaldehyde/water = 52/154/154/161）只能作为
  **条件性描述**，不能当作已在更高层验证的还原轴。
- 不得用扩大样本/把 GFN2 合法子集补到 ORCA 层来“解决”问题；必须先在定义域上补齐：
  弥散基组、波函数稳定性、绝热/显式溶剂 EA，以及更多分子的 ORCA 层合法性。
- 本轮未启动任何新计算；H701–H703、OR-P6、Gate 1、T6 历史判定不变。

## 7. 对后续的硬约束

1. **WP3B / OR-P5**：Li 配位与还原轴讨论必须区分“GFN2 条件性趋势”与“ORCA 层绝对判定”；
   不得把 GFN2 的 EA>0 当作 Bound 的充分证据。
2. **WP4**：独立验证若涉及还原轴，必须先冻结层级与态合法性定义；在弥散/稳定性证据补齐前，
   只报告“条件性排序”，不给绝对 EA/窗口结论。
3. **WP6**：向 Repo B 交接时，`EA` 只能标注为“中性几何垂直 dSCF（无弥散/无弛豫/无 ZPE）”，
   并标注“与 anion HOMO 判据不一致”的失效条件；不得作为可靠的还原稳定性标签。
4. **不要**把“246 个分子有 GFN2 层数据”写成“还原轴已有 246 个可靠样本”。
