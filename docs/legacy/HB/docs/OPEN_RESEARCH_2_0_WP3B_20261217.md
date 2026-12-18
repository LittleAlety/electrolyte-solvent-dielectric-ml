# OPEN RESEARCH 2.0 / WP3B 报告：Li⁺ 配位响应与独立同层检验（Q2）

- 日期：2026-12-17
- 问题归属：**Q2（化学环境如何改变电子结构；Li⁺ 配位）**
- 预注册：`docs/OPEN_RESEARCH_2_0_PREREG_WP3B_20261217.md`
- 数据：Repo A WP-A1 的 23 分子响应表 + Repo B @ `617be6c`（只读）246 分子 GFN2 层；
  零新计算
- 脚本：`scripts/production/analysis/build_open_research_2_0_wp3b_li_shift.py`
- 输出：`outputs/physics_completion/open_research_2_0/wp3b_20261217/`

## 0. 判定汇总

| 假设 | 判据 | 结果 | 判定 |
|---|---|---|---|
| **H3B-1** 同层 orbital vs dSCF IP 一致（gas，独立） | ρ≥0.90 且 median\|D_orb−D_IP\|<0.5 eV | ρ=0.932，median 差=0.234 eV（n=198） | **PASS** |
| **H3B-2** 4 介质稳健（独立） | ≥3/4 介质满足同一判据 | **4/4** | **PASS** |
| **H3B-3** Repo A 恒等式闭合 + Li 效应为正 | 闭合 <1e-5 eV 且 D_coord>0 ≥20/23 | max 残差 1e-6 eV；22/23 为正 | **PASS** |
| **H3B-4** OR-P5 独立自由能确认 | 需要独立 Gibbs 数据 | 246 样本无 Gibbs | **NOT_TESTED**（未确认） |

## 1. 同层 orbital vs 垂直 dSCF IP（独立样本）

- 预注册独立集：W21-246 排除 Repo A 23 重合（19 个）后的 **227** 个；
  因各介质状态缺失，有效 n=198–200（不插补）。
- `D_orb = HOMO_free − HOMO_Li`（GFN2/ALPB 轨道能差）；
  `D_IP = IP_C1 − IP_free`（GFN2 垂直 dSCF 总能差，C1=[LiM]+）。
- 两者都是 **GFN2 气相/ALPB 量，不是 Gibbs 自由能**。

| 介质 | n | Spearman ρ | median\|D_orb−D_IP\| (eV) | mean D_orb | mean D_IP | 符号冲突 |
|---|---:|---:|---:|---:|---:|---:|
| gas | 198 | 0.932 | 0.234 | 4.044 | 3.944 | 0 |
| thf | 198 | 0.904 | 0.141 | 1.061 | 0.982 | 0 |
| benzaldehyde | 198 | 0.928 | 0.160 | 1.068 | 0.975 | 0 |
| water | 200 | 0.915 | 0.118 | 0.571 | 0.484 | **11** |

- 全 246（次要）：gas ρ=0.927、thf 0.901、benzaldehyde 0.926、water 0.912。
- **H3B-1/2 PASS**：在 GFN2 同层，Li 配位引起的轨道位移与垂直 dSCF IP 位移高度相关、
  中位差 0.12–0.23 eV。
- 但 water 介质有 11/200 个符号冲突（两量都近 0 时）；**高相关不等于符号总是相同**。
- 重要对照：这与 OR-P5 的“自由能 vs 轨道”r=0.382 完全不同。原因不能简单归为
  “轨道 vs IP 定义”：在同层 GFN2 下二者很接近；OR-P5 的差异涉及 **Gibbs/热修正、
  构象系综、方法/相**等。该判断仍是逻辑推论，不是自由能确认。

## 2. Repo A 热力学闭合与 D_coord（23 分子）

- 闭合：`D_coord = D_elec + D_thermal − D_ens`；23 分子最大残差 **1e-6 eV**。
  （主集 12 为系综；扩展 11 的 D_ens=0 为构造性 0。）
- `D_coord > 0`：**22/23**（PS 为 −0.0987 eV 是例外）；中位 0.591 eV，
  范围 −0.099 – 1.791 eV。
- **注意**：闭合是精确热力学/代数恒等式，不是预测发现；`dG_attach(cation) −
  dG_attach(neutral) = D_coord` 同样是恒等式（Li⁺ 参考在差值中抵消）。
- 物理含义：Li⁺ 配位在 22/23 个分子上提高了氧化自由能（D_coord>0），但这是**平衡/绝热
  Gibbs 自由能**的差，不是实验起始电位或真实电化学窗口。

## 3. 与 OR-P5 的关系（必须诚实）

- OR-P5（n=23，自由能 vs Koopmans 轨道）仍为 **EXPLORATORY**：r=0.382、比值 1.37、
  PS 符号冲突。该历史结果**没有被本 WP 确认或升级**。
- 本 WP 做的是**独立分子（227）+ 同层 GFN2** 的 orbital vs 垂直 dSCF IP 对照：
  结果一致（PASS）。它不是 Gibbs 自由能，也不能替代 OR-P5 的独立确认。
- **独立自由能确认仍需要**：独立分子样本 + 同一热力学协议下的绝热 Gibbs S_f/S_Li
  （或至少 SMD+AnFreq 的 Li 态自由能）+ 冻结判据。本 WP 不启动新计算。
- 不得把 `D_IP` 叫作 `D_coord`，不得把 `D_orb` 当作自由能，不得把两者外推到窗口。

## 4. 物理解释与分类

| 类别 | 内容 | 是否可用于预测 |
|---|---|---|
| 精确恒等式 | `D_coord = S_Li−S_f`；`= dG_attach(+) − dG_attach(0)`；`= D_elec+D_thermal−D_ens` | 否（只是核算） |
| 同层物理近似 | GFN2 垂直 dSCF IP 位移 ≈ GFN2 轨道位移（本 WP 独立 227 验证） | 仅在该层/该几何/该量 |
| 经验/历史探索 | OR-P5：自由能 vs 轨道（n=23, r=0.382） | 仍为 EXPLORATORY，未确认 |
| 未验证 | Gibbs 自由能 vs 轨道的独立样本关系 | 否 |

## 5. 诚实结论

1. 同层 GFN2 下，轨道与垂直 dSCF IP 对 Li 配位的响应高度一致（H3B-1/2 PASS）；
   这**缩小了** OR-P5 差异的可能来源：不能仅归因于“轨道 vs IP 定义”。
2. 但 OR-P5 的**自由能**关系仍未独立确认（H3B-4 NOT_TESTED）；本 WP 不能把它升级。
3. Repo A 的 D_coord 恒等式闭合、22/23 为正；这是精确关系/符号事实，不是预测理论。
4. 结论仅限 GFN2/ALPB 同层与 Repo A 的 23 分子协议；不能外推到实验 ε/窗口/液相。
5. 未启动新计算；H701–H703、OR-P6、Gate 1、T6 历史判定不变。

## 6. 下一步接口

- **WP4**：若要确认 OR-P5，必须选独立分子（避免 A23/W21 重合）并计算同一协议的
  Li 态绝热 Gibbs；本 WP 只提供独立同层证据与缺口。
- **WP3D**：C1/C2 显式微溶剂化层可检验“第一配位壳层”是否是本 WP 同层一致性的来源。
- **WP6**：向 Repo B 交付 Li 配位描述符时，必须标注 `D_orb`、`D_IP`、`D_coord` 的
  层级与“不是 Gibbs/不是实验”的适用域。
