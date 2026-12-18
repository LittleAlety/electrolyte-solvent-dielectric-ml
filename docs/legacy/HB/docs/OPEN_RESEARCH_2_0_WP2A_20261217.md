# OPEN RESEARCH 2.0 / WP2A 报告：电子结构层级、绝对量级与相对排序（Q1）

- 日期：2026-12-17
- 问题归属：**Q1（孤立分子电子结构性质）**
- 预注册：`docs/OPEN_RESEARCH_2_0_PREREG_WP2A_20261217.md`（判据先冻结）
- 数据：Repo B @ `617be6c`（只读）+ Repo A WP-A1 导出；零新计算
- 脚本：`scripts/production/analysis/build_open_research_2_0_wp2a_electronic_levels.py`
- 输出目录：`outputs/physics_completion/open_research_2_0/wp2a_20261217/`

## 0. 判定汇总

| 假设 | 判据 | 结果 | 判定 |
|---|---|---|---|
| **H2A-1** | 5 量中 ≥4 个 ρ≥0.80 且 ≥3 个 MdAPE≥0.10（L0 vs L2） | 排序 5/5；量级 4/5 | **PASS** |
| **H2A-2** | ρ(IP)≥0.80 且 ρ(EA)≥0.80；ORCA 对实验 IP 的 MAE < GFN2 | ρ(IP)=0.869、ρ(EA)=0.898；MAE ORCA 0.202 vs GFN2 4.722 eV | **PASS** |
| **H2A-3** | `legal` 一致率≥0.90 且 κ≥0.60 | 一致率 0.955，κ=0.000（n=22，gas） | **FAIL** |
| **H2A-4** | 偶极/极化率/gap 中 ≥2 个几何效应中位 < 方法效应中位 | 几何更小 3/3 | **PASS** |

**注意**：H2A-1/H2A-2 的 PASS 只表示**相对排序可迁移**（按预注册口径），不表示绝对数值可互换；
H2A-3 FAIL 表示**态合法性不是层级稳健的**。

## 1. 关键数据质量发现（独立复算）

`outputs/b700/orca_r2scan3c_descriptors.csv` 的 `homo_lumo_gap_ev_v7` / `homo_lumo_gap_ev`
数值等于 GFN2 gap（例如 N-methylaniline: 3.7492 eV），**不是** ORCA r2SCAN-3c 的 HOMO–LUMO gap。
该表没有真正的 ORCA gap 列；`B703_method_comparison.csv` 的 `sp_gap_ev` 同样继承了这个值。

本 WP 从已提交的 ORCA 原始输出
`outputs/b700/B701_DFT/production_239/results_sp/jobs/<ik>/job.out` 的最终
`ORBITAL ENERGIES` 块重新解析了 239 个分子的 HOMO/LUMO/gap（零新计算），并验证：
- ORCA SP `geom.xyz` 与 B700 实际使用的 xTB 优化几何 `xtbopt.xyz` 匹配 **239/239**
  （max |Δ| = 5.0e-9 Å）；这验证了 GFN2/ORCA 比较确实固定在同一优化几何。
- 解析出的 GFN2 gap（优化几何 final-singlepoint 块）与 committed
  `xtb_descriptors_b100.csv` 的 `homo_lumo_gap_ev` 有 **239/239 不一致**：committed gap
  取的是优化前第一块（与 W21/W23 gas 值一致），而 ORCA SP 用优化几何。本 WP 统一用
  优化几何的 final-singlepoint 块，避免把“几何阶段差”误当“方法差”。
- 另有 8 个分子同时出现在 `w24_2`，其 ORCA gas HOMO/LUMO 与解析值一致（同一方法、同几何）。

→ **任何把 `homo_lumo_gap_ev_v7` 当 ORCA gap 使用的历史/下游分析都应视为口径错误并重算。**
本 WP 未改动 Repo B 历史文件，只在自己的输出里使用重新解析值。

## 2. H2A-1：GFN2 vs ORCA r2SCAN-3c（同 GFN2 几何，n=239）

| 量 | Spearman ρ | MdAPE | MedAE | 中位参考值（ORCA） | 排序达标 |
|---|---:|---:|---:|---:|---|
| HOMO | 0.896 | 0.738 | 4.640 eV | −6.345 eV | 是 |
| LUMO | 0.951 | 3.756 | 5.207 eV | −0.648 eV | 是 |
| gap | 0.971 | 0.164 | 0.838 eV | 5.619 eV | 是 |
| 偶极 | 0.928 | 0.183 | 0.263 D | 1.736 D | 是 |
| 极化率 | 0.991 | 0.074 | 4.960 a.u. | 79.415 a.u. | 是 |

- **排序**：5/5 量的 ρ≥0.80（0.896–0.991）。
- **绝对量级**：4/5 量的 MdAPE≥0.10（HOMO 0.74、LUMO 3.76、gap 0.17、偶极 0.18）；
  极化率 MdAPE 0.074（绝对量级相对最接近，但仍非可互换）。
- 辅助对照（描述性）：
  - gap GFN2 vs B3LYP：ρ=0.927，MdAPE=0.347（n=235）
  - 偶极 GFN2 vs B3LYP：ρ=0.909，MdAPE=0.223（n=235）
  - 偶极 B3LYP vs ORCA：ρ=0.987，MdAPE=0.074（n=235）→ B3LYP 与 ORCA 的偶极排序/量级都更接近
  - ORCA SP vs Opt：偶极 ρ=0.997/MdAPE 0.029；极化率 ρ=1.000/MdAPE 0.011；gap ρ=0.998/MdAPE 0.011

**解读**：排序可迁移性明显高于绝对量级；同一方法的 SP→Opt 变化很小，而 GFN2→ORCA
的绝对偏移很大（HOMO/LUMO 数 eV、gap 17%、偶极 18%）。**不能用 GFN2 绝对值代替
ORCA 绝对值，但可用 GFN2 做粗略排序。**

## 3. H2A-2：垂直 IP/EA（w24_2，GFN2 vs ORCA，gas）

有效配对 **27/28**。

| 量 | n | Spearman ρ | MedAE (eV) | MdAPE | 说明 |
|---|---:|---:|---:|---:|---|
| 垂直 IP | 27 | 0.869 | 4.801 | 0.457 | 排序相关，但 GFN2 绝对值高约 4.8 eV |
| 垂直 EA | 27 | 0.898 | 4.560 | 1.470 | 排序相关；参考值近 0，MdAPE 不稳定 |

- 实验 IP 锚点（`anchor_kind=exp`，n=20，gas）：
  - **ORCA MAE = 0.202 eV**，ρ(ORCA, exp)=0.947；
  - **GFN2 MAE = 4.722 eV**，ρ(GFN2, exp)=0.895。
- **EA 符号**：GFN2 正 19/27，ORCA 正 1/27，同号仅 **9/27**。
  → 排序虽相关，**EA 的绝对符号/数值跨层不可互换**；“排序相关”不等于“物理量可用”。

**解读**：GFN2 的垂直 IP/EA 只能作趋势/排序的低保真代理；任何涉及绝对氧化还原窗口、
EA 正负或“束缚态”的判断必须回到 ORCA 层或更高层。ORCA r2SCAN-3c 对实验 IP 的
绝对误差约 0.20 eV，远小于 GFN2 的 4.72 eV。这也是 WP2C 必须先解决 EA 定义/合法性
的原因。

## 4. H2A-3：电子态合法性跨层对照（n=22，gas）——FAIL

- 可检样本：预注册预期 22 分子 × {gas, smd_acetonitrile}=44 行；但 GFN2 legality 表
  只有 gas/thf/benzaldehyde/water，无 smd_acetonitrile；ORCA 表只有 gas/smd_acetonitrile。
  **共同介质只有 gas**，实际可检 22 行；判据未改。
- `legal`：一致率 **0.955**，Cohen **κ=0.000**（GFN2 合法 1/22，ORCA 合法 0/22）。
- `homo_bound`：一致率 0.955，κ=0.000（GFN2 1/22 为 1，ORCA 0/22）。
- `ea_positive`：一致率 **0.318**，κ≈0.000（GFN2 15/22 为 1，ORCA 0/22）。

**判定 FAIL**：κ<0.60（且 EA 正性判定严重不一致）。尽管“同意为非法”的比例高，但这是
由标签极不平衡造成的表面一致；不能据此说“合法性层级稳健”。**还原轴的态合法性必须
按层级分别报告**；ORCA 的 22 个 gas 态全部标记为非法（主要原因是 `homo`），这与
GFN2 的 `ea_positive` 多数为 1 形成尖锐冲突，交给 WP2C 深挖。

## 5. H2A-4：几何效应 vs 方法效应（n=239）

| 量 | 中位 \|方法效应\| | 中位 \|几何效应\| | 几何更小 |
|---|---:|---:|---|
| 偶极 | 0.263 D | 0.046 D | 是 |
| 极化率 | 4.960 a.u. | 0.891 a.u. | 是 |
| gap | 0.839 eV | 0.055 eV | 是 |

方法效应 = ORCA SP − GFN2（同为 GFN2 几何）；几何效应 = ORCA Opt − ORCA SP。
三项均为几何效应小于方法效应（约 4–15 倍）。**层级比较必须固定几何或分层**；
本 WP 的主比较（H2A-1/H2A-2）都固定在 GFN2 几何，未混合几何变化。

## 6. H2A-5（描述性）：Repo A 绝热 `S_f` vs ORCA 垂直 IP

- 重叠 18 个分子（Repo A 23 与 w24_2 28 的交集）。
- `S_f` vs ORCA **SMD(MeCN)** IP：n=18，ρ=**0.948**，median(S_f−IP)=**+0.091 eV**，
  median|差|=0.124 eV。
- `S_f` vs ORCA **gas** IP：ρ=0.950，median(S_f−IP)=−2.360 eV。
- 两者定义不同（绝热 Gibbs vs 垂直 dSCF），且方法不同（wB97X-D4/def2-TZVPD vs
  r2SCAN-3c/def2-mTZVPP）；此处只作描述。SMD 环境把 ORCA 垂直 IP 拉低到接近
  Repo A 的 SMD 绝热 S_f，但**不能据此把两者当同一量**。

## 7. 诚实结论

1. **排序比绝对量级更可迁移**（H2A-1 PASS；H2A-2 排序 PASS），但这是逐量成立的，
   不是“所有量、所有层都一样”：极化率的绝对 MdAPE 仅 0.074，已较接近。
2. **绝对数值跨层不可互换**：GFN2 的 HOMO/LUMO 差数 eV、IP 差 ~4.8 eV；
   偶极/gap 也有 17–18% 的中位相对偏差。任何绝对阈值、EA 正负、窗口判断必须用高层。
3. **态合法性层级不稳健（H2A-3 FAIL）**：GFN2 与 ORCA 对 `ea_positive` 的一致率仅 0.318。
   这是 WP2C“还原轴合法性”的直接入口。
4. **几何效应小于方法效应（H2A-4 PASS）**：层级比较应固定几何；跨层迁移研究优先
   控制几何，而不是把几何和方法混在一起。
5. 一个**数据质量修正**：B700 的 `homo_lumo_gap_ev_v7`/`sp_gap_ev` 不是 ORCA gap；
   使用它当 ORCA gap 的结论应重算。本 WP 已用原始 `job.out` 重新解析。
6. 零新计算；H701–H703、OR-P6、Gate 1、T6 的历史判定未变。

## 8. 下一步接口

- **WP2B**：用本 WP 的层级差异，检验排序稳定性边界（家族、能隙、方法、态、构象）；
  分子对不能当独立样本。
- **WP2C**：优先处理 EA 符号/`anion_unbound`/legality 的物理定义与层级冲突；
  在解决前不把 EA 用于还原窗口判断。
- **WP3B**：GFN2/ALPB 的 246 个 Li 配位层只能做趋势；OR-P5 仍需独立确认。
- **WP6**：向 Repo B 交接时，必须标注每个描述符的层级与“仅排序/可绝对”的适用域。
