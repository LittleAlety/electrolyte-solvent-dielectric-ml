# OPEN RESEARCH 2.0 / WP3A 报告：连续介电环境响应（Q2）

- 日期：2026-12-17
- 问题归属：**Q2（化学环境如何改变电子结构）**
- 预注册：`docs/OPEN_RESEARCH_2_0_PREREG_WP3A_20261217.md`
- 数据：Repo B @ `617be6c`（只读），零新计算；`w23_orbital_medium_layer.csv`（246 分子，
  GFN2-xTB/ALPB，free/Li × gas/thf/benzaldehyde/water）与
  `w23_redox_dscf_layer.csv`（同 246 分子的垂直 dSCF IP/EA）。
- 脚本：`scripts/production/analysis/build_open_research_2_0_wp3a_dielectric_response.py`
- 输出：`outputs/physics_completion/open_research_2_0/wp3a_20261217/`

## 0. 判定汇总

| 假设 | 判据 | 结果 | 判定 |
|---|---|---|---|
| **H3A-1** 饱和型优于线性 ε | ≥5/6 组合饱和型（Born/Onsager）中位 RMSE < 线性 ε | **6/6** 达标 | **PASS** |
| **H3A-2** 不同电子态的最优形式不同 | ≥2/3 量的最优形式在 free/Li 间不同 | 仅 **1/3**（gap）；HOMO/LUMO 相同 | **FAIL** |
| **H3A-3** 环境改变 free 态排序 | ≥1 个 free 量 gas vs water 的 ρ<0.95 或 Top-10 变 | ρ=0.984/0.993/0.998，Top-10 全同 | **FAIL** |
| **H3A-4** Li 配位态环境敏感性更大 | ≥2/3 量 Li 中位幅度 > free | **3/3** | **PASS** |
| **H3A-5** 轨道响应 vs 垂直 IP 不可互换 | ratio 不在 [0.8,1.2] 或 ρ<0.80 | ratio=**32.2**，ρ=**−0.291**（n=239） | **PASS** |

有效样本：free 240/246、Li 236/246（要求 gas + 3 介质状态均 ok）；预计算 delta 与本 WP
计算不一致 0 处。

## 1. 响应形式（Born / Onsager / linear ε）

每个分子用 3 个非气介质点拟合过原点单参数模型 `ΔX = b f(ε)`：
Born `1−1/ε`、Onsager `(ε−1)/(2ε+1)`、线性 `ε−1`；表中为分子中位 RMSE（eV）。

| 状态 | 量 | n | Born | Onsager | linear ε | 最优饱和形式 | 饱和<线性 |
|---|---|---:|---:|---:|---:|---|---|
| free | HOMO | 240 | 0.039 | 0.039 | 0.050 | born | 是 |
| free | LUMO | 240 | 0.041 | 0.040 | 0.052 | onsager | 是 |
| free | gap | 240 | 0.014 | 0.014 | 0.017 | born | 是 |
| Li | HOMO | 236 | 0.166 | 0.185 | 2.041 | born | 是 |
| Li | LUMO | 236 | 0.285 | 0.253 | 2.270 | onsager | 是 |
| Li | gap | 236 | 0.139 | 0.133 | 0.220 | onsager | 是 |

- **H3A-1 PASS**：饱和型在 6/6 组合优于线性 ε；Li 态的线性 ε 误差尤其大（2.04/2.27 eV）。
- **H3A-2 FAIL**：HOMO 两项都是 Born、LUMO 两项都是 Onsager；只有 gap 是 free Born / Li Onsager。
  → **不能声称“free 与 Li 各有统一的最优响应形式”**；free 态 Born/Onsager 差异本身也极小
  （0.039 vs 0.039、0.041 vs 0.040、0.014 vs 0.014）。

## 2. 环境对排序的影响（gas vs water）

| 状态 | 量 | n | Spearman ρ [95% CI] | Top-10 Jaccard | Top-10 改变 |
|---|---|---:|---|---:|---|
| free | HOMO | 240 | 0.984 [0.974,0.990] | 1.000 | 否 |
| free | LUMO | 240 | 0.993 [0.987,0.996] | 1.000 | 否 |
| free | gap | 240 | 0.998 [0.997,0.999] | 1.000 | 否 |
| Li | HOMO | 236 | 0.847 [0.794,0.890] | 0.818 | 是 |
| Li | LUMO | 236 | 0.849 [0.789,0.896] | 0.667 | 是 |
| Li | gap | 236 | 0.829 [0.770,0.874] | 0.818 | 是 |

- **H3A-3 FAIL（按预注册只判 free 态）**：free 态排名从 gas 到 water 几乎不变
  （ρ≥0.984，Top-10 全同）。**但不能把这一结论推广到 Li 态**：Li 态 ρ≈0.83–0.85，
  Top-10 明显改变（Jaccard 0.67–0.82）。这是本 WP 最需要强调的边界。
- Li 态的排名变化在描述上存在，但预注册 H3A-3 只对 free 态判定；为避免事后改判，
  我们保留 free FAIL，同时把 Li 结果作为独立描述报告。

## 3. Li 配位态 vs free 的环境敏感性

| 量 | n | 中位幅度 free (eV) | 中位幅度 Li (eV) | 差 Li−free [95% CI] | Li 更大 |
|---|---:|---:|---:|---|---|
| HOMO | 234 | 0.062 | 3.225 | 3.163 [3.105,3.203] | 是 |
| LUMO | 234 | 0.081 | 3.711 | 3.630 [3.603,3.664] | 是 |
| gap | 234 | 0.034 | 0.470 | 0.437 [0.383,0.491] | 是 |

- **H3A-4 PASS**：Li 配位态的环境敏感性比 free 大 1–2 个数量级（HOMO 3.225 vs 0.062 eV）。
- 含义：**“Li 配位”不是 free 分子的附带小修正，而是独立且更强的环境维度**；在筛选/迁移中
  必须把 free 与 Li 态分开报告。
- 幅度定义：`mean_m |X(m)−X(gas)|`（3 个介质）。free 的幅度很小，说明 GFN2/ALPB 对中性
  溶剂 free 轨道能的介电响应很弱（这不是“无响应”，而是该层该量的响应小）。

## 4. 轨道响应 vs 垂直 IP 响应（H3A-5）

- 样本 n=239（free 且 redox 层 gas/water 有效）。
- `median|r_HOMO| = 0.070 eV`；`median|r_IP| = 2.243 eV`；比值 **32.2**；
  `Spearman(r_HOMO, r_IP) = −0.291`。
- **H3A-5 PASS**：轨道环境响应与垂直 IP 响应不可互换。
- **关键边界**：这里的 IP/EA 是 GFN2 垂直 dSCF（固定几何、无 ZPE/热校正），**不是
  Gibbs 自由能**；本层没有氧化还原 Gibbs 的介质响应，不能与轨道响应合并，更不能当作
  电化学窗口或液相溶剂化自由能。

## 5. 家族差异（描述性）

free HOMO 中位幅度（eV）：

| 家族 | n | 中位幅度 |
|---|---:|---:|
| ionic_liquid_or_salt | 16 | 0.360 |
| linear_carbonate | 3 | 0.175 |
| ester | 15 | 0.163 |
| cyclic_carbonate | 3 | 0.099 |
| halogenated | 14 | 0.093 |
| ether | 31 | 0.078 |
| nitrile | 16 | 0.073 |
| alcohol | 52 | 0.045 |
| amine | 6 | 0.043 |
| aromatic_hydrocarbon | 29 | 0.041 |
| other | 46 | 0.031 |
| amide | 3 | 0.022 |

- 离子液体/盐的响应幅度最大（0.360），酯/线性碳酸酯次之，醇/芳烃/“other”很小；
  这是描述性，未做家族匹配或确认性检验。
- 样本内部分家族 n=3；不能外推。

## 6. 诚实结论

1. **饱和型响应函数优于线性 ε（H3A-1 PASS）**，但 Born 与 Onsager 在 free 态几乎不可区分
   （H3A-2 FAIL），所以不能宣称“存在唯一正确的 Born/Onsager 形式”。
2. **free 态轨道排序对 gas→water 稳定（H3A-3 FAIL 即“环境不改变排序”在 free 成立）**，
   但 **Li 态排序不稳定**（ρ≈0.83–0.85）——不能把 free 的稳定性推广到 Li 态或 redox 轴。
3. **Li 配位态响应远强于 free（H3A-4 PASS）**；环境维度必须分开。
4. **轨道响应 ≠ 垂直 IP 响应（H3A-5 PASS；比值 32、ρ=−0.29）**；且二者都不是 Gibbs
   自由能。WP3A 的结论只适用于 GFN2/ALPB 的轨道能与垂直 dSCF，不是液相 ε 或电化学窗口。
5. 未启动新计算；H701–H703、OR-P6、Gate 1、T6 历史判定不变。

## 7. 下一步接口

- **WP3B**：Li 配位响应与 OR-P5 独立确认；本 WP 的 Li 态强响应支持将 Li 配位作为独立维度，
  但不能替代自由能层面的确认。
- **WP3C**：OR-P6 的 66 对系综边界；与本 WP 的“free 排序稳定、Li 排序不稳”对照。
- **WP6**：向 Repo B 交接时必须标注：轨道响应的 ε 函数形式、free/Li 差异、以及
  “不是 Gibbs/不是实验 ε”的适用域。
