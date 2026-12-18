# OPEN RESEARCH 2.1 / WP7 报告：显式局域环境与多体响应

- 日期：2026-12-17
- 问题归属：**Q2 显式局域环境 / 多体响应**
- 数据：Repo A `explicit_solvation`（C2 LiMR、tier1 method-axis、step0）与 Repo B C1/C2 layer；零新计算
- 脚本：`scripts/production/analysis/build_open_research_2_1_wp7_explicit.py`
- 输出：`outputs/physics_completion/open_research_2_1/wp7_20261217/`

## 0. 核心结论

1. **C2 `S_LiR` 仍为 PROVISIONAL**：
   - DME/DOL/SL 的 Δ(S_LiR−S_Li) = −0.214/+0.178/−0.708 eV；
   - DEC 的 LiMR+ **MISSING_STATE**，不能插补；
   - S_LiR 比 S_Li 多一个 DME（组成不同），不是纯“连续介质 vs 显式”的溶剂化自由能。
2. **现有 S2/S4 method audit 表明 C2 不 method-robust**：
   - S2=wB97X-D4/def2-TZVPD、S4=PBE0-D4/def2-TZVPD 冻结几何 SP；
   - D 变化 0.36–1.49 eV，h_method 0.18–0.74 eV；
   - 配对层面 **DEC|SL 的 C2 方法轴 D 符号翻转**（+0.957→−0.169），DME|DOL 保持同号。
3. **Repo B C1→C2 第二壳层显著改变 IP/EA/排序**（GFN2/ALPB）：
   - gas 中位 |ΔIP|=1.369、|ΔEA|=0.893 eV；Top-10 J=0.667/0.667；
   - 但这是 GFN2/ALPB 的 2:1 antipodal，不是 ORCA/Gibbs。
4. **配位竞争**：step0 12 分子 × 3 leg，36/36 xtb ok；DME 挤掉 M **0/12**。
5. **非加和不可识别**：当前没有同参考态/同协议的 A、B、AB 显式簇；C1→C2 只是单个第二壳层增量；
   配位数只有 1/2 两级，无阈值扫描。`Δ_nonadditive` 不能从现有数据估计。

## 1. 显式第一壳层 C2

| 分子 | S_Li implicit | S_LiR explicit | Δ | status | n(+)/n(2+) |
|---|---:|---:|---:|---|---|
| DEC | 8.448 | NA | NA | MISSING_STATE | 0/3 |
| DME | 7.621 | 7.407 | −0.214 | COMPUTED | 1/4 |
| DOL | 7.407 | 7.585 | +0.178 | COMPUTED | 3/2 |
| SL | 8.251 | 7.543 | −0.708 | COMPUTED | 3/2 |

- DME|DOL 稳健翻转（|ΔS_LiR|=0.178>0.05）；DOL|SL 的 |D_S_LiR|=0.042<0.05 地板，仍 UNSOLVED。
- 组成差异（多一个 DME）与热力学循环差异使 ΔS 不能解释为“纯显式 vs 隐式”自由能。
- DEC 的缺失不是数值收敛问题，而是 LiMR+ 缺少可接受极小点；需重新优化/搜索才能补。

## 2. S2/S4 method audit（冻结几何 SP）

| 分子 | D_S2 (eV) | D_S4 (eV) | Δ(S4−S2) | h_method | sign flip |
|---|---:|---:|---:|---:|---|
| DEC | 9.310 | 7.821 | −1.490 | 0.745 | no |
| DME | 8.164 | 7.677 | −0.487 | 0.244 | no |
| DOL | 8.331 | 7.855 | −0.476 | 0.238 | no |
| SL | 8.354 | 7.990 | −0.364 | 0.182 | no |

- 配对层面：`DEC|SL` D 由 +0.957（S2）变为 −0.169（S4），符号翻转；
  `DME|DOL` D 为 −0.166（S2）与 −0.178（S4），同号。
- 这说明 C2 的 S_LiR 响应对 functional/method 很敏感；历史 PROVISIONAL 状态是必要的，
  不能凭单层 S2 或单层 S4 宣布排序/机理成立。
- 注意：这些是冻结几何 SP 的方法轴，不是完整 AnFreq/ensemble 方法轴；不能替代完整 method audit。

## 3. Repo B C1→C2 第二显式溶剂（GFN2/ALPB）

| medium | n | median |ΔIP| | median |ΔEA| | ρ_IP | ρ_EA | Top-10 J_IP | Top-10 J_EA |
|---|---:|---:|---:|---:|---:|---:|---:|
| gas | 203 | 1.369 | 0.893 | 0.963 | 0.913 | 0.667 | 0.667 |
| thf | 207 | 0.507 | 0.623 | 0.972 | 0.925 | 0.818 | 0.429 |
| benzaldehyde | 203 | 0.545 | 0.627 | 0.976 | 0.929 | 1.000 | 0.667 |
| water | 208 | 0.341 | 0.466 | 0.977 | 0.924 | 0.818 | 0.818 |

- gas 中位 |ΔIP|=1.369、|ΔEA|=0.893 eV，Top-10 Jaccard=0.667/0.667 → 第二壳层在 GFN2 层
  也显著改变响应与排序。
- **不能与 Repo A ORCA C2 混算**：方法、态/组成、垂直 vs Gibbs 定义不同。
- C1→C2 是“第二壳层增量”，不是“非加和项”；不能直接代入 `Δ_AB−Δ_A−Δ_B`。

## 4. 配位竞争与 step0

- 12 分子 × 3 leg = 36/36 xtb ok；DME 挤掉 M 的次数 **0/12**；
  leg verdict 全 `M_BOUND_R_BOUND`。
- 这只说明在 step0 GFN2 构型筛选中 DME 未取代 M；不等于真实液相配位 population。

## 5. 非加和性/配位数阈值：当前不可识别

| 评估 | 可识别？ | 原因 | 需要的对照 |
|---|---|---|---|
| C2 显式 vs 隐式 S_Li | 否 | 组成多一个 DME，热力学循环不同 | 同组成、同协议；method audit |
| C1→C2 第二壳层 | 单增量 | 2:1 antipodal，不是 A/B/AB 分解 | 统一参考态的一/二溶剂系列 |
| 配位数阈值 | 否 | 只有 1/2 两级 | 1/2/3 配位扫描 |
| 非加和耦合 | 否 | 无 A/B/AB 单独簇/能量 | `Δ_AB−Δ_A−Δ_B` 一致循环 |
| 连续介质-显式耦合 | 部分 | DME/DOL/SL 有 ΔS，但 composition/method 混杂 | 同 composition + full method audit |
| 配对排序反转 | 是（观察） | DME|DOL 稳健翻转；DEC|SL method 符号翻转 | 独立分子复制 + method audit |

## 6. 诚实结论与下一步

1. 显式局域环境效应是真实的，但当前 C2 结果受组成、DME 额外分子、method 敏感性和缺失 DEC 的
   限制，只能保留 **PROVISIONAL**；不能称 certified，也不能推广为液相规律。
2. **DEC 的 LiMR+ 缺失**是最小补实验：需要优化/构象搜索得到 LiMR+ 极小点，再做同协议 C2；
   这是有明确科学价值的小规模计算。
3. **方法轴**：S2/S4 已显示 DEC|SL 符号翻转；完整确认需要 AnFreq/ensemble 下的 method audit，
   并预先冻结 method-robust 判据。
4. **非加和/配位数**：目前不可识别；应优先做小规模控制系列（1/2/3 配位或 A/B/AB 同循环），
   而不是扩大分子规模。
5. 未启动新计算；历史 PROVISIONAL/MISSING/负结果全部保留。
