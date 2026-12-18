# OPEN RESEARCH 2.0 / WP3D 报告：显式局域化学环境（Q2）

- 日期：2026-12-17
- 问题归属：**Q2（化学环境如何改变电子结构；显式局域环境）**
- 预注册：`docs/OPEN_RESEARCH_2_0_PREREG_WP3D_20261217.md`
- 数据：既有产物（零新计算）：
  - Repo A `explicit_solvation/liMR_ensemble/`（WP6 C2：显式 DME 第一壳层，
    wB97X-D4/def2-TZVPD/SMD(MeCN)+AnFreq；DME/DOL/SL 有值，DEC `MISSING_STATE`）
  - Repo A `explicit_solvation/step0_xtb_motif_screen/`（12 分子×3 腿 GFN2 配位竞争筛）
  - Repo A `unified_physical_response.csv`（同 12 主集的 S_Li）
  - Repo B @ `617be6c` `w24_condition_redox_layer.csv`（246；C1/C2 垂直 dSCF IP/EA，4 介质）
- 脚本：`scripts/production/analysis/build_open_research_2_0_wp3d_explicit_local.py`
- 输出：`outputs/physics_completion/open_research_2_0/wp3d_20261217/`
- **PROVISIONAL**：Repo A C2 的 `S_LiR` 无 method audit；且 `S_LiR` 比 `S_Li` 多一个
  显式 DME，**不是溶剂化自由能**。本 WP 遵守 WP6 的 PROVISIONAL 边界。

## 0. 判定汇总

| 假设 | 判据 | 结果 | 判定 |
|---|---|---|---|
| **H3D-1** 显式第一壳层改变 S_Li | 3 分子中位 \|S_LiR−S_Li\| ≥0.10 eV | 0.214 eV | **PASS** |
| **H3D-2** 稳健 pair 翻转 | ≥1/3 对：符号翻转且 \|D_S_LiR\|>0.05 eV | 1/3（DME\|DOL） | **PASS** |
| **H3D-3** C1→C2 改变垂直 IP/EA | gas 中位 \|ΔIP\|、\|ΔEA\| 均≥0.10 eV | 1.369 / 0.893 eV | **PASS** |
| **H3D-4** C1→C2 改变排序 | IP 或 EA 的 ρ<0.95 或 Top-10 变 | ρ_IP=0.963，ρ_EA=0.913；Top-10 J=0.667/0.667 | **PASS** |
| **H3D-5** 配位竞争：DME 不挤掉 M | 0/12 挤掉且 36/36 腿 ok | 0/12；36/36 | **PASS** |

## 1. Repo A：显式 DME 第一壳层的 S_Li 变化

| 分子 | S_Li 隐式 (eV) | S_LiR 显式 (eV) | Δ | 状态 | n(+)/n(2+) |
|---|---:|---:|---:|---|---|
| DEC | 8.448 | NA | NA | MISSING_STATE | 0/3 |
| DME | 7.621 | 7.407 | **−0.214** | COMPUTED | 1/4 |
| DOL | 7.407 | 7.585 | **+0.178** | COMPUTED | 3/2 |
| SL | 8.251 | 7.543 | **−0.708** | COMPUTED | 3/2 |

- **H3D-1 PASS**：显式 DME 第一壳层使 S_Li 变化 0.18–0.71 eV，中位 0.214 eV。
- DEC 的 LiMR+ 无 DFT 极小点（`MISSING_STATE`）；不插补。
- 限制：DME+ 系综只有 1 个成员（其余构象因虚频/ORCA 失败被排除）；DOL/SL 成员数为
  2–3；`S_LiR` 多一个 DME，组成与 `S_Li` 不同；无 method audit，PROVISIONAL。

### 三个 pair

| 对 | D_S_Li 隐式 | D_S_LiR 显式 | 符号翻转 | \|D_S_LiR\| (eV) | 稳健翻转 |
|---|---:|---:|---|---:|---|
| DME\|DOL | +0.214 | **−0.178** | 是 | 0.178 | **是** |
| DME\|SL | −0.630 | −0.136 | 否 | 0.136 | 否 |
| DOL\|SL | −0.844 | +0.042 | 是 | 0.042 | 否（<0.05 地板） |

- **H3D-2 PASS（1/3 稳健翻转）**：DME|DOL 符号翻转且幅度 0.178 eV > 0.05 eV。
- **DOL|SL 虽然符号翻转，但 |D_S_LiR|=0.042 eV < 0.05 eV 数值地板**；
  按 WP6 原判定仍是 UNSOLVED，不能称为稳健翻转。
- DME|SL 幅度从 0.630 缩小到 0.136（同号，不翻转）。

## 2. Repo B：C1→C2 第二显式溶剂（GFN2/ALPB）

C1 = 已有 Li+ 配位的第一壳层；C2 = 2:1 antipodal 双溶剂显式微溶剂化。
表中为 `c2 − c1` 的垂直 dSCF IP/EA 差（不是 Gibbs）。

| 介质 | n | median\|ΔIP\| (eV) | median\|ΔEA\| (eV) | ρ_IP | ρ_EA | Top-10 J(IP/EA) |
|---|---:|---:|---:|---:|---:|---|
| gas | 203 | 1.369 | 0.893 | 0.963 | 0.913 | 0.667/0.667 |
| thf | 207 | 0.507 | 0.623 | 0.972 | 0.925 | 0.818/0.429 |
| benzaldehyde | 203 | 0.545 | 0.627 | 0.976 | 0.929 | 1.000/0.667 |
| water | 208 | 0.341 | 0.466 | 0.977 | 0.924 | 0.818/0.818 |

- **H3D-3 PASS**：gas 中位 |ΔIP|=1.369 eV、|ΔEA|=0.893 eV → 第二显式溶剂不是小修正。
- **H3D-4 PASS**：EA 的 ρ=0.913 (<0.95)，IP/EA 的 Top-10 均改变（Jaccard 0.667）。
- 环境依赖明显：高介电（water）下 |ΔIP|=0.341 eV，比 gas 的 1.369 eV 小得多；
  但排序变化仍存在（EA ρ=0.924、Top-10 J=0.818）。
- 限制：这是 GFN2/ALPB 的 C2，不是 ORCA；C2 的“第二壳层”是 2:1 antipodal 构造，
  不是真实液相配位分布；不是 Gibbs 自由能。

## 3. 配位竞争（GFN2 step0）

- 12 分子×3 腿（36 腿）：`dme_displaces_M=yes` **0/12**；`xtb_status=ok` **36/36**；
  verdict 全为 `M_BOUND_R_BOUND`。
- **H3D-5 PASS**：在本 step0 的 12 个分子中，DME 不把 M 挤掉，各腿均为 M/R 均配位。
- 这只是 GFN2 廉价筛，不是 DFT/液相结论；但支持第一壳层探针设计的可行性。

## 4. 诚实结论

1. **显式第一壳层显著改变 Li 状态氧化自由能差**：3 个分子中位变化 0.214 eV，
   范围 0.18–0.71 eV；DME|DOL 出现稳健排序翻转（0.178 eV）。DOL|SL 虽符号翻转但仍在
   0.05 eV 地板下，保留 UNSOLVED。
2. **第二显式溶剂（C2）在 GFN2 层也显著改变垂直 IP/EA 与排序**（gas 中位 |ΔIP| 1.37 eV、
   |ΔEA| 0.89 eV；EA ρ=0.913）。一/二配位壳层不是小修正。
3. 但 `S_LiR` 与 `S_Li` 组成不同（多一个 DME），且 C2 无 method audit：
   **不能把 ΔS_LiR 说成“连续介质 vs 显式”的纯溶剂化自由能，也不能称 certified。**
4. 不预测液相介电常数或宏观物性；不启动新计算；H701–H703、OR-P6、Gate 1、T6 历史判定不变。

## 5. 边界与下一步

- **WP4**：若要把显式微溶剂化纳入独立验证，必须先冻结 `S_LiR` 的协议与 method audit；
  当前只有 PROVISIONAL 的 3 分子结果。
- **WP5**：可检验“第一/第二壳层”对 D_coord 的贡献是否可加，但不得假定可加；
  需要同一分子、同一协议的 C1/C2/隐式三者齐备（当前 DEC 缺 C2，DME+ 成员不足）。
- **WP6**：向 Repo B 交接时必须标注 `S_LiR` 的 PROVISIONAL/非自由能/组成差异。
