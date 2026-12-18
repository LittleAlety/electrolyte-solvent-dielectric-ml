# WPB5-P2/P3 预注册：同家族四态扩展（FEC/VC/EA/TEGDME 与 SN/MA/THTO/DEE）

- 预注册时间：2026-12-15（**在读任何 P2/P3 结果之前**；P2 作业 `5124343` 已提交）
- 分支：`codex/wpb5-d6-d8-20261212`
- 授权：用户 2026-12-15「都授权」/「按顺序进行」
- 状态：`OPEN` —— 开始读结果后本文件不得再改

---

## 1. 问题

P0/P1 已对三个**新家族**（ES/PS/HMDSO）在 `S_f`、`S_Li`、`D_coord` 三条轴上都给出
"不支持扩池"的结论。P2/P3 检验的是**另一种**扩池：同家族内补分子（不是新家族），
每次 4 个分子 × 四态。

问题：**加这 4 个同家族分子，能否改善任意一条轴（`S_f` / `S_Li` / `D_coord`）的池内
可辨识性？**

---

## 2. 协议（与主集/P0/P1 一致）

| 项 | 值 |
|---|---|
| 泛函/基组 | `wB97X-D4 def2-TZVPD`，`SMD(acetonitrile)`，`TightSCF SlowConv` |
| 链条 | RDKit ETKDGv3 (seed 0xC0FFEE) + MMFF → xTB GFN2 `--opt` → **DFT Opt (TZVPD)** → **AnFreq（频率-only，TZVPD）** |
| 状态 | `M`(0/1)、`M_plus`(1/2)、`LiM_plus`(1/1)、`LiM_2plus`(2/2) |
| Li 放置 | `donor + 1.9 Å × normalize(donor − 邻居均值)`；给体优先级 `s_oxo > carbonyl > ether > nitrile` |
| QC | 每条腿 `ORCA TERMINATED NORMALLY`；**0 虚频** |

P2 = FEC、VC、EA、TEGDME；P3 = SN、MA、THTO、DEE。各 4 分子 × 4 态 = 16 label。

---

## 3. 靶标值与参照池

```
S_f(mol)     = (G[M_plus]     − G[M])          × EH_TO_EV
S_Li(mol)    = (G[LiM_2plus]  − G[LiM_plus])   × EH_TO_EV
D_coord(mol) = S_Li(mol) − S_f(mol)
```

- 主集 12 个值从冻结产物读取，不重算。
- ES/PS/HMDSO 的值取 P0/P1 已发布结果（不再重算）。
- 新分子是单构象（`g_single_eh`，n_members=1）。

**参照池**：
- P2 参照池 = 主集 12 + ES/PS/HMDSO 3 = **15**；扩后 = **19**。
- P3 参照池 = 主集 12 + ES/PS/HMDSO + P2 的 4 = **19**；扩后 = **23**。

---

## 4. 预注册判定规则（与 P0/P1 同结构，每条轴独立）

阈值 `h_hi = 0.0422 eV`（D7.3 H2 h_method 上端，非新造）。

- `minsep(x) = min_{m ∈ 参照池} |X(x) − X(m)|`
- `frac_sub_floor(N)`：N 分子全部成对中 `|ΔX| < h_hi` 的比例

| 判定 | 条件 |
|---|---|
| `SUPPORTS_EXPANSION` | 每个新分子 `minsep ≥ h_hi` 且 `frac_sub_floor(扩后) ≤ frac_sub_floor(参照)` |
| `DOES_NOT_SUPPORT` | 存在新分子 `minsep < h_hi` 且比例上升 |
| `MIXED` | 其余 |

**敏感性扫描**（必做）：每条轴 ±δ，`δ` 运行时实测（主集 |单构象 − 冻结系综| 最大差）；
`D_coord` 的 δ = δ(S_f) + δ(S_Li)。扫描与名义不一致 → `FRAGILE`。

**缺失**：某分子任一态 QC 失败 → 该分子该轴 `None`，判定按剩余分子重算并标出缺口，
**不插值、不外推**。

P2 与 P3 **各自独立出判定**，不合并、不互相回改。

---

## 5. 成本

| 阶段 | label | ORCA 运行 | 预注册中心估计 |
|---|---|---|---|
| P2 | 16 | 32 | 80–160 core-h |
| P3 | 16 | 32 | 80–160 core-h |

按实测 `core_hours = sacct TotalCPU / 3600` 报。

---

## 6. 产物

```
outputs/physics_completion/wpb5_p2_extension_20261215/
outputs/physics_completion/wpb5_p3_extension_20261215/
```

不覆盖主集或 P0/P1 的任何冻结产物。

---

## 7. 不主张

- 不因 P2/P3 的结果回改 P0/P1 的三轴判定。
- 不合并 S_f / S_Li / D_coord 成一个总判定。
- 不下成本效益结论（G3 已单独结案）。
