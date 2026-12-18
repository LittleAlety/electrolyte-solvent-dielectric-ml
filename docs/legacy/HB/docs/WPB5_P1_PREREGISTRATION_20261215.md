# WPB5-P1 预注册：三个新家族的 Li 对（LiM_plus / LiM_2plus）

- 预注册时间：2026-12-15（**在 P1 任何结果被读取之前**；包已提交 `5121595`）
- 分支：`codex/wpb5-d6-d8-20261212`
- 授权：用户 2026-12-15「都授权」/「按顺序进行」
- 状态：`OPEN` —— 开始读结果后本文件不得再改

---

## 1. 本阶段唯一要回答的问题

P0 只买了 free 对，在 free 轴上给出了否定答案（ES 压线、HMDSO 与 DOL 仅差
0.0024 eV、FULL 判定 `DOES_NOT_SUPPORT`）。P1 补上 `LiM_plus` 与 `LiM_2plus`，
让这两个新量对 ES/PS/HMDSO 变为可测：

```
S_Li(mol)    = (G[mol,LiM_2plus] − G[mol,LiM_plus]) × EH_TO_EV
D_coord(mol) = S_Li(mol) − S_f(mol)
```

问题：**加这三个新家族，能否让 `S_Li` 与 `D_coord` 的池内可辨识性变好？**

只回答这两条轴。**不**重算主集、不改 `S_f`（P0 已完成）、不下成本效益结论。

---

## 2. 协议（与 P0/主集一致）

| 项 | 值 |
|---|---|
| 泛函/基组 | `wB97X-D4 def2-TZVPD`，`SMD(acetonitrile)`，`TightSCF SlowConv` |
| 链条 | xTB GFN2 `--opt`（态的电荷/多重度）→ **DFT Opt（TZVPD）** → **AnFreq（频率-only）** |
| 状态 | `LiM_plus`（+1 / 1）、`LiM_2plus`（+2 / 2） |
| 几何起点 | 中性 xTB 几何 + Li 放置：`donor + 1.9 Å × normalize(donor − 邻居均值)` |
| Li 给体 | ES O0（S=O）、PS O0（等价 S=O 取低序号）、HMDSO O4（Si–O–Si 桥氧） |
| QC | 每条腿 `ORCA TERMINATED NORMALLY`；**0 虚频**（v < −1.0 即算虚频，主集约定） |

Li 放置规则不是自创：对主集记录的 DMC 羰基方向校验 cos = 1.0000（4 位小数）。

---

## 3. 靶标值定义

`G` 取 **`g_ensemble_eh`**（主集），新分子是单构象（`g_single_eh`，n_members=1）。
主集 `S_Li`/`D_coord` 从冻结 `production_ensemble_labels.csv` 读取、不重算。

主集参照（已记录，作对照用）：

| 量 | 成对中位 | 最小 | < h_hi 的成对 |
|---|---|---|---|
| `S_Li` | 0.788 | 0.017 | 2/66 |
| `D_coord` | 0.207 | 0.001 | 5/66 |

---

## 4. 预注册判定规则（先写死）

对每条轴 `X ∈ {S_Li, D_coord}` 各自独立套用同一结构（阈值仍为 `h_hi = 0.0422 eV`，
取自 D7.3 H2 的 h_method 上端；不是新造阈值）：

- `minsep_main(x) = min_{m ∈ 主集12} |X(x) − X(m)|`
- `frac_sub_floor(N)`：N 个分子全部成对中 `|ΔX| < h_hi` 的比例

| 判定 | 条件 |
|---|---|
| `SUPPORTS_EXPANSION` | 每个新分子 `minsep_main ≥ h_hi` 且 `frac_sub_floor(15) ≤ frac_sub_floor(12)` |
| `DOES_NOT_SUPPORT` | 存在新分子 `minsep_main < h_hi` 且 `frac_sub_floor(15) > frac_sub_floor(12)` |
| `MIXED` | 其余 |

两条轴各自出判定，**不合并**。

### 4.1 敏感性扫描（必做，与 P0 同法）

新分子是单构象、主集是系综，故每条轴都做 ±δ 扫描，`δ` **运行时实测**：
`δ = max_molecule |X(单构象日志) − X(冻结系综)|`（主集上测），对每个新分子的 `X`
施加 ±δ（三个同向，最坏情况），重跑判定；三向不一致 → 该轴降级 `FRAGILE`。
`D_coord` 的 δ 取 `S_Li` 与 `S_f` 两个实测 δ 之和（最坏界）。

### 4.2 缺失

任一分子任一态 QC 失败 → 该分子该轴 `None`，判定按剩余分子重算并标出缺口，
**不插值、不外推**。

---

## 5. 成本

| 项 | 值 |
|---|---|
| label | 3 分子 × 2 态 = **6** |
| ORCA 运行 | 6 × 2（Opt + AnFreq）= **12** |
| 保留量 | 6 × 4 cores × 10 h = **240 reserved** |
| 预注册中心估计 | P0 实测每 label 约 0.7–10 core-h；Li 态更大，估 **30–60 core-h** |

跑完报实测 `core_hours = sacct TotalCPU / 3600`。

---

## 6. 产物（不覆盖任何冻结文件）

```
outputs/physics_completion/wpb5_p1_li_20261215/
  S_Li_extension.json / .csv / cost_actual.json / SHA256SUMS.txt
```

---

## 7. 不主张

- 不主张成本效益（G3 已单独结案）。
- 不因 P1 的结论回改 P0 的 `S_f` 判定。
- 不把 P1 的 Li 标签写进主集 `target_pool_AB.csv` 或任何 D6/D7/D8 冻结产物。
