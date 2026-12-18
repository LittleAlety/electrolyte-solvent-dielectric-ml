# WPB5 P0 预注册：3 个新家族锚点的 free 腿

- 预注册时间：2026-12-14（**在任何 P0 计算提交之前**）
- 分支：`codex/wpb5-d6-d8-20261212`
- 授权来源：用户 2026-12-14 裁决「沿用 16/20 联合规则按新池重算 n_pool」+「跑，≈12.4 core-h」
- 状态：`OPEN` —— 本文件内容一旦开始跑就**不得修改**；结果另写报告

---

## 1. 本阶段唯一要回答的问题

D7.3 的 H1 显示：`S_f` 的成对中位分离度 **0.7444 eV**，而独立方法不确定度 h_method 只有
**0.0079–0.0422 eV**；但最靠近的分子对之间的分离可以低到 **0.2074 eV**（同族内）。
`D_coord` 更差（sd 0.2355，中位成对 0.2074，与 S_Li 的 τ-b = −0.121、top-3 零重叠）。

P0 只买 **3 个新家族锚点（ES / PS / HMDSO）的 free 对**，因此只能回答 free 轴上的问题：

> **加入这 3 个新家族，能不能让 `S_f` 的池内可辨识性变好？**

不回答 Li 轴（P1 才买 Li 对），也不回答任何成本效益问题。

---

## 2. 协议（与主集完全一致，不得改动）

| 项 | 值 |
|---|---|
| 泛函/基组 | `wB97X-D4 def2-TZVPD` |
| 溶剂 | `SMD(acetonitrile)` |
| **几何优化** | `Opt`（TZVPD，`TightSCF SlowConv`，`%pal nprocs 4`，`%maxcore 2000`） |
| **标签计算** | `AnFreq`（**频率-only**，在生产级收敛几何上） |
| 几何起点 | `RDKit ETKDG+MMFF → xTB 6.7.1pre GFN2 Opt（气相）` |
| 每个 label 的链条 | xTB → **Opt**（TZVPD，产出收敛几何）→ **AnFreq**（频率-only，产出 Gibbs） |
| 状态 | `M`（charge 0 / mult 1）、`M_plus`（charge +1 / mult 2） |

### 2.1 链条修正记录（在 P0 任何结果被查看之前）

初稿写的是"两个 AnFreq pass（prep + evidence）"，**这是错的**，已改正。证据：

1. 主集 accepted 腿的日志里 `FINAL SINGLE POINT ENERGY` **只有 1 次**、
   `GEOMETRY OPTIMIZATION` **0 次** → `AnFreq` 在 ORCA 6.1.1 里是**频率-only**
   （单点 + 解析 Hessian），**不做优化**。
2. 生产记录自己写明："frequency Hessian from AnFreq (analytical) on this leg's own
   **frozen converged geometry, no Opt**"。
3. 但 `work/wp2prod/DMC/M/DMC_M_trj.xyz` 有 6 帧、首帧 = `geom.xyz`、末帧 = `_opt.xyz`
   （均 0.000000 Å）→ 收敛几何确实来自一次独立的 **Opt** 运行，只是它的日志未保留。

因此正确链条是 **Opt → AnFreq(频率-only)**，不是 AnFreq → AnFreq。初版包已按错误链条
提交（job `5112718`），**已 `scancel` 且其产物作废、不进入任何结论**；修正后包重提。
本次没有读取任何 pass2 的 Gibbs 数值。

**不做的事**：不引入 `M_tzvpd` 之外的新层级；不改任何 QC 阈值；不碰 `LiM_plus` /
`LiM_2plus`；不重算任何主集分子。

---

## 3. 新分子的靶标值定义（与 D7.3 逐字一致）

```
S_f(mol)  = (G[mol,M_plus] − G[mol,M]) × EH_TO_EV      # Eh → eV
```

- `G` 取 **`g_ensemble_eh`**，与主集同源。
- 主集 12 个 `S_f` 值**从冻结产物读取**，不重算、不改写：
  `outputs/physics_completion/active_learning/wpb5_full12_20261211/target_pool/target_pool_AB.csv`
  的 `label_S_f_ev` 列。

### 3.1 修正记录（在任何 P0 结果被查看之前）

本预注册初稿写的是"`G` 取 `g_single_eh`"，**这是错的**，已在包提交后、任何 P0 输出被
读取之前改正。查证过程：

1. 用 `g_single_eh` 重算 12 个主集 `S_f`，与冻结值差 **最大 3.404e-02 eV**（自检失败）。
2. 换成 `g_ensemble_eh` 重算，12/12 **逐位吻合**（diff < 1e-6 eV）。
3. 原因：**8/12 分子每态有 2–3 个 accepted member**，`g_ensemble_eh` 是 Boltzmann
   系综值，低于 `g_single_eh`；且 labels 表经 kcal→Eh 往返，带约 2.5e-4 eV 舍入残差
   （AN/M：`g_single=-132.84569403` vs `g_ensemble=-132.84570315`，差 9.1e-6 Eh）。
4. 主集每态系综降低量：最大 **0.01765 eV**（TMP/LiM_plus），均值 0.00571，25/48 态 >1 member。

**由此产生一个必须显式处理的不可比性**：P0 的新分子是单构象（单次 ETKDG 嵌入），
而主集 `S_f` 含系综平均。单个新分子的 `S_f` 相对其"若也有系综"的真值，可能偏移
**最多 ±0.01765 eV**（两个态各取极值相加）。这个量级与判定阈值 `h_hi = 0.0422` 同阶，
**不能忽略**。因此 §4 的判定必须同时做敏感性扫描（见 4.2）。

本修正只改"取哪个 G"，**不改任何阈值、不改链条、不改判定结构**。

---

## 4. 预注册的判定规则（先写死，再看数据）

设 `h_hi = 0.0422 eV`（h_method 上端；**不是**新造阈值，取自 D7.3 H2 已记录的区间）。

对每个新分子 `x` 定义：

- `minsep_main(x) = min_{m ∈ 主集12} |S_f(x) − S_f(m)|`
- `minsep_all(x)  = min_{y ∈ 新3, y≠x} |S_f(x) − S_f(y)|`

以及池级指标：

- `frac_sub_floor(N) = #{pairs : |ΔS_f| < h_hi} / #pairs`，对 N=12 与 N=15 分别算。

**判定**（三选一，互斥，按顺序匹配）：

| 判定 | 条件 |
|---|---|
| `SUPPORTS_EXPANSION` | 每个新分子 `minsep_main(x) ≥ h_hi` 且 `frac_sub_floor(15) ≤ frac_sub_floor(12)` |
| `DOES_NOT_SUPPORT` | 存在新分子 `minsep_main(x) < h_hi` **且** `frac_sub_floor(15) > frac_sub_floor(12)` |
| `MIXED` | 其余情况 |

判定只覆盖 `S_f` 轴。**不得**用 P0 的数据对 `D_coord` 或成本效益下任何结论——那两件事
P0 根本没有买。

### 4.2 单构象不可比性的敏感性扫描（必做）

因为新分子是单构象、主集是系综（见 3.1），对每个新分子的 `S_f` 施加偏移 `±δ`，三个
新分子同向偏移（最坏情况），重跑判定。

`δ` **不预先写死，而是在运行时从主集实测**：
`δ = max_molecule |S_f(单构象日志) − S_f(冻结系综)|`，即主集上"单构象 vs 系综"的最大
实测差。初测该值为 **0.0340 eV**（DEC）。选择实测而不是 §3.1 里那个 0.01765 的理由：
0.01765 只是单态系综降低量，而 DEC/EMC/TMP 证明**主证据行并不总是系综最低成员**，
真实的单构象偏差可以更大；用主集自己的实测差最保守也最直接。

| 情形 | 新 S_f 取值 |
|---|---|
| `sweep_lo` | `S_f − δ` |
| `nominal` | `S_f` |
| `sweep_hi` | `S_f + δ` |

报告必须同时给出三个判定。**若三者不一致 → 最终判定降级为 `FRAGILE`**，并说明
不一致来自系综不可比而非数据本身；不得只报有利的那一个。

同时报告：新分子相对主集的最近邻是谁（这决定扩池是补家族覆盖还是同族重复）。

---

## 5. 扩池后的停止预算（用户裁决：规则不变，按新池重算）

P0 只增加 free 标签，所以：

| task | 池 | `n_pool` | 可用 `n_T` | 规则 |
|---|---|---|---|---|
| A（free 轴） | 12 主集 + 3 新 = **15** | **15** | 4 … 14 | 与冻结规则**同形**：`O_3 ≥ 2/3` 且 `R_3 ≤ 0.10 eV`，同一 ≥16/20 repeats 在两个**连续**点上同时通过；`n_T ≥ n_pool` 排除（耗尽池不算能力） |
| B（Li 轴） | 12（新分子无 Li 标签） | 12 | 4 … 11 | **完全不变**，不得因扩池而改动 |

**明确记录**：`n_pool` 从 12 变 15 会改变 `16/20` 的统计含义（同一阈值在更大池上更
容易达成）。这是用户已知并接受的取舍；因此**扩池后的 task A 停止预算数值，不得与
12 分子池的数值直接比较**，只能各自报告。任何比较必须同时写出两边的 `n_pool`。

只有真正重放扩池后的 A/B 实验时才用这条；P0 本身不产生停止预算数值。

---

## 6. 成本（预注册值，跑完必须报实测）

| 项 | 值 |
|---|---|
| 分子 | ES、PS、HMDSO |
| 状态 | `M`、`M_plus`（各 3 分子） |
| ORCA 运行数 | 3 × 2 状态 × 2 遍 = **12** |
| 预算中心估计 | **≈12.4 core-h**（实测 label 中位 4.125/free 对 × 3） |
| 预算区间 | 1.5 – 22 core-h |
| 保留量（含 4× 余量） | 12 × 4 cores × 4 h = **192 core-h reserved** |

成本一律用实测 `core_hours = sacct TotalCPU / 3600`；**禁止** `CPUTimeRAW = Elapsed ×
AllocCPUS` 作为 CPU 口径。跑完把实测值写进报告，与预注册值并列。

---

## 7. 失败与"honest None"

- 任一 label 未 `ORCA TERMINATED NORMALLY` → 该分子 `S_f = None`，判定按现有分子数重算，
  并在报告里标出缺口；**不得**用外推、平均值或其他分子替代。
- 若 3 个新分子全部失败 → 判定为 `INCONCLUSIVE`，报告仍须提交，成本照报。
- 若几何准备阶段失败（RDKit/xTB）→ 不提交任何 ORCA，报告写明失败原因。

---

## 8. 产物落位（不覆盖任何冻结文件）

```
outputs/physics_completion/wpb5_p0_extension_20261214/
  manifest.json            包清单（含本预注册的 sha256）
  labels/S_f_extension.csv 3 个新分子的 S_f + 12 个主集参照值
  separation/…             成对分离度矩阵、sub-floor 计数、判定
```

**禁止**改写 `target_pool_AB.csv`、`production_ensemble_structures.csv`、
`anfreq_cost_basis.*`、任何 D6/D7/D8 冻结产物。扩池是新 cohort，与主集分开。

---

## 9. 签名

- 本预注册在提交 `sbatch` 之前写定。
- 判据、阈值、链条、成本口径均已写死；事后调参即作废本次 P0。
