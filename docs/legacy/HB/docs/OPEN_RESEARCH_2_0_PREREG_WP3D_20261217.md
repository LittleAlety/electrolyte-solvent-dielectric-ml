# OPEN RESEARCH 2.0 预注册：WP3D — 显式局域化学环境（Q2）

- 日期：2026-12-17
- 问题归属：**Q2（化学环境如何改变电子结构；显式局域环境）**
- 数据：既有产物（零新计算）：
  - Repo A `explicit_solvation/liMR_ensemble/`（WP6 C2 显式 DME 微溶剂化，DFT
    wB97X-D4/def2-TZVPD/SMD(MeCN)+AnFreq；LiMR_plus/LiMR_2plus；仅 DME、DOL、SL 有值，
    DEC 为 `MISSING_STATE`）
  - Repo A `explicit_solvation/step0_xtb_motif_screen/`（12 分子×3 腿的 GFN2 配位竞争筛）
  - Repo A `unified_physical_response.csv`（同一 12 主集的 S_Li）
  - Repo B @ `617be6c` `w24_condition_redox_layer.csv`（246 分子；C1 与 C2 的 GFN2/ALPB
    垂直 dSCF IP/EA，4 介质；C2 为 2:1 antipodal 双溶剂显式微溶剂化）
- 性质：**预注册确认性分析**，判据在聚合统计前冻结。

## 0. 定义与边界

- `S_Li = G_ens(LiM_2plus) − G_ens(LiM_plus)`（Repo A 隐式 SMD，无显式溶剂）。
- `S_LiR = G_ens(LiMR_2plus) − G_ens(LiMR_plus)`（Repo A 显式 DME 第一壳层；WP6 C2）。
- 两者**组成不同**（后者多一个显式 DME）；差值 `S_LiR − S_Li` 是“显式第一壳层 +
  额外 DME 配位”的敏感性，不是热力学溶剂化自由能，也不是单纯连续介质效应。
- WP6 已声明：C2 的 `S_LiR` **没有 method audit**，所有 C2 陈述均为 **PROVISIONAL**；
  本 WP 遵守该边界，不称 certified。
- Repo B 的 `c1_ip/ea` 与 `c2_ip/ea` 是 GFN2/ALPB 垂直 dSCF 总能差（不是 Gibbs）；
  C1→C2 是“已有第一配体，再加一个显式溶剂”。

## 1. 假设与判据

### H3D-1（Repo A：显式第一壳层改变 S_Li 的幅度）

- 样本：有 `S_LiR` 的 3 个分子（DME、DOL、SL）；DEC 明确记为 MISSING，不插补。
- 指标：`|S_LiR − S_Li|`（eV）。
- 判据：3 个分子的中位 `|S_LiR − S_Li| ≥ 0.10 eV` → PASS；否则 FAIL。

### H3D-2（Repo A：显式微溶剂化造成稳健的 pair 翻转）

- 3 个无序对：DME|DOL、DME|SL、DOL|SL；`D_S_Li` 与 `D_S_LiR` 各自做差。
- “稳健翻转” = 符号翻转 **且** `|D_S_LiR| > 0.05 eV`（沿用 WP6 的 0.05 eV 数值地板）。
- 判据：至少 1/3 对为稳健翻转 → PASS；否则 FAIL。
- 同时报告不稳健翻转（符号变但幅度 ≤0.05 eV）与幅度变化但不翻转。

### H3D-3（Repo B：C1→C2 第二显式溶剂改变垂直 IP/EA）

- 样本：`w24_condition_redox_layer` 中 gas 下 C1/C2 均有效的分子。
- 指标：`|c2_ip − c1_ip|` 与 `|c2_ea − c1_ea|` 的中位数。
- 判据：**IP 与 EA 的中位绝对变化都 ≥0.10 eV** → PASS；否则 FAIL。

### H3D-4（Repo B：C1→C2 改变 redox 排序）

- 同一样本，比较 C1 与 C2 的 gas IP 排名、EA 排名。
- 判据：IP 或 EA 至少一个满足 Spearman ρ<0.95 **或** Top-10 集合不同 → PASS
  （第二壳层改变排序）；否则 FAIL。

### H3D-5（配位竞争：DME 是否把 M 挤掉；GFN2 step0）

- 样本：`dme_displacement_screen.csv` 的 12 分子×3 腿（36 腿）。
- 判据：**0/12** 分子的 `dme_displaces_M=yes` **且** 36/36 腿 `xtb_status=ok`
  → PASS；否则 FAIL。
- 只适用于 GFN2 step0 的“配位竞争/局域重排”筛，不是 DFT/液相结论。

## 2. 描述性与边界

- Repo B C1→C2 的 IP/EA 相关性、符号变化、Top-10 变化、介质差异（4 介质）。
- Repo A C2 的 DEC `MISSING_STATE`、DME⁺ 系综只有 1 个成员、DOL/SL 2 个成员等
  限制按 WP6 原报告保留。
- 不预测液相介电常数/宏观物性；不把显式微溶剂化当“溶剂化自由能”。

## 3. 本轮不做

- 不启动新计算；不补 DEC 的 C2 腿；不补 Repo B 更高层 ORCA 的 C2。
- 不改写 H701–H703、OR-P6、Gate 1、T6。
