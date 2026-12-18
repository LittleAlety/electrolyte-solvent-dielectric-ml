# OPEN RESEARCH 2.0 预注册：WP3A — 连续介电环境响应（Q2）

- 日期：2026-12-17
- 问题归属：**Q2（化学环境如何改变电子结构）**
- 数据：Repo B @ `617be6c`（只读），零新计算：
  - `data/processed/w23_orbital_medium_layer.csv`（246 分子；GFN2-xTB/ALPB；
    gas 1.0、thf 7.58、benzaldehyde 18.0、water 80.4；free 与 Li 配位态；
    HOMO/LUMO/gap）
  - `data/processed/w23_redox_dscf_layer.csv`（同 246 分子 × 4 介质；垂直 dSCF IP/EA）
- 性质：**对已有冻结数据的预注册确认性分析**。已检查字段定义与少量样本值，
  判据在聚合统计量计算前冻结（非盲法，如实记录）。

## 0. 原始量定义（先核对）

- 轨道响应：`ΔX_m = X(medium m) − X(gas)`，X ∈ {HOMO, LUMO, gap}；
  介质 ε = {1.0, 7.58, 18.0, 80.4}。
- 垂直 IP/EA（w23_redox_dscf）：垂直 dSCF 总能差，固定几何，**不是 Gibbs 自由能**，
  也不含 ZPE/热校正；本 WP 不把它当氧化还原自由能响应。
- 对已有 `*_d_homo_eV` 等预计算差值做逐分子核对（应等于本 WP 计算的 ΔX，容差 1e-6）。

## 1. 响应函数模型

对每个分子、每个状态（free / Li）、每个量（HOMO/LUMO/gap）：
- 用 3 个非气介质点（thf、benzaldehyde、water）拟合单参数（过原点）模型
  `ΔX = b · f(ε)`；
- f 形式（先固定）：
  - Born：`f_B(ε) = 1 − 1/ε`
  - Onsager：`f_O(ε) = (ε − 1)/(2ε + 1)`
  - 线性：`f_L(ε) = ε − 1`
- 逐分子 RMSE = `sqrt(mean_m (ΔX_m − b f(ε_m))^2)`；模型比较用**分子中位 RMSE**。

## 2. 假设与判据

### H3A-1（非线性：饱和型优于线性 ε）

- 6 个组合：{free, Li} × {HOMO, LUMO, gap}。
- 判据：每个组合比较 `min(中位RMSE_Born, 中位RMSE_Onsager)` 与 `中位RMSE_linear`；
  **至少 5/6** 组合饱和型更小 → PASS；否则 FAIL。

### H3A-2（不同电子态的最优响应形式是否不同）

- 对每个量（HOMO/LUMO/gap），分别找 free 与 Li 的较优形式（Born vs Onsager，
  中位 RMSE 更小；差值 <1e-12 记 tie）。
- 判据：**至少 2/3 个量**的较优形式在 free 与 Li 之间不同 → PASS；
  若 free 与 Li 都由同一形式胜出 → FAIL（支持单一通用形式）。

### H3A-3（环境是否改变 free 态排序）

- 样本：free 态、同一批有效分子；比较 gas 排名 vs water 排名。
- 量：HOMO、LUMO、gap；指标 Spearman ρ、Top-10 Jaccard。
- 判据：至少一个量满足 `ρ < 0.95` 或 Top-10 集合不同 → PASS（环境改变排序）；
  否则 FAIL（环境稳健）。同时报告 Li 态（描述性）。

### H3A-4（Li 配位态的环境敏感性是否更大）

- 配对样本：同一分子在 free 与 Li 下都有效。
- 逐分子敏感度 `A = mean_m |ΔX_m|`（3 个介质）；比较 free 与 Li 的 `A` 中位数。
- 判据：HOMO、LUMO、gap 中**至少 2/3** 个量满足中位 A(Li) > 中位 A(free) → PASS。
- 报告配对 bootstrap 的差值 95% CI。

### H3A-5（轨道环境响应 vs 垂直 IP 响应不可互换）

- 样本：同时有轨道层与 redox 层的 free 分子（gas/water 均有效）。
- `r_HOMO = HOMO(water) − HOMO(gas)`；`r_IP = IP(water) − IP(gas)`。
- 判据：`median|r_IP| / median|r_HOMO|` 不在 [0.8, 1.2] **或** Spearman(r_HOMO, r_IP)<0.80
  → PASS（二者不可互换）；否则 FAIL。
- 明确：IP 是垂直 dSCF，不是 Gibbs 自由能；EA 同列报告，但不合并。

## 3. 证据与不确定性

- 所有区间用**分子级 bootstrap**（B=2000，种子 20261217）估计。
- 逐分子模型拟合只用 3 个介质点；不把介质当独立分子，也不把 246×3 行当 738 个独立分子。
- 失败/缺失的 xTB 行保留为缺失，不插补。

## 4. 本轮不做

- 不启动新计算；不把 GFN2/ALPB 的轨道能或 IP/EA 当实验介电常数、液相溶剂化自由能或
  电化学窗口。
- 不改写 H701–H703、OR-P6、Gate 1、T6。
- 不把 w23 的 246 分子外推为整个化学空间（WP1 已否定 A23 的代表性）。
