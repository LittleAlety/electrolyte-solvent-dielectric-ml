# OPEN RESEARCH 2.1 / WP2 报告：静态物理量与差分响应量的迁移理论

- 日期：2026-12-17
- 问题归属：**Q1/Q2 迁移理论**
- 数据：Repo B @ `617be6c` 的 `w23_orbital_medium_layer`、`w23_redox_dscf_layer`、`w24_condition_redox_layer`、`w21_chemical_space_metadata`；CORE239 用于方法静态边界；零新计算
- 脚本：`scripts/production/analysis/build_open_research_2_1_wp2_transfer.py`
- 输出：`outputs/physics_completion/open_research_2_1/wp2_20261217/`

## 0. 理论框架：静态映射与差分响应

对分子 \(i\) 与两个物理量 \(X,Y\)（同总体、同方法、同态定义）：

\[
Y_i = aX_i + b + \delta_i
\]

环境变化（gas→water 等）后：

\[
\Delta Y_i = a\Delta X_i + \Delta\delta_i
\]

协方差恒等式：

\[
\mathrm{Cov}(\Delta X,\Delta Y)
= a\,\mathrm{Var}(\Delta X)+\mathrm{Cov}(\Delta X,\Delta\delta)
\]

\[
\mathrm{Var}(\Delta Y)
= a^2\mathrm{Var}(\Delta X)+\mathrm{Var}(\Delta\delta)
+2a\,\mathrm{Cov}(\Delta X,\Delta\delta)
\]

令 \(\sigma_X=\sigma(\Delta X)\)、\(\sigma_\delta=\sigma(\Delta\delta)\)、\(r_\delta=\mathrm{Corr}(\Delta X,\Delta\delta)\)，并定义**带符号响应信噪比**

\[
\mathrm{SNR}=\frac{a\,\sigma_X}{\sigma_\delta}
\]

则差分相关系数为代数恒等式：

\[
\rho_\Delta
=\frac{\mathrm{SNR}+r_\delta}
{\sqrt{\mathrm{SNR}^2+1+2r_\delta\,\mathrm{SNR}}}
\]

静态相关可写为 \(\rho_\mathrm{static}\approx
\mathrm{SNR}_\mathrm{static}/\sqrt{\mathrm{SNR}_\mathrm{static}^2+1}\)，
其中 \(\mathrm{SNR}_\mathrm{static}=a\sigma(X)/\sigma(\delta)\)。

**关键机制**：若分子间静态方差 \(\sigma(X)\) 很大而静态残差 \(\sigma(\delta)\) 相对小，
则 \(\rho_\mathrm{static}\) 可以很高；但环境变化的信号 \(a\sigma(\Delta X)\) 可能很小，
而残差变化 \(\sigma(\Delta\delta)\) 很大（或 \(r_\delta\) 显著），于是 \(\rho_\Delta\) 可以低甚至负。
因此“静态高相关”与“差分可迁移”不是同一件事：前者由静态信号/残差比控制，
后者由**响应信号/残差变化比**与**残差-响应的协方差**控制。

**δ 的物理含义**：δ 不是纯测量噪声，而是两种物理量之间的映射残差
（例如轨道能 vs 总能量差 IP 的 Koopmans/总能量映射差）加上方法/体系系统偏差。
在本 WP 中我们将其称为“mapping residual”，不假定为零均值噪声。

**不能把该恒等式包装成新的物理定律**；它的价值是给出可估计、可检验的控制量
SNR 与 \(r_\delta\)，从而区分“静态非线性”“环境改变斜率”“环境改变截距/残差”
“家族结构”等竞争解释。

## 1. 三组成对检验（同总体/同方法/同态）

| Pair | X | Y | 态 | n |
|---|---|---|---|---:|
| A | `HOMO_free` | 垂直 dSCF `IP_free` | free | 241 |
| B | `LUMO_free` | `gap_free` | free | 242 |
| C | `D_orb = HOMO_free − HOMO_Li` | `D_IP = IP_C1 − IP_free` | Li 配位轴 | 216 |

所有比较均在同一 W21-246 GFN2/ALPB 总体内，环境为 gas→water（另用 thf/benzaldehyde
做残差跨环境分析）；不同数据源、方法、物理定义不混入显著性比较。

## 2. 核心结果

| Pair | 静态 Pearson | 静态 Spearman | 响应 Pearson | 响应 Spearman | SNR (signed) | rδ |
|---|---:|---:|---:|---:|---:|---:|
| A free HOMO vs IP | **−0.981** | −0.844 | **−0.370** | −0.294 | **−0.642** | 0.257 |
| B free LUMO vs gap | 0.810 | 0.751 | 0.404 | 0.436 | 0.988 | −0.655 |
| C Li D_orb vs D_IP | **0.947** | 0.926 | **0.930** | 0.917 | **2.678** | −0.205 |

- **Pair A 是“静态高度相关、环境响应不相关/负相关”的实例**：
  静态 Pearson −0.981（符号来自 IP≈−HOMO），响应 Pearson −0.370；
  静态 Spearman −0.844、响应 Spearman −0.294。
  SNR 为负（a<0）且幅度仅 0.642，残差-响应相关 +0.257；
  恒等式给出预测响应相关 −0.370，与观测一致（代数核对）。
- **Pair B** 静态 0.810，响应降到 0.404；中间衰减，SNR=0.988。
- **Pair C 是对照**：静态 0.947、响应 0.930；因为 a>0 且 SNR=2.678，
  响应信号远大于残差变化，差分仍可迁移。
- 因此“响应幅度/信号-残差比”确实控制差分可迁移性：同一总体内三对量呈现
  high-static/low-response、static/intermediate、static/high-response 三种情形。

## 3. 方差/协方差解释（Pair A）

- `σ(X)=2.25 eV`、`σ(ΔX)=0.187 eV`；`σ(Y)=2.40 eV`、`σ(ΔY)=0.317 eV`。
- δ 的 sd=0.470 eV；Δδ 的 sd=0.305 eV；`Var(ΔX)/Var(X)=0.0069`，
  `Var(ΔY)/Var(Y)=0.0175`。
- Pair A 中 IP 的平均环境响应是 **−2.25 eV**，而 HOMO 只有 **−0.03 eV**；
  这就是为什么静态截距 b 随环境大幅移动，而静态斜率变化较小。
- δ 不是小噪声：其 sd 0.47 eV 与 Y 的静态 sd 2.40 eV 相比虽小（使静态相关高），
  但 Δδ 的 sd 0.305 eV 远大于 aσ(ΔX)（约 0.19 eV），所以差分相关低。
- `Cov(ΔX,ΔY)=aVar(ΔX)+Cov(ΔX,Δδ)` 中第二项不可忽略；
  Pair A 的 `rδ=0.257` 说明环境变化同时改变映射残差。

## 4. 静态非线性、环境系数与家族结构

### 4.1 线性是否足够？

- Pair A 静态线性 R²=**0.962**；二次项 R²=0.962（AIC 未改善：−360.3 vs −358.3）。
  Pair B 线性 R²=0.656，二次项 R²=0.710（AIC 改善：396.2→357.1）——B 的静态关系
  有非线性/异方差迹象。
- Pair A 的差分失败**不是**由静态非线性造成；Pair B 存在一定非线性，但其响应仍减弱，
  说明非线性不是全部解释。
- 结论：简单线性对 Pair A 足够；对 Pair B 不够，需要分层/状态解释；不强求统一形式。

### 4.2 静态系数随环境的变化

| Pair | gas a | thf a | benz a | water a | gas b | water b |
|---|---:|---:|---:|---:|---:|---:|
| A HOMO→IP | −1.046 | −1.015 | −1.020 | −1.008 | 2.478 | 0.595 |
| B LUMO→gap | 0.938 | 0.934 | 0.947 | 0.932 | 10.078 | 10.082 |
| C D_orb→D_IP | 0.734 | 0.764 | 0.761 | 0.824 | 0.970 | 0.010 |

- Pair A 的斜率仅变化 ~4%，但截距从 2.48 降到 0.59；
  “环境改变截距/平均残差”是主要效应，而不是斜率失效。
- Pair C 的斜率从 0.734 变到 0.824（约 12%），截距从 0.97 降到 0.01；
  但响应信号大（SNR=2.68），差分仍高度相关。
- 这说明：简单的 `a` 常数模型在严格意义上不成立；但失败的表现取决于
  环境改变的是斜率、截距还是方差，不可只用一个“斜率变化”概括。

### 4.3 家族结构

Pair A 的 family η²：δ 0.287、Δδ 0.318、ΔX 0.207、ΔY 0.362；
Pair B 的 δ η² 高达 0.677（LUMO-gap 关系强烈依赖家族）；
Pair C 的 δ η² 0.259。
→ 全局单一直线模型不足以覆盖家族结构；分层/结构约束模型有物理必要性，
但不能仅以增加参数提高相关性，需独立验证。

## 5. 残差在不同环境间的相关性

- Pair A 的 **raw residual δ_m** 相关：gas–thf 0.881、gas–benz 0.881、gas–water 0.770、
  thf–benz 0.965、thf–water 0.962、benz–water 0.917。
- Pair A 的 **Δδ（相对 gas）** 相关：thf–benz 0.922、thf–water 0.969、benz–water 0.892。
  → 残差变化在介质间高度协同；不是独立随机噪声，存在系统性环境偏移。
- Pair B 的 raw δ 相关极高（0.990–0.998），但 Δδ 相关仅 0.13–0.71；
  Pair C raw δ 相关 0.753–0.972，Δδ 相关 0.809–0.919。
- 因此“残差跨环境相关”不能简单当作固定校正：不同 Pair 的稳定性和响应幅度不同；
  对 Pair A，环境主要移动平均残差；对 Pair B，残差变化跨环境较弱；对 Pair C，
  残差变化与响应信号都强，但信号占主导。

## 6. 方法层级边界（复用 CORE239，不混合）

在同一 CORE239 总体、GFN2 几何上比较 GFN2 vs ORCA r2SCAN-3c（静态，不是环境响应）：

| 量 | n | Pearson | Spearman | mean abs diff | median abs diff |
|---|---:|---:|---:|---:|---:|
| HOMO | 239 | 0.864 | 0.896 | 4.558 eV | 4.640 |
| LUMO | 239 | 0.943 | 0.951 | 4.267 eV | 5.207 |
| gap | 239 | 0.902 | 0.971 | 1.480 eV | 0.838 |
| dipole | 239 | 0.921 | 0.928 | 0.429 D | 0.263 |
| polarizability | 213 | 0.995 | 0.991 | 5.104 a.u. | 4.960 |

- 排序可迁移（ρ≥0.86），但绝对偏移很大；这再次说明“静态排序 ≠ 绝对可迁移”。
- ORCA 层没有环境响应扫描，不能与 Pair A/B/C 的响应显著性混算；
  方法边界与响应机制必须分开报告。

## 7. 竞争解释与反例

| 解释 | 证据 | 判断 |
|---|---|---|
| 静态非线性导致响应失败 | Pair A 线性 R²=0.962，二次项不改善；Pair B 有非线性但响应仍低 | **否（Pair A）**；Pair B 部分存在 |
| 环境仅改变斜率 a | Pair A a 仅变 ~4%，b 变 1.88 eV | **不是主要**；Pair C a 也变 |
| 环境改变截距/平均残差 | Pair A mean IP response −2.25 vs HOMO −0.03 eV | **是** |
| 残差是随机噪声 | 跨环境 δ 相关 0.77–0.97 | **否**；系统性 |
| 家族结构 | η² 0.29–0.68 | **是**，简单全局模型不足 |
| 参考构象选择 | WP4 显示 TMP 等 primary 偏移可主导历史 D_ens | 本 WP 固定主构象比较中未包含；但它是另一类“残差”，需与静态映射残差分开 |
| 统一可迁移理论 | 三对量呈现三类结果，且 a,b 随环境/家族变化 | **目前没有**；只有 SNR/残差控制框架 |

**反例/边界**：
- Pair A 是静态高相关但差分失迁移的反例；
- Pair C 是静态与差分都高的正例；
- Pair B 是中间反例（且静态非线性/家族结构较强）；
- 不能把 Pair A 的失败外推到 Pair C（Li 配位轴）或外部 Batt/RX 数据；
- 不能把本 WP 的 W21 GFN2/ALPB 结论当作 Repo A wB97X-D4/SMD 自由能证据。

## 8. 可检验预测（候选，待 WP8 冻结）

- **P2.1**：在独立分子集上，若静态映射的 SNR 低且 |rδ| 小，静态高相关仍会伴随
  差分低相关；若响应 SNR 高（如 Pair C），差分可迁移。
- **P2.2**：扣除环境改变的平均偏移（截距）与家族分层后，残余差分相关应显著改善；
  若仍不改善，需要状态依赖/多机制模型。
- **P2.3**：Pair A 的 SNR 与 |rδ| 可在新的 GFN2 介质或独立数据上预测哪些分子对
  出现 response sign flip；若预测失败，则说明需要额外状态变量（如 Li 配位几何）。

## 9. 诚实结论

1. “两个静态量高度相关”与“它们的环境响应可迁移”是两件不同的事；
   前者受静态信号/残差控制，后者受响应 SNR 与残差协方差控制。
2. Pair A 给出明确的静态高/响应低反例；Pair C 给出静态高/响应高的正例；
   Pair B 为中间情形。
3. 差分失败不能用静态非线性、简单斜率变化或随机噪声解释；
   环境截距/平均残差、家族结构与状态依赖是主要候选。
4. 该框架是代数/统计控制框架，**不是**新的统一物理理论；
   当前没有跨 Pair 的统一可迁移方程。
5. 未启动新计算；不同总体/方法/定义未混合做显著性比较。
