# HYPOTHESIS_REGISTER — 电解液溶剂介电行为物理信息充分性框架

- 版本：2026-12-16（创新计划启动）
- 规则：每条假设必须有预注册判据、对照、独立验证单位；失败判据不改写。

## 1. 本轮已检验：INNOVATION-3 非理想混合

预注册：`docs/innov3_mixture/PREREGISTRATION_INNOV3_MIXTURE.md`
结果：`docs/innov3_mixture/INNOV3_RESULTS_20261216.md`

| 编号 | 假设 | 判据 | 结果 | 状态 |
|---|---|---|---|---|
| **G-I3-A** | Looyenga（α=1/3）优于 Lichtenecker | LOBO 体系等权 MAE 改善 ≥10% 且按体系 bootstrap 95% CI 不含 0 | 0.8734→0.7293（−16.5%）；CI [−0.2449,−0.0592] | **PASS** |
| **G-I3-B** | 超额极化模型 P_mix=P_ref+x(1−x)θ(z) 优于最佳传统基线 | 同上 | 最好超额 0.9043 vs 最佳基线 0.7293 | **FAIL** |
| **G-I3-C** | 开发选定模型在外部 5 体系上优于 Lichtenecker | 体系等权 MAE 更低 | 0.6154 vs 0.6075 | **FAIL** |

数据：2,278 点 / 36 对 / 13 DOI（开发）；55 点 / 5 对 / 1 DOI（冻结外部，弱功效）。
未通过的原因分析：超额模型在 36 对 LOBO 中泛化差（更多参数）；外部 5 对全为 PROTIC
且共享一个组分，`excess_cm` 出现与 LOBO 相反的高外推（0.2695 vs LOBO 1.0839）——记为
开放异常，不当作证据。


## 1b. 本轮已跑第一轮（描述性，未设数值判据）：INNOVATION-2 极化分解与 g_eff 反演

脚本：`scripts/innovation/innov2_g_eff.py`；报告：`docs/innovation/INNOV2_RESULTS_20261216.md`；
数据：`outputs/innovation/innov2/innov2_polarization.json`。

- 方程与自检：Kirkwood–Fröhlich（SI），g→ε→g 往返最大误差 < 1e-9。
- 可用匹配集：22 个中性分子（ε, n_D, ρ, DFT μ, DFT α 五项齐全）；μ<0.2 D 的 4 个
  非极性分子 g 不可辨识，剔除 → **n=18**。
- g_eff：中位 3.224，范围 [0.603, 10.817]（g<1: 4；g>1: 14）。
- 模型（LOOCV ridge，目标 ε）：M0 结构 7.873；**M1 结构+DFT 5.485**；
  M2 g=1 物理 7.465（bias −6.39）；M4 预测 log g 反演 7.009。
- M3（CRAFT-ε，需 xtb 构象记录）与 M5（MD，无匹配中性数据）**未运行**。
- 结论：这一轮只作物理分解与可行性演示（n=18，未设门槛、不能作显著结论）；
  `M1>M0` 与 `M4>M2` 是描述性观察。下一步：扩样、并列 ε∞ 定义、按 H 键家族分层。


## 1c. INNOVATION-2 第三轮（M3=CRAFT-ε 强基线，2026-12-16）

- M3 在 77 个共同分子上 MAE **4.799**，显著优于 M0 11.10 / M1 9.57 / M2 7.40 / M4 7.03
  （配对 CI 均不含 0）。→ **我们当前的结构/物理模型在纯结构→ε 任务上没有超过 CRAFT-ε**；
  后续创新必须在 M3 之上做增量。
- ε∞ 定义敏感性：nD² vs CM(DFT α) 的 g_eff 中位 2.85 vs 3.04，最大相对差 14.8%，
  排序一致；口径必须写明。
- g_eff 分层：protic 中位 3.224 vs nonprotic 1.076；HBA=3 组 15.27（n=4）→
  不是按家族常数，可迁移性仍是开放问题。

## 2. 待检验 / 后续（尚未预注册数值判据）

| 编号 | 方向 | 当前状态 |
|---|---|---|
| H-I1 | 独立实验基准：≥30 新增独立中性分子 + ≥10 新增独立混合体系 | **部分完成**：NBS514 73 + benchmark v2 188 新分子；1 新混合体系 je9002515；主来源独立性未核实（NBS514 与 CORE 同编译） |
| H-I2 | 极化分解：g_eff 是否能跨家族迁移 | **已测（round 3–6）**：M3=CRAFT-ε 77 共同 MAE 4.799 优于我们全部；g_eff 无法由 10 个 RDKit 描述符解释（类中位 0.549）；羧酸 g≈0.49 vs 醇/胺 3.26 |
| H-I4 | MD（B755 复核）：固定电荷 vs 极化力场 | **预检完成**：2 体系 200 ps 未收敛（n_eff 8.5/15.1），固定电荷低估 ε 0.40–0.50×；seed-2 复测 bromobenzene 差 34.5%；极化 MD 仍 BLOCKED |
| H-I5 | 物理信息充分性分级（L0–L4）在固定预算下是否降低外部误差/风险 | **原型 + LOFO + 家族门控 + LODO 已完成**（见 `outputs/innovation/innov5/`、`INNOV1_SOURCE_GROUPED_20261216.md`） |
| H-I6 | 逆向设计 | **初步筛选完成**（COMBAT 12 候选 + 5 二元设计区间；未达 10–20 目标，如实标注） |

## 2b. 2026-12-16 后续轮次的关键结果（均未预注册数值判据，仅描述性）

| 轮次 | 结果 |
|---|---|
| round 3 | M3=CRAFT-ε（77 共同）MAE 4.799，显著优于 M0 11.10 / M1 9.57 / M2 7.40 / M4 7.03；全 79 集复核 4.823（77 OK） |
| round 3b | 2×2 归因：CRAFT-ε 优势主要来自构象系综有效偶极 μ_eff（7.40→5.23），非 ε∞ 定义 |
| round 3c | 把 μ_eff 直接搬进我们的模型无效（M4 7.03→7.31）——μ_eff 已吸收取向关联，与 g_eff 重复计入 |
| round 4 | H 键分层：nonprotic（n=44）g=1 物理模型 MAE **1.89**（已解决）；protic（n=35）所有模型 12–15 都差 |
| round 5 | g_eff 可预测性：protic/nonprotic 中位 0.532 优于 ridge 0.563；protic 内部中位 0.651 优于 ridge 0.726 → 描述符不能解释 g_eff |
| round 6 | 化学类：羧酸 g≈0.49（反平行 H 键二聚体）vs 醇/胺 3.26；类中位 LOOCV 0.549 |
| LODO | 按 DOI 留出：M0 11.0→18.8，M1 9.5→24.2，M4 7.0→8.2；NBS514 整块留出 M0 20.6/M1 31.5 → LOOCV 乐观 |

## 2c. round 7 更正（重要）

g_tilde = g_eff·(μ_dft/μ_eff)² 使 protic/nonprotic 的 g_eff 差异消失（3.17/1.08 →
1.235/1.231，Δ=2.09 → 0.003；log 标准差 0.892→0.499）→ **g_eff 的 H 键差异主要是
“气相 DFT 偶极 vs 构象系综有效偶极”的定义产物**。g_tilde 仍不可由结构描述符预测
（常数中位 0.342 vs ridge 0.392）。→ “protic g_eff 难预测”改述为“我们的 g_eff 混有
μ 定义误差”。


## 2d. 2026-12-17 追加（CRAFT-ε 外部检验与后续）

| 项 | 结果 |
|---|---|
| M3 CRAFT-ε 外部 NBS514 v1（73 分子） | 65 in-domain，**MAE 2.451** vs 我们 M0 6.455（Δ−4.00，CI [−4.99,−3.06]，52/65） |
| M3 CRAFT-ε 外部 benchmark v2（150 分子 heavy≤12） | 148 OK，**MAE 1.693** vs M0 7.496（Δ−5.92，CI [−7.99,−4.47]，129/146） |
| M3 CRAFT-ε COMBAT 27 实测（剔除 2 冲突） | MAE 3.635 |
| INNOV3 GBM-on-Licht 残差（LODO，按 DOI） | **1.952 vs Lichtenecker 1.807 / Looyenga 1.660 → 来源泄漏，LOSO 的 1.544 优势不成立** |
| INNOV5 外部共形覆盖 | M0 q90 18.03 覆 92.9%（n=184）；CRAFT q90 7.46 覆 97.3%（n=148）；区间仍宽 |
| INNOV4 MD（600 ps + 200 ps ×2 种子） | methanol 16.65/15.95/16.15，bromobenzene 2.15/3.04/3.63 → **未收敛**；固定电荷低估 ε |
| INNOV6 v2 筛选（用 CRAFT 补 De） | 严格 6+2=8 候选，其中 MEIM 为 CRAFT 预测（标注）；未实验验证 |

- **G2 仍未通过**：最强公平基线是 CRAFT-ε（外部 1.69–2.45），我们无模型超过它。


## 2e. 2026-12-17 追加 2（物理信息充分性按类）

- n=77 共同分子上：**nonprotic（HBD=0, n=43）** 的 g=1 物理模型（M2，需实验 ρ、n_D）
  MAE **1.915** ≈ CRAFT-ε 1.923（差 0.008，不可区分）；**protic（n=34）** M2 14.345 vs
  CRAFT 8.436。
- → **差距完全来自质子（H 键）液体**：nonprotic 用 L2 物理信息足够；protic 需要 L3
  （显式 H 键网络/MD）或更好构象系综。这是“物理信息充分性分级”第一个可检验的边界。
- 不改变 G2 FAIL（总体 MAE CRAFT 仍胜）。


## 2f. M5 首次尝试（2026-12-17）

- `scripts/innovation/innov2_m5_md_g.py`：把 600 ps 固定电荷 MD 的 kirkwood_g 代入我们的
  Kirkwood–Fröhlich 方程（ε∞=n_D²、μ=DFT μ）。
- methanol：M2(g=1) 10.39 → **M5(g_MD) 29.12**（ε_exp 33.6）；bromobenzene：6.69 → **7.11**
  （ε_exp 5.4）。
- n=2；MD 未收敛（n_eff 14.4/25.4）；口径不同（μ_MD vs μ_dft）→ 不能宣称成立；
  但 M5 从 NOT RUN 变成“有条件的首次结果”。

## 3. 继承的 v7.7 状态（不属本轮新假设）

- v7.7 当前 `IN_PROGRESS`、定时 PAUSED；科学准入 7 起点/4 盐/4 极小值；A3 不可识别；
  正式 H1 共同队列未运行（`V77_GOAL_STATUS.json`、`CURRENT_STAGE.json`）。
- 不因本轮新计划改写 v7.7 已冻结的结论与失败分母。

## 2g. 2026-12-17 后续（rounds 29–34 的补充与更正）

| 项 | 结果 / 更正 |
|---|---|
| INNOV4 有限尺寸（同种子） | seed 20261219：N=60 12.52 → N=120 13.50 → N=240 17.06；N=120 跨 3 seed **13.5–16.65** → 200 ps 下**有限尺寸与 seed/采样噪声不可分离**；**撤回初版 "N=60 明显偏小 −23%"**（那是 seed 混淆）|
| INNOV4 结构/动力学（100 ps，单 seed）| O–O RDF 0.27 nm（g 3.73）、O–H 0.17 nm；给体 H-bond 0.79/分子；粗略 D 1.99e-9 m²/s（未有限尺寸校正）|
| INNOV2 M5 敏感性（全部 MD 运行）| methanol 22.4–30.8（N=60 22.4；N=120/240 28.7–30.8）、bromobenzene 4.3–7.1（exp 5.4）→ 强依赖未收敛 g；按 μ 换算"一致口径"后 methanol 36.6、溴苯 10.1（更差）|
| INNOV2 CRAFT 误差家族（v2）| amide 15.6、aldehyde 6.0、ketone 3.5、alcohol 3.4；alkane 0.14、aromatic 0.43 → CRAFT 优势在非质子/弱极性 |
| INNOV2 CRAFT @ COMBAT 实测 | 剔除 NMA/ACN 冲突后 27 个 MAE 3.63；new 8 4.06 vs M0 17.42（7/8）|
| INNOV5 排序可靠性（benchmark v2，146） | CRAFT Kendall τ 0.738、Top-10 重叠 0.90、regret@10 −0.40；M0 τ 0.217、0.30、−8.08 |

- **G2 仍未通过**（最强公平基线 CRAFT-ε，我们无模型超过）。
- 需保留的 caveat：CRAFT 训练集未公开、外部数值可能偏乐观；N=60 结论已撤回。

## 2h. 长时 MD（2026-12-17，rounds 36–38）

| 体系 | 生产 | seed | ε_MD | g_MD | τ_int | n_eff | M5(g) | M2(g=1) | ε_exp |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| methanol | 2 ns | 20261221 | **17.712** | 3.3196 | 645 | **77.5** | **32.02** | 10.39 | 33.6 |
| bromobenzene | 1 ns | 20261221 | **3.140** | 0.887 | 1061 | **23.6** | **6.16** | 6.69 | 5.4 |

- n_eff 显著提升（methanol 8–14 → 77.5），但 **ε_MD 仍只有实验的 0.53×/0.58×**（固定电荷低估不随长度消失）。
- bromobenzene 跨 200/600/1000 ps 仍 2.15/3.04/3.63/3.14 → **未收敛**；g 0.474–1.088。
- M5 用 MD g 后更接近实验（methanol 32.0 vs 33.6；bromobenzene 6.16 vs 5.4），但 n=2、单 seed、口径未统一。
- 下一步：同体系长时多 seed（已启动 methanol 2 ns seed 20261222、bromobenzene 1 ns seed 20261222）、有限尺寸校正扩散、可极化力场。
- **第二长时种子结果（2026-12-17）**：methanol 2 ns seed 20261222 ε_MD 17.121（g 3.2023，
  n_eff 34.5）→ 与 seed 20261221 的 17.712 差 3.4%（g 差 3.6%）→ **2 ns 下 methanol 种子稳定**；
  bromobenzene 1 ns seed 20261222 ε_MD 3.628（g 1.089，n_eff 25.6）vs seed 20261221 的 3.140
  → 差 15%，**1 ns 仍未收敛**。详见 `outputs/innovation/innov4/INNOV4_MD_LONG_SEEDS_20261217.md`。
- **bromobenzene 2 ns（seed 20261223）**：ε_MD 3.514（g 1.0416，n_eff 43.8）→ 落在 1 ns 两种子
  （3.140/3.628）之间，跨 1–2 ns 仍 3.14–3.63（±15%），约为实验 5.4 的 0.65×；M5 6.89。
  → bromobenzene 收敛仍慢。
- **methanol 4 ns（seed 20261223）**：ε_MD 18.582（g 3.492，n_eff 114.8）→ 仍为实验 33.6 的
  0.55×；M5 33.63。ε_MD 随长度上升（200 ps 13.5–16.7 → 2 ns 17.1–17.7 → 4 ns 18.58），
  但 4 ns 只有 1 seed（2 ns 两种子差 3.4%），不能断言收敛。
- **bromobenzene 2 ns 第二种子（20261224）**：ε_MD 3.308（g 0.9566，n_eff 62.7）vs seed 20261223
  的 3.514 → 差 6.0%（1 ns 两种子差 15%）→ 种子一致性改善但跨 1–2 ns 仍 3.14–3.63，
  约 0.58–0.67× 实验 5.4；M5 6.49–6.89。

## 2i. L3（MD g）充分性按类（2026-12-17）

- **protic（methanol）**：M2（g=1）10.39 → 长时 M5（MD g）30.9–32.0（ε_exp 33.6）→ L3 显著改善
  → protic 体系需要显式取向关联（L3）（与另一会话 n=77 的 protic M2 14.35 vs CRAFT 8.44 一致）。
- **nonprotic（bromobenzene）**：M2（g=1）6.69 → M5 6.16–7.12（ε_exp 5.4）→ 无实质改善
  → L2 物理（g=1）已基本足够（与另一会话 nonprotic M2 1.915 ≈ CRAFT 1.923 一致）。
- **结论（描述性）**：L3 的边际价值主要集中在 protic/氢键体系；但仅 2 个体系、
  固定电荷 MD 低估 ε ~0.5×、M5 口径未统一 → 不能作统计结论。
