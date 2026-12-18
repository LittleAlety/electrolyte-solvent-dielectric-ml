# OPEN RESEARCH 2.0 / WP5 报告：分层响应框架与证据分级（Q1/Q2 综合）

- 日期：2026-12-17
- 问题归属：**Q1/Q2 统一描述（跨仓库接口）**
- 协议：`docs/OPEN_RESEARCH_2_0_PREREG_WP5_20261217.md`（在组装 law register 前冻结）
- 数据：WP1–WP4 的预注册结果；零新计算
- 脚本：`scripts/production/analysis/build_open_research_2_0_wp5_layered_framework.py`
- 输出：`outputs/physics_completion/open_research_2_0/wp5_20261217/`
- 性质：**综合/理论评估**，不是新的数值假设检验。

## 0. 结论（先写死）

- **不宣称单一统一定量理论**：8 条标准中 **3 条 PARTIAL**（热力学自洽、独立验证、解释现象）、
  5 条 PASS。故只报告 **分层响应框架（Layered Response Framework, LRF）** 与局部规律。
- 成立且证据较强的局部规律：
  - 外部独立数据的“轨道→IP→自由能”排序链（证据 A，WP4）；
  - 方法层级“排序 > 绝对量级”（B，WP2A）；能隙控制翻转（B，WP2B）；
  - Born/Onsager 优于线性 ε（B，WP3A）；Li 配位响应远大于 free（B，WP3A）；
  - 同层轨道≈垂直 dSCF IP（B，WP3B）；Li 态主导 D_ens（B，WP3C）；
  - 显式第一/第二壳层改变响应（C/B，WP3D）。
- 未解决/不可迁移：
  - OR-P5 自由能 vs 轨道（C/EXPLORATORY，仍未独立确认）；
  - 还原轴（D/不可判定，WP2C）；
  - 显式 C2 `S_LiR`（C/PROVISIONAL，3 分子，无 method audit）；
  - A23 不外推到大化学空间（WP1：A23 在 W21 中 19/23、CORE239 中 7/23）。

## 1. LRF 的层级结构

**Layer 0（恒等式，非预测）**
`D_coord = S_Li − S_f = dG_attach(cation) − dG_attach(neutral) = D_elec + D_thermal − D_ens`
（主集 12 系综；扩展 11 的 D_ens=0 为构造性 0）。核算残差 1e-6 eV（WP3B）/4.9e-7 eV（WP3C）。

**Layer 1（方法/相）**
- 方法层级排序比绝对量级更可迁移（H2A-1 PASS，B）；
- 几何效应 < 方法效应（H2A-4 PASS，B）；
- 近简并分子对主导翻转（H2B-1 PASS，5/5，B）；
- 构象处理改变偶极排序、不改极化率排序（H2B-3 PASS，B）。

**Layer 2（隐式介电）**
- 饱和型 Born/Onsager 优于线性 ε（H3A-1 PASS，6/6，B）；但 Born vs Onsager 在 free 态几乎不可区分（H3A-2 FAIL）；
- free 态轨道排序 gas→water 稳定（H3A-3 FAIL = 稳定），但 Li 态排序变化（描述性）；
- Li 配位态的环境响应比 free 大 1–2 个数量级（H3A-4 PASS，B）；
- 轨道环境响应 ≠ 垂直 IP 环境响应（H3A-5 PASS，比值 32、ρ=−0.29，B）。

**Layer 3（Li 配位）**
- 22/23 的 D_coord>0（PS 例外）；恒等式闭合（H3B-3 PASS，B）；
- 同层 GFN2 下轨道位移 ≈ 垂直 dSCF IP 位移（独立 227 中有效 198；ρ=0.932、差 0.234 eV；4/4 介质，B）；
- Li 配位态主导 9/12 的 D_ens（H3C-3 PASS，B）；TMP/SL 翻转来自 primary-vs-min offset 与状态符号；
- OR-P5 自由能 vs 轨道仍为 EXPLORATORY（r=0.382，n=23），**未被独立确认**。

**Layer 4（显式局域壳层）**
- Repo A 显式 DME 第一壳层使 S_Li 变化 0.18–0.71 eV（中位 0.214 eV，C/PROVISIONAL）；
  DME|DOL 稳健翻转（0.178 eV）；DOL|SL 0.042 eV 仍 UNSOLVED；
- Repo B C1→C2 第二壳层使 GFN2 gas 中位 |ΔIP|=1.369 eV、|ΔEA|=0.893 eV，
  EA 排序 ρ=0.913、Top-10 改变（B/C，GFN2）；
- step0 GFN2 中 DME 不挤掉 M（0/12；36/36 腿 ok）。

**Layer 5（迁移/决策）**
- 外部独立数据的轨道→IP→自由能排序链（A）：
  - Batt-P30K n=29,417，ρ(−HOMO,IP)=0.984；
  - RX-392 n=380，ρ(IP,ox_free)=0.943、ρ(EA,red_free)=−0.876；
- 但 12–24 新分子对 r=0.382 功效不足（约需 n≈51.5）；未冻结小样本；
- A23 不代表 W21-246/CORE239；还原轴不可判定；不得用任意加权综合分替代物理可信度。

## 2. 8 条标准逐项评估

| 标准 | 状态 | 证据 |
|---|---|---|
| 1 热力学自洽 | **PARTIAL** | Layer 0 恒等式精确；Layer 2/4 为经验/临时性，非封闭热力学理论 |
| 2 量纲一致 | **PASS** | 所有能量用 eV/kcal 并显式换算；无混合量纲评分 |
| 3 物理定义明确 | **PASS** | 恒等式、物理近似、探索性/经验量分开标注 |
| 4 可证伪 | **PASS** | 每条局部规律有预注册推翻条件；负结果保留 |
| 5 独立验证 | **PARTIAL** | 仅外部轨道→IP→自由能排序链为 A；方法/Li/系综规则为 B/C |
| 6 适用域明确 | **PASS** | 每条规律列出分子集/层级/相/态/介质 |
| 7 解释已观察现象 | **PARTIAL** | 解释方法/排序差、构象翻转、Li 敏感性、显式壳层；未解决 OR-P5/还原合法性 |
| 8 可检验预测 | **PASS** | P1–P5（见下） |

## 3. 证据分级（A–D）

- **A**：预注册确认性 + 独立验证且通过；
- **B**：预注册确认性，但只在发现数据/同一平台（无独立外部验证）；
- **C**：描述性/探索性/小样本/工程性；
- **D**：未检验/缺失/不可判定。
- `law_register.csv` 共 19 条，逐条含来源 WP、是否通过、独立验证状态、适用域、反例、
  推翻条件、迁移性、证据。
- 关键负结果保留：OR-P6 FAIL、H2A-3 FAIL、H2C-2/H2C-3 FAIL、H3A-2 FAIL、
  H3A-3 FAIL（free 稳定）、H4-4 NOT_TESTED、OR-P5 EXPLORATORY。

## 4. 可检验预测（尚未计算）

- **P1**：在独立、协议匹配的 Li 态 Gibbs 样本（≥52）中，`D_coord` 与 `D_orb` 的排序相关
  将高于 OR-P5 的 0.382；若仍 <0.60，则 Li 配位存在 HOMO 不能捕获的自由能项。
  检验：预注册 ≥52 个独立分子，在 wB97X-D4/def2-TZVPD/SMD(MeCN)+AnFreq 下算 LiM+/LiM2+ Gibbs。
- **P2**：显式第一壳层将在 ≥2/3 的新分子上使 S_Li 变化 ≥0.1 eV；DME|DOL 稳健翻转应可复现。
  检验：同 C2 LiMR 协议并补 method audit；报告全部样本。
- **P3**：free 态轨道排序在 gas→water 仍稳定（ρ≥0.95），Li 态不稳定。
  检验：在独立 ≥52 样本与新溶剂集重复 WP3A。
- **P4**：方法层级排序迁移在独立 CORE-like 集上成立，同时绝对 MdAPE 仍 ≥0.10（≥3/5 量）。
  检验：在 CORE239/W21 之外做新 ORCA r2SCAN-3c + GFN2 计算。
- **P5**：补弥散基组与波函数稳定性检查将改变一部分 EA/合法性标签，并可能缩小 ORCA legal 子集。
  检验：预注册 ma-def2-TZVPP + STAB，在 22 个 paired 分子上计算。

## 5. 诚实结论

1. 现有证据支持“分层/分域”的局部规律，不支持一个跨层、跨态、跨化学空间的统一方程。
2. 最强证据是外部独立数据的轨道→IP→自由能排序链（A）；它**不外推到 Li 配位**。
3. 最关键未解决项：OR-P5 的独立 Li 态自由能确认与还原轴合法性（D）。
4. 恒等式/会计关系（D_coord 分解、δ 状态会计、翻转条件）不是预测理论；
   只用于核算与解释数值差异。
5. 未启动新计算；H701–H703、OR-P6、Gate 1、T6 历史判定不变。

## 6. 下一步接口

- **WP6**：按 `law_register.csv` 的适用域/证据等级向 Repo B 交付描述符；A/B/C/D 必须随附。
- **WP7**：联合 Pareto 只使用分层轴，不把 LRF 写成单一“稳定性分数”；
  所有候选的氧化轴需标明是计算自由能、GFN2 IP 代理还是外部排序链路。
