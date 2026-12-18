# DESIGN-04 COMPLETION REPORT

**Physics-Sufficiency-Guided Multiproperty Inverse Design of Electrolyte Solvents**
（物理信息充分性驱动的多物性逆向设计：误差传播、非理想模型、黏度、跨仓库消融、可靠区间与冻结候选）

- 日期：2026-12-17；分支 `design04`（从 `design03` `0e048bc` 切出；`main` 保持 `3f45f34`，未合并）。
- 启动时远端核验：Repo B `origin/design03 = 0e048bc`、`origin/main = 3f45f34`（fetch 无更新）；
  Repo A 本地 HEAD=`c21d441`（OPEN RESEARCH 2.2 round 2），历史 2.1 基准=`0fcac62`；
  Repo A 只读，未修改。
- 历史负结果全部保留：**D3-G3 FAIL、D3-G5 FAIL、D3-G8 NOT_ACHIEVED、历史 G2 FAIL、
  历史 G5/G6 NOT_ACHIEVED、CRAFT-ε 训练重叠、综合 risk_score 不可靠、区间未校准、
  黏度联合仅 7 体系/联合命中 0.095**。

## 1. 工作包与产物

| WP | 内容 | 主产物 | 状态/判定 |
|---|---|---|---|
| 04A | DESIGN-03 独立审计 | `DESIGN03_INDEPENDENT_AUDIT.md`、`outputs/design04/audit/` | 完成；**D4-G0 PARTIAL**（发现 critical 公式错误） |
| 04B | 误差传播扩展 + 真实残差风险 | `INVERSE_DESIGN_ERROR_THEORY.md`、`outputs/design04/{error_theory,risk}/` | 完成；**D4-G1 PARTIAL**；design-time 校准 **FAIL** |
| 04C | 非理想介电 M0–M8 | `NONIDEAL_DIELECTRIC_MODEL.md`、`outputs/design04/nonideal/` | 完成；**D4-G2 FAIL**；H402 FAIL；H409 PASS |
| 04D | 黏度数据与模型、联合/H403 | `VISCOSITY_DATA_AND_MODEL_REPORT.md`、`outputs/design04/viscosity/` | 完成；**D4-G4 PARTIAL**；H404 FAIL；H403 NOT_SUPPORTED |
| 04E | 最小实验信息 + 共形/命中概率校准 | `UNCERTAINTY_CALIBRATION_REPORT.md`、`outputs/design04/acquisition/` | 完成；H407/H408 NOT SUPPORTED；**D4-G3 PARTIAL** |
| 04F | Repo A 360 身份/A0–A7 消融 | `CROSS_REPO_ABLATION_REPORT.md`、`outputs/design04/cross_repo/` | 完成；**D4-G5 FAIL**；H405 FAIL |
| 04G | 可调用多物性逆向设计程序 | `MULTIPROPERTY_DESIGN_REPORT.md`、`scripts/design04/multiproperty_design.py`、`outputs/design04/multiproperty/` | 完成；**D4-G6 PASS** |
| 04H | 针对性 MD 机制验证 | `MD_MECHANISM_VALIDATION.md` | **BLOCKED**（环境缺极化力场/am1bcc；未运行；无伪造） |
| 04I | 冻结候选 + 独立验证方案 | `FROZEN_CANDIDATE_FORMULATIONS.csv`、`PROSPECTIVE_EXPERIMENT_PROTOCOL.md`、`outputs/design04/multiproperty/frozen_*` | 完成；**D4-G7 PASS**；**D4-G8 NOT_ACHIEVED** |
| 04J | 理论整合/查新/测试/图 | `NOVELTY_AND_COMPETING_RESEARCH.md`、`DESIGN04_*`、`tests/test_design04.py`、图 | 完成；**D4-G9 PASS** |

其他交付：`DESIGN04_DATA_PROVENANCE.md`、`DESIGN04_REPRODUCIBILITY.md`、
`docs/design04/figures/`（5 图，PNG+SVG）、`docs/design04/SHA256SUMS.txt`。

## 2. 核心科学结果（按 WP）

### WP04A 审计
- 41 项检查：29 PASS、12 FINDING、0 MISMATCH；数据计数/哈希/33 项既有测试通过。
- **critical**：DESIGN-03B/C 对 Lichtenecker/Looyenga/CM 把 $x$ 当 $\phi$、$F_x$ 漏
  $d\phi/dx$，有限差分不匹配 **100%**（修正后 0%）；修正后 $|F_x|$ 变化 >20% 的行 17.7%，
  `delta_max` 变化 >20% 9.2%，"信息足够"比例 0.490→**0.459**；误差矩阵需按 $\phi$ 重算
  （独立高斯 0.514/0.543→0.449/0.492）。其余：候选数 13×4 表述不符（实为 90 行/13 对/
  37 组）、Tier A "7 体系"漏写 24 条 (DOI,pair,T) 曲线、RK 只有 RK3、holdout 描述不一致、
  风险分方向冲突（−z(F_x) vs +z(F_x)）、无多重比较校正。

### WP04B 误差传播与风险
- 修正 $\phi$ 基灵敏度（8,685 行）：Looyenga 下 aprotic/protic/water 中位 $|F_x|$
  5.67/15.83/36.40，κ 0.200/0.071/0.034；"信息足够"比例 0.333/0.496/0.392；
  **15.5% 任务在 Looyenga 下不可达**（argmin 落边界）。
- 一阶高斯传播：MC/解析中位比 0.93–0.97（δ≤1），80% 覆盖 0.83–0.86；二阶修正只改善
  中等 δ 的方差比（δ=1: 0.934→0.987），**CRPS 无净改善**（δ=2: 0.093→0.165）。
- 修正误差矩阵（φ 基）：独立高斯 0.449/0.492（Licht/Looyenga）；CRAFT 0.321/0.349；
  M0 0.267/0.284；同向偏置 0.465/0.454；真实残差仍显著差于理想高斯。
- 真实端点下设计误差：S1 Looyenga hit 0.557、mean|Δx| 0.153；M0 0.185/0.342；
  CRAFT 0.384/0.229 → **规则结构误差与端点误差共同主导**。
- D4-G1 场景（435 任务×2 规则，端点诱导偏移）：Gaussian/CRAFT/M0 的 Spearman
  0.83/0.92/0.72、80% 覆盖 0.85/0.86/0.89（覆盖达标）；**CRPS 相对一阶高斯无改善
  （−9.6%～−271%）**；同向偏置覆盖 0.12/0.00 → **D4-G1 PARTIAL、H401 PARTIAL**。
- 设计前风险（dev 训练→独立 test）：S7 物理组合 AUC **0.857**（contrast 0.864），
  但 Brier **0.203**、ECE **0.199**（dev 失败率 0.144 vs test 0.443）、50% 覆盖命中
  **0.700**（D3-G3 仍 FAIL）→ **D4-G3 在 design-time 模型上 FAIL、H406 FAIL**。

### WP04C 非理想介电
- dev 选出的强基线 **M5**（Lichtenecker+log RK1，a1=0.189）：dev LODO RMSE 1.585；
  独立测试 overall **4.385** [2.608,5.918]、protic **4.117** [2.678,5.465]。
- M6 **3.715**（−15.3%，ΔCI [−1.708,0.218]）、M7 **4.152**（−5.3%，CI 跨 0）→
  均未同时满足整体与 protic ≥10% 且 CI 不跨 0 → **D4-G2 FAIL、H402 FAIL**。
- M8（每体系 1 个混合测量点）：overall **1.910**（−56.4%）、protic **0.763**（−81.5%），
  CI 不含 0；作为 budget-1 信息单独报告，不计入无测量主判定。
- H409 PASS（M6 统一模型在 protic/aprotic 均不劣于分区）；纯极限/对称/量纲检查通过；
  M7 参数 `one`/`p_mean` 相关 0.953、`one_T` 不显著；测试分布偏移（max ε 169.76 vs 79.98；
  198 water 点来自 1 DOI）；core239 覆盖 18/31 dev、29/59 test 分子。

### WP04D 黏度与联合
- 数据分层（动态 Pa·s；排除 86 行运动黏度/无可靠密度换算）：**Tier A/B 24 个
  (DOI,pair,T) 体系 / 7 对 / 3 DOI**（A 49 点，其中仅 1 个内点；B 191 点）；
  Tier C 13 体系/169 点/6 DOI；Tier D 4 体系。目标 ≥30 同 DOI 体系 **未达**。
- 留出体系黏度 log-MAE：GBM **0.068**、RF 0.074、Arrhenius 0.166；
  联合设计 hit_both **0.643**（n=24 体系）→ 数值判据达标但体系数不足 →
  **D4-G4 PARTIAL、H404 FAIL**。
- H403（介电/黏度非理想性共享机制）：Tier A+B 内点 partial Pearson −0.368
  （CI [−0.368,0.637]，仅 3 DOI 簇），Tier C 反号 → **NOT_SUPPORTED**。

### WP04E 最小信息与可靠区间
- 1,737 任务、0/1/2/3 预算：固定网格 P1 命中 **0.911 / 0.975 / 1.000**；
  复杂策略在 b1 最好与 P1 持平，b2 P7 0.986（Δ+0.011，CI [0.000,0.027] 含 0），
  b3 均未超 → **H408 NOT SUPPORTED**。
- 共形（dev 校准）：推荐 x 全局 split 名义 0.8/0.9 覆盖 b0 **0.454/0.608**、b3 0.672/0.812；
  点级名义 0.9 覆盖 b0 0.560、b3 0.753；仅 4 个严格 cell 通过；normalized/cluster-max
  常 >2× 宽 → **H407 NOT SUPPORTED**。
- 命中概率：冻结预算合并 Brier 0.113、ECE 0.091、AUC 0.886（logistic 斜率 0.285；
  线性 0.848），budget-0 Brier 0.272/ECE 0.221 失败 → **D4-G3 PARTIAL**；
  D3-G3 50% 覆盖命中 0.700 < 0.90 → FAIL 保持。
- 最小信息（P1）：整体 80% 命中需 b1；90% 需 tier 0.5 b2、tier 1/2 b1；aprotic 多可 b0；
  protic b1（tier 0.5 的 90% 需 b2）；water b3（tier 2 需 b2；仅 1 DOI）。

### WP04F 跨仓库 A0–A7
- 身份/合法性/泄漏审计：360 并集（239+246，重叠 125）；27 salt/ion + 1 neutral complex
  排除；Li 合法中性供体 156；A0–A6 覆盖 360/239/239/246/156/246/**88**；
  `target_*`/legality/EA 不进特征。
- 纯 ε primary complete-case（n=88）：A0 Ridge MAE **12.81**，A6 **21.45**（+67.5%，
  CI [−3.44,26.07]）；纯黏度（n=59）：A0 0.903，A6 **1.006**（+11.4%，CI 跨 0）；
  设计风险：A0 AUC 0.728/Brier 0.272，A6 0.419/0.452，经典 $F_x$ 0.856/0.176。
  → **D4-G5 FAIL、H405 FAIL**；仅个别层（A1 ElasticNet ε Δ−2.23）与 A7 Ridge 混合物
  有探索性信号，未达预注册主判定。

### WP04G/I 多物性程序与冻结候选
- 程序 `multiproperty_design.py`：CLI+API、联合可行区间、MC 联合命中概率、风险容忍度、
  AD/缺失信息/下一实验、无任意加权总分；**D4-G6 PASS**（测试通过）。
- 在 24 个 Tier A/B 体系/207 任务上回顾性评估：hit_both **0.576**；
  **aprotic 99/99 全命中；protic 可行任务 hit_ε 0.000、32.4% 不可达** → 强 protic 失败。
- 冻结 5 候选（5 二元体系、2 类化学体系；`FROZEN_CANDIDATE_FORMULATIONS.csv`），
  回顾性评分 hit_both **0.60**（C03–C05 通过；C01/C02 强 protic ε 实测 33.09/37.39 vs
  目标 22.27/26.74 失败）；证据等级 5（回顾性）；**D4-G8 NOT_ACHIEVED、D4-G7 PASS**；
  所有体系均已在公开文献报道，不是新化学体系；前瞻协议见 `PROSPECTIVE_EXPERIMENT_PROTOCOL.md`。

### WP04H MD
- **BLOCKED_ENVIRONMENT_INCOMPLETE**：无验证的极化/Drude/fluctuating-charge 力场；
  am1bcc 不可用（mmff94/gasteiger 不足）；BF4⁻/PF6⁻ 键参数缺失；固定电荷 MD 历史
  介电门 1/12 通过、11/12 低估；HPC 可达但未提交新作业。无 MD 数据/结论；
  03E/04C 机制仍为假说；D3-G5 保持 FAIL。

## 3. 验收门（预注册）与假设

| 门 | 判定 | 关键证据 |
|---|---|---|
| D4-G0 | **PARTIAL** | 41 checks: 29 PASS/12 FINDING/0 MISMATCH；critical x/φ 公式错误；计数/哈希/测试通过 |
| D4-G1 | **PARTIAL** | Spearman 0.83–0.92、覆盖 0.85–0.89 达标；CRPS 改善为负；二阶无净增益；同向偏置覆盖 0.12/0.00 |
| D4-G2 | **FAIL** | M6 −15.3% CI [−1.708,0.218]；M7 −5.3% CI 跨 0；protic −3.0%/−0.3%；M8 budget-1 另计 |
| D4-G3 | **PARTIAL** | 条件命中概率 Brier 0.113/ECE 0.091 过、斜率 0.285 败；design-time 风险 Brier 0.203/ECE 0.199 败；无可全过 |
| D4-G4 | **PARTIAL** | 24<30 体系；log-MAE 0.068≤0.20；joint hit 0.643≥0.60；H403 NOT_SUPPORTED |
| D4-G5 | **FAIL** | A6 相对 A0 在 ε/黏度/风险均未独立改善（Ridge 主判定） |
| D4-G6 | **PASS** | 程序 CLI+API 端到端、测试通过、候选产出 |
| D4-G7 | **PASS** | 5 候选/5 体系/2 类/字段完整/文献分类 |
| D4-G8 | **NOT_ACHIEVED** | 无前瞻实验/冻结后独立新数据；仅回顾性等级 5 |
| D4-G9 | **PASS** | 12+ 一手来源竞争审计、明确新增内容与可证伪条件（非系统综述） |

假设：**H401 PARTIAL；H402 FAIL；H403 NOT_SUPPORTED；H404 FAIL；H405 FAIL；
H406 FAIL；H407 NOT_SUPPORTED；H408 NOT_SUPPORTED；H409 PASS；H410 PARTIAL**
（详见 `DESIGN04_HYPOTHESIS_REGISTER.md`）。

## 4. 与 DESIGN-03 的关系（不重写历史）

- DESIGN-03 的负结果/门判定原样保留；本阶段在其上修正了 03B/C 的公式错误（新数字在
  WP04B 单独交付，旧文档不回溯改写）。
- 03D 负结果（目标导向选点不优于固定网格）在 WP04E 被更严格地复现（H408 NOT SUPPORTED）；
  03C 风险 AUC 高但 D3-G3 仍 FAIL，本阶段进一步显示"排序好 ≠ 概率校准好"；
  03E 的 protic 正过量在 WP04C/I 中被独立测试/候选评分复现（M6/M7 失败、M8 成功、protic
  候选失败）；03F 的黏度瓶颈与自设上限有关，本阶段在更大匹配集上显示 ε 非理想性是强
  protic 体系的瓶颈。
- 证据等级混用问题：CRAFT/M0 残差池用于理论评估（oracle 误差分布）、WP04I 仅回顾性；
  没有把回顾性插值/测试集结果称为前瞻验证（D4-G8 NOT_ACHIEVED）。

## 5. 交付清单

- 必交：`DESIGN04_MASTER_PLAN.md`、`DESIGN04_HYPOTHESIS_REGISTER.md`、
  `DESIGN03_INDEPENDENT_AUDIT.md`、`INVERSE_DESIGN_ERROR_THEORY.md`、
  `NONIDEAL_DIELECTRIC_MODEL.md`、`VISCOSITY_DATA_AND_MODEL_REPORT.md`、
  `UNCERTAINTY_CALIBRATION_REPORT.md`、`CROSS_REPO_ABLATION_REPORT.md`、
  `MULTIPROPERTY_DESIGN_REPORT.md`、`MD_MECHANISM_VALIDATION.md`、
  `FROZEN_CANDIDATE_FORMULATIONS.csv`、`PROSPECTIVE_EXPERIMENT_PROTOCOL.md`、
  `NOVELTY_AND_COMPETING_RESEARCH.md`、`DESIGN04_GATE_STATUS.csv`、
  `DESIGN04_NEGATIVE_RESULTS.md`、`DESIGN04_COMPLETION_REPORT.md`。
- 附加：`DESIGN04_DATA_PROVENANCE.md`、`DESIGN04_REPRODUCIBILITY.md`、
  `SHA256SUMS.txt`、`figures/*`（5 PNG + 5 SVG）、`tests/test_design04.py`。
- 数据/脚本/模型：`outputs/design04/`（约 100+ 文件）、`scripts/design04/`（14 个脚本）、
  `data/design04/repoA_handoff/`（只读副本）。

## 6. 验证与复现

- 测试：`.venv/Scripts/python.exe -m pytest tests/test_design01.py tests/test_design01_1.py
  tests/test_design02.py tests/test_design03.py tests/test_design04.py -q`
  → **45 passed**（既有 33 + 新增 test_design04 12 项）。
- 复现顺序与环境见 `DESIGN04_REPRODUCIBILITY.md`；主种子 20261217；
  哈希清单 `docs/design04/SHA256SUMS.txt`。
- 提交：`design04` 分支（从 `design03@0e048bc`）；未合并 `main`；未修改第一仓库。

## 7. 未解决与下一步（按科学价值）

1. **前瞻实验**：按 `PROSPECTIVE_EXPERIMENT_PROTOCOL.md` 在新温度/新组成/独立批次上
   验证冻结候选（当前仅回顾性；D4-G8 NOT_ACHIEVED）。
2. **protic 物理模型**：M6/M7 未过强基线；M8（1 个混合测量点）大幅改善，说明需要
   少量混合信息或更好的关联物理模型；可极化/Drude MD 与 HBD 交叉关联理论待做
   （当前 MD BLOCKED；D3-G5/D4-G2 保持 FAIL）。
3. **分布偏移下的校准/风险**：dev→test 失败率 0.144→0.443；需要重要性加权/分层先验、
   分组 conformal 与 OOD 检测；当前 D4-G3 PARTIAL。
4. **黏度数据扩展**：严格同 DOI/pair/T 体系需 ≥30（现 24）；需真实文献/补充材料恢复，
   不能放松 Tier 规则；H403 共同机制仍 NOT_IDENTIFIABLE。
5. **Repo A 接口**：主判定无独立增益；A1/A7 的探索性信号需在更大 balanced 数据与
   合法 Li 子集上复验，并反馈第一仓库（不修改第一仓库）。
6. **多组分/含盐/温度/电化学窗口**：当前仅二元中性溶剂；含盐电解液、液相稳定性和
   电化学稳定性需新数据与新协议。
