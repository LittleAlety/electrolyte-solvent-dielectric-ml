# 原始 v2 最终总验收（零计算成本，2026-12-16）

- 分支 `codex/wpb5-d6-d8-20261212`，HEAD 之前为 `0898d99`
- 性质：只汇总已完成的证据，**不启动 T6、不提出 H704+、不改任何验收阈值**
- 依据：`docs/V2_SCIENTIFIC_GAP_CLOSURE_20261216.md`、`docs/WPB7_*.md`、
  `docs/handoffs/wpb5_d3_1_d4_20261211/*`、`outputs/physics_completion/` 下已提交产物

---

## 1. 科学结案分类（PI 建议，已记录）

| 工作 | 状态 |
|---|---|
| WPB1 方法审计 | **CLOSED** |
| WPB2 生产系综（48/48） | **CLOSED** |
| WPB3 排序与机制 | **COMPLETED_WITH_LIMITATIONS** |
| WPB4 外部验证 | **NOT_PASSED** |
| WPB5 主动学习 | **CLOSED_NEGATIVE_RESULT** |
| WPB6 显式微溶剂化 | **LIMITED** |
| WPB7 H701–H703 | **CLOSED_NEGATIVE_RESULT** |
| T6 新增计算 | **NOT_AUTHORIZED**（未启动） |

## 2. 原始 v2 三问矩阵

| v2 科学问题 | 已有证据 | 回答程度 | 未解决边界 |
|---|---|---|---|
| **Q1 哪些缺失物理会改变筛选决策？** | 方法审计：泛函效应均值 0.345 eV、基组效应 0.024 eV、竖直/绝热成对符号 27/28 与 28/28、四设定 Top-2/Top-3 完全一致；系综效应 `S_f` 0.0340 eV、`S_Li` 0.2682 eV；Li 配位 `D_coord` −0.0987…+1.791 eV；显式微溶剂化 `S_LiR` 0.042–0.178 eV | **实质性回答**：不同物理层级的排序改变程度不同；固定连续介质对氧化排序改变有限，Li⁺ 配位与显式溶剂化改变更大 | 无普遍的结构—机制规律；H701 检验的电子结构描述符未过门槛 |
| **Q2 表观排序翻转是否超过方法不确定性？** | 132 对三态判定：provisional STABLE 111 / UNRESOLVED 16 / VETOED 3 / ROBUST_INVERSION 2；certified STABLE 22 / UNRESOLVED 3 / VETOED 3 / NOT_CERTIFIABLE 104 / **certified ROBUST_INVERSION 0**；P0-2 标签刷新后三态分类完全不变 | **部分回答**：翻转存在但认证不足；认证比例 22/132（16.7%）；两个 provisional inversion 仍是开放问题 | 认证翻转缺失；翻转的物理机制未统一（`docs/V2_UNIFIED_FRAMEWORK_20261216.md`） |
| **Q3 恢复经过验证的目标排序最低需要多少计算成本？** | FULL12 回放：3 BETTER / 20 MIXED / 9 WORSE，**无稳定优势**；G3 频率成本分母 102.384 core-h，`NOT_CERTIFIED`；价格感知 0/8 `LOWER_COST`（vs ranking_aware） | **只回答了指定 DFT target model 的查询预算问题** | target model 未通过外部验证（Gate 1 `NOT_PASSED`，τ_b=0.4286，tier-1=0）；“实验验证的目标排序”未建立 |

## 3. 假设否定矩阵（预注册门槛 → 实际结果）

| 研究 | 假设（被否定者） | 预注册判据 | 实际结果 | 裁决 |
|---|---|---|---|---|
| FULL12 主动学习 | 更复杂的模型驱动采集一定更好 | D7.2 配对比较；停止预算 | 3 BETTER / 20 MIXED / 9 WORSE；`knn_v1` 停止预算 14/32、`model_v2` 9/32 | **无优势** |
| P0–P3 扩池 | 增加候选数量一定提升决策可辨识性 | 每轴：全部新分子 `minsep≥h_hi=0.0422` 且低于阈值比例不升 → SUPPORTS | P0 `S_f` 否定（非 FRAGILE）；P1 名义否定（FRAGILE）；P2 `S_f`/`S_Li` 否定（FRAGILE）、`D_coord` MIXED；P3 `S_f` FRAGILE、`S_Li` MIXED、`D_coord` FRAGILE；**无一 SUPPORTS** | **否定/混合** |
| 价格感知采集 | 加入价格信息一定优于 ranking_aware | `LOWER_COST`：成功数不减且中位成功成本 ≤0.8× | vs ranking_aware 0/8 LOWER_COST（0.80–1.00）；vs uncertainty 2/8（A 轴 krr/gpr 0.48/0.47） | **未建立优势** |
| **H701** | 当前电子结构/配位描述符改善未见家族 `D_coord` 预测 | LOFO MAE(c) ≤ 0.8×MAE(b) 且 ≥2/3 折不变差 | 线性 1.82×（4/11 折）；kNN 0.89×（7/11 折） | **FAIL** |
| **H702** | 安全裕量 `M_k` 的符号可预判 Top-k 变化 | ≥8 对、准确率 ≥80%、预测“不变”假阳性 ≤10% | 19 对、准确率 63.2%、假阳性 0/8 | **FAIL** |
| **H703** | 当前 V(q) 决策价值函数显著降低查询成本 | 中位成本 ≤0.8× ranking_aware 且成功数不降 | 成本比 A 轴 1.000/0.957/0.957；B 轴 1.009/1.000/1.000（B 轴成功 2–5/20） | **FAIL** |

**H702 的额外事实（事后分析，不改 FAIL）**：混淆矩阵
P(不变)/实际(不变)=8、P(不变)/实际(变)=0、P(变)/实际(不变)=7、P(变)/实际(变)=4；
“始终预测不变”基线 78.9% > H702 的 63.2%，“始终预测变化”21.1%；`M_k>0` 的覆盖率 8/19
= 42.1%。因此 `M_k>0 ⇒ Top-k 在包络内稳定` 成立（安全**认证**信号），但
`M_k≤0` 只是“未认证”，不是“会翻转”。H702 的 FAIL 不因该解释而改变。

## 4. 结论证据等级

| 等级 | 内容 | 来源 |
|---|---|---|
| **A 数学恒等式 / 闭合** | `D_coord = S_Li − S_f`；`D_coord = ΔG_bind(+) − ΔG_bind(0)`（Li⁺ 参考抵消）；`G = E_el + thermal`；T2 闭合最大误差 0.0（23 分子） | `wpb7_20261216/coordination_decomposition.json` |
| **B 认证计算结果** | 48/48 严格系综标签（G1 PASS）；132 对中 certified STABLE 22、UNRESOLVED 3、VETOED 3、NOT_CERTIFIABLE 104、certified ROBUST_INVERSION 0 | `wp5_v3/uncertainty_index.json`（2026-11-26 与 2026-12-16 重建两版） |
| **C 描述性 / 探索性** | P0–P3 扩池判定（FRAGILE/MIXED）；H701/H702/H703（回顾性）；价格感知；T3 决策模型数值；T4 回放端点检查 | 相应 `outputs/` 与 `docs/` |
| **D 外部有效性** | 无 tier-1 条目；系列趋势 τ_b=0.4286（21 对、7 个覆盖物种）；引用必须带条件声明 | `anchor/`、`wp4_anchor_comparability.json` |

## 5. 外部有效性（Gate 1）

- **Gate 1 维持 `NOT_PASSED`**：tier-1 可定量热力学验证 **0**；tier-2 系列趋势 **14**
  （7 个模型覆盖物种 → 21 对，τ_b=0.4286，15 concordant / 6 discordant）；
  tier-3 不可用 **73**。
- 文献归属已核实（Ue 1994 / Okoshi 2015 转录，+3.28 V 换算已验证）；但 14 个数值仍是
  `transcription_only`（Ue 全文付费墙、Fig. 1 为图像），**未升级**。
- 不可比性：计算量 = SMD 连续介质绝热单电子氧化自由能；实验量 = 不可逆分解 onset
  （介质含盐、无显式溶剂）。禁止写成“生产 DFT 排序已被溶液实验验证”。

## 6. 成本总审计

| 口径 | 数值 (core-h) | 说明 |
|---|---|---|
| **频率计算成本（主集 48 态，实测 AnFreq 基）** | **102.384** | 证据 pass 49.024 + 重复频率 53.360（`anfreq_cost_basis.csv`） |
| **完整标签成本** | **未完全计量** | 上游 Opt/构象搜索未保留计时日志 → 不能假装为零；G3 标注上游 Opt 未计入 |
| **主集历史生产账本** | **557.185** | `production_cost_ledger.csv` 60 行（48 态 + M_tzvpd），58 complete / 2 incomplete；含 Opt/NumFreq 历史 |
| **扩展 P0–P3 实测** | **385.000** | P0 75.584 + P1 49.055 + P2 208.516（超预估 80–160）+ P3 51.845 |
| **已记账合计（生产账本 + 扩展）** | **942.185** | 仅覆盖以上两项账本；**不含** WPB1 方法审计、WPB6 等其他单独账本，也不是全仓库从建库至今的全部支出 |

> 口径纪律：`core_hours = sacct TotalCPU / 3600`；`wall×cores` 只是单独标注的估计，
> 不当成本；`CPUTimeRAW` 禁用。P0–P3 预留与实际：P0 75.584/192、P1 49.055/240、
> P2 208.516（超出）、P3 51.845。

## 7. 后续开放问题（不强行给结论）

1. **可迁移的预测规律**：H701 否定的只是当前具体描述符与 LOFO 检验，不是全部电子结构
   描述符空间；需要新的、独立验证的假设。
2. **外部验证**：tier-1 条件匹配的可逆热力学锚点缺失；需要新的文献/实验或把模型扩展到
   同条件。
3. **稳健翻转的机制**：2 个 provisional ROBUST_INVERSION 的参数化与物理来源未认证。
4. **还原轴**：受物种身份（Li-centered vs molecule-centered）限制，未建立分子中心还原
   排序。
5. **WPB6 显式微溶剂化**：修正 SL 数据后结论为只有两对过 0.05 eV；DME⁺ 系综仅 1 个
   有效成员、DEC⁺ `MISSING_STATE`、Normal/VeryTight 混用、仅 4 个分子。
6. **完整标签成本**：上游 Opt/构象搜索未计时。
7. **Phase II–IV**（真实配位 population、MD、盐阴离子、电极界面）——不在 MVP 范围内，
   未授权。

## 8. 纪律状态

- 三个 WPB7 假设均 FAIL 后：**未启动 T6、未新增 DFT、未提出 H704+、未修改验收阈值**。
- 冻结产物：`blind_replay/`、`blind_replay_model_v2/` 未改；`wp5_v3/` 于 P0-2 按要求在
  新标签上重建（旧表备份在 `wp5_v3_frozen_20261126/`）；`production_cost_ledger.csv`
  未改；`data/anchors/within_series_ordering.csv` 未改。
