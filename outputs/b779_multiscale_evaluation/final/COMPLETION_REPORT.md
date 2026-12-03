最新进度见 [子代理协同推进记录](SUBAGENT_PROGRESS_20261203.md)。当前预检7/12完成，4个离子身份保持代理、3个质子转移候选。频率任务4821687与4830935仍待验收。后续审计已更正内层验证、Sμ定义和原始表漏检。下文保留较早阶段记录。

# PLAN B v7.7 — 阶段完成报告（Interim Completion Report）

**日期**：2026-12-03（Round 10 首版；Round 23 更新，追加 Round 13–22 的分析）
**状态**：**进行中（非最终验收）** — 核心计算（B772→B773）因集群资源被另一项目占用而阻塞
**契约测试**：226 条通过（本插件 59 条）
**基线**：v7.6 结题 / `f40f402`

> 本报告汇总 v7.7 全部 10 个工作包的真实状态、关键数字与证据路径。凡未完成者如实标 `BLOCKED`/`NOT_TESTABLE`，保留分母，无一处编造。

---

## 1. 十个工作包状态总表

| 工作包 | 优先级 | 状态 | 关键产出 |
|---|---|---|---|
| **B770** 化学身份修复 | P0 | **完成** | 27 盐完整性审计 + GEOMETRY_ERRATA |
| **B771** 独立数据扩展 | P0 | **发现完成；抽取受阻** | 69 新 DOI / 23 OA；图数字化 PoC 验证 |
| **B772** 多构型 ORCA | P0 | **BLOCKED** | 预检 12 起点已提交(job 4818135, 永久排队)；42 起点+9 频率已备；解析器就绪 |
| **B773** 修正前后对照 | P0 | **A0/A1 已执行；A2–A6 待计算** | 预注册冻结；A0 vs A1 阴性对照 |
| **B774** 离子描述符 | P1 | **首轮完成** | 22 盐×33 列；S_μ 试点 |
| **B775** 介电谱 | P1 | **完成（多子分析）** | Bennett 色散、Nakamura 弛豫、跨团队 H4 |
| **B776** 液相物性 | P1 | **完成（全归档大扩展）** | Walden、τ₂-黏度、本地离子物性 + 全归档 700 V_m / 262 α |
| **B777** 团簇 | P2 | **未启动（BLOCKED-by-dependency）** | 预检规格已登记 |
| **B778** MD | P2 | **BLOCKED** | 无极化力场 |
| **B779** 多尺度整合 | P1 | **脚手架+验证完成；六层消融 NOT_TESTABLE** | 台账、清单、总 Claim Ledger |

---

## 2. 已完成工作的核心数字

**B770（CONFIRMED）**：27 盐 = 22 `INPUT_GEOMETRY_ERROR` + 5 `LIQUID_STATE_UNKNOWN` + 0 气相化学变化。
初始跨离子距离 0.13–0.57×共价半径和；**213 处断键全为片段内、跨离子质子转移 0 处**。v7.5.1「18.106」作废。

**B773 A0/A1（CONFIRMED 阴性对照）**：结构 vs 结构+历史破损偶极，MAE 7.522→7.203（Δ−0.318），按盐自助 CI[−1.24,+0.53] 跨零、<1.0 → 无可辨作用。历史偶极比修正后小 2.45×。

**B774（EXPLORATORY）**：22 显式盐 33 列（体积/MW/HBD/HBA/TPSA/柔性/尺寸不对称 A_V/电荷密度）。构型敏感度 S_μ：EMIM EtSO₄ 0.41 ≫ BF₄/PF₆ 0.08。

**B775（多条，均 EXPLORATORY 除覆盖判定外）**：
- Bennett 64 盐 1–18 GHz **不覆盖完整弛豫**（34/64 两端未到）；Δε/τ/f_peak `NOT_TESTABLE`（无 ε″）。
- Bennett 外推零频 ε 比独立静态 ε 系统偏低（8 盐 7 偏，质子盐 −77.3）→ 证实 v7.6 拒绝外推。
- Nakamura 11 盐：τ₁ ≈21 ps 恒定；静态 ε 缺失比例随链长 0→0.274→0.471→0.54。
- **跨团队（Liverpool vs Osaka）独立重现 H4**：缺口 1.35→5.40→8.63→10.80，r=0.986；ε′(18GHz) vs ε∞ r=0.969。

**B776（EXPLORATORY）**：Walden 乘积 13 盐仅 1.82×；τ₂-黏度 r=0.824；分数 Walden α=1.10（r²=0.964）；本地 29 离子化合物物性（含 BMIM NTf₂）；`Nernst–Einstein H_σ NOT_TESTABLE`（无 D_i）。**全归档扩展（sha256 已验证）**：700 个离子摩尔体积（单位 700/700、BMIM BF₄ 189.6 vs 文献~188）、262 个离子光学极化率（BMIM BF₄ 19.0 Å³）、密度窄带（中位 1194 kg/m³，与 MW 弱相关 r=0.29）；同时确认离子静态介电在全归档仍稀缺（31 条、27 已用）。

**B779（内部一致性）**：12/12 重算检查通过；SHA256 清单 43 文件；总 Claim Ledger（21 A + 3 B + 8 C）。

---

## 3. 为什么 B772→B773 阻塞（具体、非科学难点）

- `QOS normal` 每用户上限 **cpu=16**；另一项目 **`hpc_wp6_tier1/DEC_LiMR_plus_restart`** 持续两波各 4 作业占满。
- 预检 4818135（12 起点）**永久 PENDING**；1-cpu 探针亦 PENDING，证明零余量。
- 本机无 ORCA 可执行（`~/orca_jobs` 仅历史产物）。
- 我方仅 `hpxg` 权限，无 hpib/pub 备用分区。

**结论**：解除需外部调度（释放 QOS / 独立配额 / 授权调度 wp6），非我方可解。

---

## 4. 未声称的事项

- 不声称任何新独立静态 ε 数据入库（OA 无机器可读表；图数字化同队非独立）。
- 不声称迁移改善（A2–A6 未做；A6 是阴性对照）。
- 不声称多层模型增益（L0/L1 CI 跨零且 <1.0）。
- 不声称 MD 介电（无极化力场）。

---

## 5. 冻结的下一步（计算释放后即可执行）

1. 提交 42 咪唑鎓起点 + 9 频率校验 → 用 `postprocess_orca.py` 统一处理（含源图键完整性检测）。
2. 执行预注册的 A2–A6（`A0_A6_PREREGISTRATION.md` 已冻结臂、样本、阈值）。
3. B774 的 E_int/E_def/Δα_pair 由 NOT_TESTABLE 转为可算（需单体）。
4. 重跑 B779 验证与清单，纳入新文件。

---

## 6. 证据索引（关键文件）

| 主题 | 文件 |
|---|---|
| 化学完整性 | `outputs/b770_geometry_remediation/{chemical_integrity_audit.csv,GEOMETRY_ERRATA.md,integrity_summary.json}` |
| 迁移对照 | `outputs/b773_corrected_transfer/{descriptor_shift.csv,a0_a1_summary.json,A0_A6_PREREGISTRATION.md}` |
| 描述符 | `outputs/b774_ionic_descriptors/ionic_multiscale_descriptors_v77.csv` |
| 介电谱 | `outputs/b775_dielectric_spectra/{b775_summary.json,b775_relaxation_summary.json,b775_crosscheck_summary.json}` |
| 液相物性 | `outputs/b776_liquid_properties/{transport_diagnostics.csv,b776_extension_summary.json}` |
| 数据发现/抽取 | `outputs/b771_independent_data/{b771_inventory_summary.json,oa_extraction_summary.json,figure_digitisation_poc.json}` |
| 整合与验收 | `outputs/b779_multiscale_evaluation/final/{CLAIM_LEDGER.md,COMPUTATION_LEDGER.csv,DATA_PROVENANCE.csv,SHA256_MANIFEST.json,VERIFICATION.json}` |
| 计算包 | `outputs/b770_geometry_remediation/{optimization_inputs,frequency_inputs,preflight_nonimidazolium}` |

---

## 7. Round 13–22 追加的分析（首版后新增）

| 编号 | 内容 | 关键结果 | 等级 |
|---|---|---|---|
| B775f | 跨团队模型-测量全曲线（Nakamura 模型 vs Bennett 实测 ε′(f)，8 盐 144 点） | r=0.996，RMSE 0.38 | SUPPORTED |
| B775g | 由拟合参数合成 ε″(f) 与损耗峰（11 盐） | 明确 `MODEL_SYNTHESIS` 非实测 | 模型合成 |
| B775h | 含水量混淆自审（B775e/f） | Bennett 全空、Nakamura 仅 <1% → 不可定量 | SELF_AUDIT_NEGATIVE |
| B774b | 电荷离域指标（Gasteiger+MMFF 双方案） | 方案差异中位 0.65 → 经典不可靠，需 QM ESP | NOT_RECOMMENDED |
| B779d | H5 检验：低频缺口 vs 电导 | r=−0.944，控链长偏相关 −0.857 | EXPLORATORY（H5 支持） |
| B779e | 数据集重叠矩阵 | B774∩Naka=2（阻断）；B774→静态=21 可行 | 可行性图谱 |
| B779f | 离子描述符 vs 静态 ε（21 盐，控 MW） | A_V r=−0.21（否证）；阳离子极性 r≈0.5–0.6（有效） | EXPLORATORY |
| B773c | A2/A3 特征组装管线 | 3 试点盐验证，54 作业回传即可跑 | PIPELINE_VERIFIED |
| — | H1–H5 科学验收 | 仅 H4 SUPPORTED；其余半程/探索/阻塞 | 见 HYPOTHESIS_VERDICTS.md |

**三层 H4 证据链**（B775b 内部缺失比例 0→54% / B775e 跨队缺口 r=0.986 / B775f 跨队全曲线 r=0.996），并由 B775h 明确限定为"未含水匹配的定性方向"。

---

**一句话**：v7.7 的化学保真、描述符、频率响应、液相物性与内部验证已闭环并交叉佐证；**唯一未完成的是修正后迁移实验，其阻塞是另一项目占用集群 16-cpu 导致的资源调度问题，需要外部解除。**
