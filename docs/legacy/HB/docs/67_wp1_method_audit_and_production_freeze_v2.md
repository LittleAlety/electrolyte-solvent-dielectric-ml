# WPB1 方法审计与生产协议冻结（v2）

**审计 ID：** `wp1_method_audit_2026` · **批次：** `physics_completion_v1`
**日期：** 2026-11-26 · **审计员：** WPB1 method auditor
**权威方案：** `核心文件/ranking-electrolyte-materials-v2.1.md`、`核心文件/电解液排序稳定性-综合核心方案-v3.0.md` §7 / §12 / §15
**机器可读登记：** `config/production_method_freeze_v1.json`（冻结协议，未改动）+ `outputs/physics_completion/method_audit/wp1_audit_2026/audit_registry.json`（本次审计证据登记）

> 本文档是 WPB1 的交付：用可复核的数值证据说明「为什么选 wB97X-D4 / def2-TZVPD / SMD 乙腈」，并登记审计限制。它**不是**按结果反推出来的方法选择——生产方法在 2026-10-17 已冻结（`production_method_freeze_v1.json`，schema 1.3），本审计是对该冻结的独立 benchmark 与再确认；审计没有改变方法，只登记证据与限制。选择依据明令禁止使用「翻转更多 / 更好看的 Top-k / 目标名单」。

---

## 0. 结论先行

| 项目 | 结论 | 证据 |
| --- | --- | --- |
| 生产方法 | **wB97X-D4 / def2-TZVPD / SMD(acetonitrile) / 298.15 K / 1 mol·L⁻¹**；四主态 M、M+、[LiM]⁺、[LiM]²⁺ 统一基组；几何与频率 VeryTightOpt + AnFreq | `config/production_method_freeze_v1.json` |
| 冻结矩阵复核 | 128 单点 + 32 弛豫腿，**160/160** 逐格与原始 ORCA 日志一致（能量差 0.000 meV，基函数数一致，全部正常终止） | `verify_ledger.csv` / `verify_summary.json` |
| 泛函效应（竖直 IP） | 均值 **0.345 eV**，中位 **0.351 eV**，最大 **0.456 eV** | `method_effects.csv` |
| 基组/弥散效应（竖直 IP） | 均值 **0.024 eV**，中位 **0.025 eV**，最大 **0.039 eV**（约为泛函效应的 1/14） | 同上 |
| QC 可用率 | 含弥散 S2/S4 = **100%**（32/32 每设定）；无弥散 S1/S3 = **50%**（Li 态因缺弥散被判无效） | `qc_availability.csv` |
| 排序敏感性 | 四设定下 **Top-2、Top-3 完全一致**；28 对中竖直 **27/28**、绝热 **28/28** 符号一致；唯一翻转对 **EMC\|EC**（min\|Δ\|=0.027 eV ≪ 泛函效应 0.34 eV）不是决策 | `pair_gap_recompute.csv` |
| PC 边界带 | **method 轴已闭合（差分带 0.002129 eV）、geometry 轴未估 ⇒ 仍 UNRESOLVED（原因已变）**；绝对带 0.388 eV 只作绝对量声明；几何轴补测「最小版 0.4–0.8 CH / 对照版 0.7–1.2 CH」ESTIMATE，待批（见 §9.1） | `pc_method_band/` |
| 外部可比（气相） | 8 个实验 IP 锚点 + 2 个实验 EA 锚点；wB97X-D4 气相 IP 的 MAE **0.494 eV**、bias +0.493 eV；PBE0 气相对照未算（限制） | `anchor_gas_comparison.csv` |
| 溶液外部验证 | **tier 1 = 0**；tier 2 = 14（单系列趋势）；tier 3 = 73；只作同系列相对趋势，登记 `validation_limitation` | `anchor_solution_tier.csv` |
| 成本 | 冻结审计 **10.951 core-hours**（= 128 SP 8.885 + 32 弛豫腿 1.950 + EMC Li 几何 0.115）；与 A03 成本审计登记的 WPB1 10.951 CH 一致 | `cost_ledger.csv` |
| 失败/救援/重试 | 冻结矩阵 **0 / 0 / 0**；补充作业失败单列（见 §11） | `supplement_metrics.json` |
| r2SCAN-3c | 只作候选起点/廉价与几何层；本次 benchmark 偏差与排序相关性见 §7；**不写成既定目标标签方法** | `supplement_r2scan3c.csv` |

---

## 1. 审计设计

### 1.1 分子集与家族覆盖

冻结矩阵的 8 分子口径沿用 v3.0 §5.1 的方法审计集；为满足 WPB1 的家族覆盖要求，补充 **DMSO（亚砜，完整四态）** 与 **FEC（氟化环状碳酸酯，氧化轴 + 阴离子）**；并按 Lead 2026-11-26 追加（来源 WPB4 决策 4），把 **PC（C05，Top-3/4 边界分子）** 加入队列（4 主态 × S2/S4 = 8 单点）。审计口径为 **10 个完整四态分子（8 冻结 + DMSO + PC）+ 1 个部分分子（FEC）**。

| 家族 | 分子 | 审计状态 | 说明 |
| --- | --- | --- | --- |
| 线性碳酸酯 | DMC, EMC | 四态 × 四设定 | 基线 + 不对称取代 |
| 环状碳酸酯 | EC | 四态 × 四设定 | 环约束基线 |
| 环状碳酸酯（边界） | **PC** | 四态 × S2/S4（Lead 追加） | Top-3/4 边界分子；补 method band |
| 醚（螯合） | DME | 四态 × 四设定 | 双齿螯合 |
| 内酯/酯 | GBL | 四态 × 四设定 | — |
| 砜 | SL | 四态 × 四设定 | — |
| 亚砜 | **DMSO** | 四态 × 四设定（新增） | 补充家族 |
| 腈 | AN | 四态 × 四设定 | 兼作背景介质分子 |
| 磷酸酯（柔性多齿） | TMP | 四态 × 四设定 | 4 donor / 3 可旋转键 |
| 氟化 | **FEC** | M、M⁺、M⁻（新增） | 氟化碳酸酯；Li 态未审计（见 §13） |

**已知覆盖缺口（登记，不隐藏）：** FEC 的 [LiM]⁺/[LiM]²⁺ 未审计（仓库无冻结的 r2SCAN-3c [Li(FEC)]⁺ 几何）；TEGDME 等长柔性聚醚未入审计集；构象采样界限不属于本审计（本审计只覆盖**方法轴**）。

### 1.2 方法矩阵

| 设定 | 泛函 | 基组 | 弥散 | 角色 |
| --- | --- | --- | --- | --- |
| S1 | wB97X-D4 | def2-TZVP | 否 | 生产候选（无弥散对照） |
| S2 | wB97X-D4 | def2-TZVPD | 是 | **生产目标方法** |
| S3 | PBE0-D4 | def2-TZVP | 否 | 独立灵敏度对照 |
| S4 | PBE0-D4 | def2-TZVPD | 是 | 独立灵敏度对照 |
| S5 | r2SCAN-3c | 复合 | — | **只作候选起点 benchmark** |

固定条件：SMD(acetonitrile)、298.15 K、1 mol·L⁻¹；审计单元为单点（SP），几何来自 r2SCAN-3c 冻结几何（同介质、同几何、同状态）。128 SP = 8 分子 × 4 状态 × 4 设定；另加 32 格阳离子弛豫腿（S1–S4 × 8 分子，用于认证稳健翻转）。

### 1.3 「同几何」核验

竖直腿的阳离子单点所用几何必须与中性几何**逐原子一致**；弛豫腿必须确实不同。核验结果（`geometry_identity_check.json`）：

| 分子 | 竖直腿几何 = 中性几何 | 弛豫阳离子 vs 中性 RMSD (Å) |
| --- | --- | --- |
| DMC | 是（最大坐标差 0.0） | 0.074 |
| EMC | 是（0.0） | 0.501 |
| EC | 是（0.0） | 0.184 |
| DME | 是（0.0） | 0.974 |
| GBL | 是（0.0） | 0.056 |
| SL | 是（0.0） | 0.054 |
| DMSO | 是（0.0） | 0.139 |
| AN | 是（0.0） | 0.052 |
| TMP | 是（0.0） | 0.800 |

结论：竖直量确实是「同一几何上的阳离子单点」；弛豫腿确实是「r2SCAN-3c 弛豫阳离子几何上的单点」，两者不是同一个量（见 §8）。

---

## 2. 证据链与复核

- **逐格复核：** 128 冻结格 + 32 弛豫腿，逐格读取 `work/audit/<mol>/<state>_<setting>/<job>.log`，比对 `FINAL SINGLE POINT ENERGY`、`Number of basis functions`、`SCF CONVERGED AFTER`、`ORCA TERMINATED NORMALLY`。结果：**160/160 一致，能量差 0.000 meV，基函数数不一致 0，未正常终止 0**（`verify_ledger.csv`、`verify_summary.json`）。
- **派生表复现：** 从账本重算 `ip_by_setting.csv` 与 `axis_sensitivity.csv` 的 64 个 IP 值，最大绝对差 **4.8×10⁻⁷ eV**（纯四舍五入）。

### 2.1 勘误（docs/59 汇总统计量）

`docs/59_week38_wp1_method_audit.md` 的逐分子数值正确，但两处「中位」不是中位数，而是单个分子的值。**引用时必须用下表右列**：

| 统计量（竖直 IP，8 分子） | docs/59 原文 | 正确值（本审计从账本重算） | 说明 |
| --- | ---: | ---: | --- |
| 泛函效应中位 (eV) | 0.369492 | **0.350660** | 0.369492 是 **DME** 的逐分子值；8 个逐分子值排序后中位 = (0.331827+0.369492)/2 |
| 基组效应中位 (eV) | 0.027111 | **0.024803** | 0.027111 是 **GBL** 的逐分子值；中位 = (0.022495+0.027111)/2 |

引用规则：凡写「中位」必须用 **0.350660** / **0.024803**；**0.369492 / 0.027111 只能写成「DME / GBL 的逐分子泛函/基组效应」**。逐分子表（§4）与 `method_effects.csv` 不受影响。

- **原始日志位置：** 冻结矩阵原始 ORCA 日志在 `work/audit/`（体积大，未复制入交付层）；补充作业原始日志在 `work/wp1_audit_20261126/new_runs/<job>/`，每作业的 `result.json` 与 `log` 均已登记。
- **成本交叉核对：** 本次算得 128 SP 8.885222 CH + 32 弛豫腿 1.950444 CH + EMC Li 几何 opt 0.115436 CH = **10.951102 CH**，与 `outputs/physics_completion_v2/a03_cost_audit` 登记的 WPB1 共享成本 **10.951 CH** 一致（差 0.0001，四舍五入）。

---

## 3. 数值稳定性与 QC 可用率

| 设定 | 格数 | 有效（valid_for_decision） | QC 标记 | 有效比例 | SCF 最大圈数 | 基函数范围 |
| --- | --- | --- | --- | --- | --- | --- |
| S1 | 32 | 16 | 16 | 0.50 | 88 | 111–322 |
| S2 | 32 | 32 | 0 | **1.00** | 79 | 138–412 |
| S3 | 32 | 16 | 16 | 0.50 | 37 | 111–322 |
| S4 | 32 | 32 | 0 | **1.00** | 35 | 138–412 |

- 全部 128 格正常终止、SCF 收敛；**0 个 SCF 失败、0 个异常终止**。
- 32 个无效格全部是 `no_diffuse_on_reduction_state`：LiM_plus / LiM_2plus 在无弥散设定（S1/S3）下不算作决策量。无弥散下带电/含 Li 态 SCF 更慢（S1 最大 88 圈），含弥散反而更稳（S2 最大 79 圈）。
- 生产设定 S2 的四主态各 8/8 有效且全部终止。
- 审计范围是 **SP-only**：不包含频率/热化学；生产腿的 AnFreq 验收由冻结合同（`production_method_freeze_v1.json` 的 AnFreq 条款）单独约束，不能用本审计代替。

---

## 4. 泛函 / 基组 / 弥散效应

逐分子（竖直 IP；泛函效应 = 同基组下 wB97X-D4 与 PBE0-D4 的平均绝对差；基组效应 = 同泛函下 def2-TZVPD 与 def2-TZVP 的平均绝对差）：

| 分子 | 泛函效应 (eV) | 基组效应 (eV) | 竖直 IP 四设定展宽 (eV) | 绝热 IP 四设定展宽 (eV) |
| --- | --- | --- | --- | --- |
| DMC | 0.456 | 0.020 | 0.477 | 0.205 |
| EMC | 0.332 | 0.020 | 0.352 | 0.262 |
| EC | 0.389 | 0.022 | 0.412 | 0.197 |
| DME | 0.369 | 0.028 | 0.397 | 0.369 |
| GBL | 0.255 | 0.027 | 0.282 | 0.269 |
| SL | 0.332 | 0.039 | 0.371 | 0.344 |
| AN | 0.197 | 0.006 | 0.204 | 0.228 |
| TMP | 0.429 | 0.031 | 0.459 | 0.322 |
| **汇总** | **均值 0.345 / 中位 0.351 / 最大 0.456** | **均值 0.024 / 中位 0.025 / 最大 0.039** | 均值 0.369 | 均值 0.274 |

- **泛函效应约是基组效应的 14 倍**：方法不确定性主要由泛函决定；基组三ζ选择本身是次要的，真正决定性的是**是否带弥散**（见 §5）。
- 状态层绝对总能级差（含泛函绝对能偏移）只作原始登记，不作决策量。
- 绝热 IP 的泛函效应均值 0.249 eV、基组效应均值 0.026 eV（`method_effects.csv`），结论同向。

---

## 5. 阴离子 diffuse basis 审计

对代表性的 4 个分子在**中性几何**上做 M⁻ 单点，比较 S1（def2-TZVP，无弥散）与 S2（def2-TZVPD，有弥散），介质同为 SMD 乙腈（`supplement_anion.csv`）。符号约定：**EA = E(M⁻) − E(M)**；负值 = 阴离子低于中性（电子被束缚），正值 = 不稳定。

| 分子 | EA(S1, def2-TZVP) / eV | EA(S2, def2-TZVPD) / eV | 弥散效应 / eV | S1 束缚? | S2 束缚? |
| --- | ---: | ---: | ---: | --- | --- |
| DMC | +0.899 | −0.951 | 1.850 | 否 | 是 |
| EMC | +1.125 | −1.038 | 2.163 | 否 | 是 |
| EC | +0.730 | 未完成（SCF 过慢，登记） | — | 否 | — |
| FEC | +0.526 | **无效（变分塌缩）** | — | 否 | — |

**关键发现（含一条新的 QC 规则）：**

1. **无弥散下所有测试阴离子都不束缚**（EA +0.53 到 +1.12 eV）。有限基组「能收敛」不等于「有束缚态」——这正是冻结规则要求还原态必须带弥散的原因。
2. **有弥散 + SMD 下，DMC/EMC 的阴离子变成束缚态**（EA −0.95 / −1.04 eV），说明溶液环境确实稳定了多余电子；这两格的密度未触发电子数异常（未出现 LOEWDIN 警告）。
3. **有弥散也可能产生伪束缚态。** FEC 的 S2 阴离子单点出现 `LOEWDIN FINDS 63.3874148 ELECTRONS INSTEAD OF 55`，末单点能 **−332.921 Eh**（比中性高约 +109 Eh ≈ +2966 eV），SCF 338 圈，HOMO–LUMO gap 0.009 Eh。这是多余电子跑进弥散连续态的**变分塌缩**，不是分子阴离子；其 EA 数值被**判为无效并剔除**，登记为 `unbound_anion_spurious_state`，绝不用于排序或校准。
4. **QC 规则已版本化纳入（Lead 2026-11-26 批准）：** 写入 `config/qc_state_machine_v1.json`（revision `2026-11-26-r1`，新增 `reduction_state_electron_count_qc`）：reason code `unbound_anion_spurious_state`；判据 = 还原态 Löwdin 电子数 ≠ 名义电子数 ⇒ `invalid_for_decision`，fail-closed；**不追溯改写既有 label**，受影响腿单列。全库补检 **419 条还原态日志**（outputs/week4,5,8,15,16,18,20 + 本次审计）：**418 通过（ORCA 6 无 Löwdin 警告）、1 命中（FEC）、0 无 Löwdin 数据**；逐条清单 `reduction_state_electron_count_check.csv`。
5. **气相 EA 对照：** AN 实验 0.011 eV、DMSO 0.014 eV（近零束缚）；wB97X-D4/def2-TZVPD 气相计算给出 −1.081 / −0.610 eV，均判 unbound。弱束缚阴离子超出当前方法分辨率，与 `unbound_anion` 规则一致。
6. **为什么只看总能量不够：** FEC 这条 **+2966 eV、SCF 338 圈、HOMO–LUMO gap 0.009 Eh、Löwdin 63.39 ≠ 55** —— 若只看总能量，会把这个伪态当成一个「数」并可能被误用进排序/回归；电子数身份 QC 是把它拦下的实测判据（总能量符号在这里反而会误导）。

**结论：** 弥散基组是还原态的必要条件而非充分条件；「阴离子是否束缚」是**方法 + 介质依赖**的结论，不能从有限基组收敛直接外推，也不能从气相直接推广到溶液（历史 `unbound_anion` 只是相应方法与协议下的 QC 结论）。

---

## 6. Continuum 模型敏感性

固定 S2（wB97X-D4/def2-TZVPD）、同一几何，比较气相、SMD(acetonitrile) 与 CPCM(acetonitrile) 三种背景（`supplement_continuum.csv`）：

| 分子 | IP(gas) / eV | IP(SMD) / eV | IP(CPCM) / eV | SMD−gas / eV | CPCM−SMD / eV |
| --- | ---: | ---: | ---: | ---: | ---: |
| DMC | 11.386 | 8.998 | 9.107 | −2.387 | +0.109 |
| DME | 9.825 | 7.343 | 7.544 | −2.482 | +0.201 |
| AN | 12.354 | 9.490 | 9.687 | −2.863 | +0.197 |

- **溶剂存在与否是主导效应：** SMD 相对气相把 IP 降低 **2.4–2.9 eV**，远大于方法效应（泛函 0.34 eV、基组 0.024 eV）。这正是「continuum 是缺失物理」的量级证据。
- **SMD vs CPCM 是次级模型选择：** 两者差 **0.11–0.20 eV**，与基组效应同量级、小于泛函效应；方向一致（CPCM 略高）。
- **口径：** 按 `scientific_definitions.yaml`，SMD 是 P2a（固定溶剂），CPCM 是 P2eps（纯介电），两者是**不同的物理实验，不得混成同一条 solvent ladder**。生产冻结保留 SMD；CPCM 只作敏感性报告，不作为第二生产方法。
- 限制：只覆盖 3 个分子、S2 设定、氧化轴；还原态与 Li 态的 continuum 敏感性未在本审计覆盖。

---

## 7. r2SCAN-3c 候选起点 benchmark

r2SCAN-3c 只作为候选起点，用同一 SMD 几何、同一状态的 M/M⁺ 单点与生产方法比较（`supplement_r2scan3c.csv`）：

| 分子 | IP(r2SCAN-3c, SMD) / eV | IP(wB97X-D4/def2-TZVPD, SMD) / eV | 差 / eV |
| --- | ---: | ---: | ---: |
| DMC | 8.196 | 8.998 | −0.803 |
| EMC | 8.035 | 8.772 | −0.737 |
| EC | 8.086 | 8.801 | −0.715 |
| DME | 6.538 | 7.343 | −0.805 |
| GBL | 7.650 | 8.085 | −0.435 |
| SL | 7.408 | 8.079 | −0.671 |
| AN | 9.197 | 9.490 | −0.293 |
| TMP | 7.965 | 8.885 | −0.920 |
| DMSO | 6.407 | 6.757 | −0.350 |
| **统计** | | | **MAE 0.637 eV，最大 0.920 eV，全部为负** |

- 排序相关：**Spearman ρ = 0.950（n=9）**——粗排序基本保持，但 TMP 从第 3 位掉到第 5 位、GBL/SL 互换。
- **结论：** r2SCAN-3c 对 IP 有约 −0.64 eV 的系统性低估，且其 def2-mTZVPP 复合基组不带弥散，不能作为目标标签方法；它保留在**几何优化 / 廉价筛选 / 历史参照**层。只有在气相锚点与排序 benchmark 都通过后，才能升级为生产候选——**当前不写成既定真值**。

---

## 8. Vertical vs adiabatic 定义核查

**定义（与 `config/scientific_definitions.yaml` 的 P1v/P1a 对齐）：**

- **竖直（P1v 式）：** `IP_v = E(M⁺; G_neutral) − E(M; G_neutral)`，中性/阳离子共用同一几何 G_neutral，只做单点。审计中已逐原子核验「阳离子腿几何 = 中性几何」（§1.3）。
- **绝热（P1a 式）：** `IP_a = E(M⁺; G_cation,relaxed) − E(M; G_neutral)`，阳离子在其自身弛豫几何上取能。审计的弛豫腿用**冻结的 r2SCAN-3c 弛豫阳离子几何**（`outputs/phase2_p1a/geometry_relaxation/`），不是在各方法下重新弛豫。
- **两者都不是自由能**：审计只到电子能层，不含 qRRHO 热校正；生产目标 `Gox_ensemble` 的热化学由生产合同单独处理。

**核对结果：**

| 量 | 结果 |
| --- | --- |
| 竖直腿几何一致性 | 9/9 分子逐原子一致（最大坐标差 0.0） |
| 弛豫腿几何确实不同 | RMSD 0.052–0.974 Å（柔性分子 EMC/DME/TMP 最大） |
| 弛豫位移（S2：IP_a − IP_v） | DMC −0.740、EMC −1.357、EC −0.424、DME −0.610、GBL −0.330、SL −0.146、AN −0.244、TMP −0.855 eV |
| 弛豫位移均值（8 分子 × 4 设定） | DMC −0.604、EMC −1.313、EC −0.317、DME −0.596、GBL −0.323、SL −0.132、AN −0.256、TMP −0.786 eV |
| 几何来源效应（DMC，S2） | IP_a(r2SCAN-3c 冻结阳离子几何) = 8.258 eV；IP_a(wB97X-D4/def2-TZVP 重新弛豫阳离子) = 8.237 eV；**几何来源效应 = −0.022 eV**（远小于泛函效应 0.456 eV） |
| 弛豫是否改变排序 | 竖直排序 AN>DMC>TMP>EC>EMC>GBL>SL>DME；绝热排序 AN>EC>DMC>TMP>SL>GBL>EMC>DME（S2）——EC 上移、EMC 下移 |

**结论：** 「vertical」与「adiabatic」是两个不同物理量，不可混称；冻结文档中「DEC|M 的 adiabatic 声明不成立」的修正方向与此一致（见 WPB0-C）。本审计的绝热腿是「r2SCAN-3c 冻结几何上的方法敏感性」，不是「各方法自洽弛豫的 P1a 热力学」——这条限制在 §13 明列。

---

## 9. 排序敏感性

**跨设定秩相关（8 分子，竖直 IP）：**

| 对比 | Spearman ρ | Kendall τ_b | 最大绝对差 (eV) |
| --- | --- | --- | --- |
| S1 vs S2（同泛函，换基组/弥散） | 1.000 | 1.000 | 0.040 |
| S3 vs S4（同泛函，换基组/弥散） | 1.000 | 1.000 | 0.037 |
| S1 vs S3（同基组，换泛函） | 0.976 | 0.929 | 0.456 |
| S2 vs S4（同基组，换泛函） | 0.976 | 0.929 | 0.457 |
| 绝热 IP 的全部 6 组对比 | 1.000 | 1.000 | ≤0.369 |

- **Top-2（AN、DMC）与 Top-3（AN、DMC、TMP）在 S1–S4 四个设定下完全相同**（Jaccard = 1.0）。
- 28 对中：竖直 **27/28**、绝热 **28/28** 在四设定下符号一致；唯一翻转对 **EMC|EC**，其 min|Δ| = **0.0271 eV**，远小于泛函效应 0.332–0.389 eV → 判为 **unresolved（方法不可分辨）**，不作决策结论。
- 已有 `robust_inversion_certification.json` 认证的 2 个稳健翻转（EMC|GBL、EMC|SL）在竖直/绝热腿符号相反且两腿均 resolved；本审计复核确认该认证的输入数字与账本一致。
- **这条排序敏感性只作证据登记，不作为方法选择依据**（见 §12 的禁止项）。

### 9.1 PC 边界分子方法带（Lead 追加 2026-11-26）

WPB4 的 Top-3/4 边界在 Li 轴上是 EC vs PC（间距约 0.194–0.199 eV，gox_li_ens），PC 不在原 8 分子审计内。按 Lead 追加补 PC 的 4 主态 × S2/S4 = 8 单点（授权文件 `pc_method_band/authorization.json`，估计 0.544 CH；实测见 §11）。几何：PC 无 r2SCAN-3c 审计几何，按「不重算几何」使用现有生产几何（`work/wp2prod/PC/`），并保持审计协议（M⁺ 在中性几何上取竖直、两个 Li 态共用 [LiM]⁺ frame）。

| 量 | S2（wB97X-D4） | S4（PBE0-D4） | S4−S2 |
| --- | ---: | ---: | ---: |
| 自由 IP（eV） | 8.929771 | 8.540014 | −0.389757 |
| Li 轴 gox_li（eV） | 9.406197 | 9.018569 | −0.387628 |
| d_coord = gox_li − 自由 IP（eV） | 0.476425 | 0.478554 | **+0.002129** |

与 EC 对照：EC 的 d_coord 功能轴带 = **+0.008884 eV**（c1_method_band 口径）。**Lead 2026-11-26 裁决：pair/Top-k 排序用「差分带」（d_coord），绝对带只用于绝对量声明。** 理由：排序比较的是两候选的差，共同的方法位移在差里抵消。

- **method 轴：已闭合（差分带 0.002129 eV）。** max(|EC|, |PC|) = **0.008884 eV ≪ 0.194 eV** ⇒ method 轴不再阻塞 EC|PC。绝对带 −0.387628/−0.380958 eV 只适用于「某值与外部锚点/阈值比较」这类绝对声明，不用于排序。
- **但 boundary 仍不能写 DECIDABLE：** PC 的**几何轴尚未进审计队列**（本批只做了 S2/S4 方法轴）。按已登记 `c1_geometry_sensitivity` 口径（当前 **8 个有生产 Li 标签的分子**，PC 不在内），几何来源项 = audit S2 d_coord（r2SCAN-3c 几何）− production d_coord（生产几何）；8 分子的几何带中位 **0.175 eV**、最大 **0.531 eV**。0.194 eV 边界落在该带内，PC 的几何项未估 ⇒ **状态：method 轴已闭合（差分带 0.002129 eV）、geometry 轴未估 ⇒ 仍 UNRESOLVED（原因已变：从 method 变为 geometry）**。
- **几何轴补测成本清单（REQUEST ONLY，两档均 ESTIMATE；批前不提交任何作业）：**

既有 9 分子几何审计口径（`c1_geometry_sensitivity`）：**态 = M / M⁺ / [LiM]⁺ / [LiM]²⁺ 四态；方法 = S2 单点；频率 = 不需要（几何轴只到电子能层）；重优化 = 审计几何已存在时不重优**。PC 的特殊点：M/M⁺ 的 r2SCAN-3c 几何已有（week4），但 **[Li(PC)]⁺ 的 r2SCAN-3c 几何不存在**，所以「不重优化」只对 M/M⁺ 成立；Li 态必须新增 Opt。

| 档 | 腿（逐条） | 是否重优化 | 是否频率 | ESTIMATE（core-hours） |
|---|---|---|---|---|
| **最小版** | 1 × r2SCAN-3c Opt（[Li(PC)]⁺，单 motif，GFN2 起点）+ 4 × S2 SP（M@PC_G2、M⁺@PC_G2、LiM⁺@[LiM]⁺ frame、LiM²⁺@同一 frame） | M/M⁺ **不重优**（week4 已有）；**[Li(PC)]⁺ 必须新增 1 个 Opt** | **不需要**（几何轴口径是 SP-only） | **0.4–0.8**（1 Opt 0.05–0.15 + 4 SP×0.068≈0.27，含 SCF/重试余量） |
| **对照版** | 最小版 + 第 2 个 [Li(PC)]⁺ motif（单齿/双齿中的另一支）= +1 Opt + 2 × S2 SP（LiM⁺、LiM²⁺@新 frame） | 是：**2 个 Opt**（两个 motif） | **不需要**；若要对新 motif 做极小点确认，可加 Opt+Freq（+0.1–0.2 CH，**可选**，不计入上档） | **0.7–1.2**（2 Opt 0.10–0.30 + 6 SP≈0.41） |
| （可选）S4 稳定性 | 两档之外再加 4 × S4 SP（同一组 4 态），只作「几何效应是否随泛函稳定」的附加检查 | 否 | 不需要 | +0.28（不在几何轴主口径内） |

- 判据（跑前冻结）：几何轴只在 `0.194 eV > max(EC 几何带, PC 几何带)` 时写 DECIDABLE；否则 UNRESOLVED。最小版只给单 motif 的几何项；对照版给 motif 依赖范围。
- 若坚持「零 Opt」：只能用生产 [Li(PC)]⁺ 几何，此时几何效应不可估（与生产几何同层），**不能**拿它冒充 r2SCAN-3c 几何轴；这种情况下 PC 边界保持 UNRESOLVED，不产生成本项。

---

## 10. 外部锚点与外部可比性

### 10.1 气相 IP/EA 锚点（8 实验 IP + 2 实验 EA）

| 物种 | 属性 | 实验值 (eV) | 来源 DOI | 原始标度 | 判据 | gas tier |
| --- | --- | --- | --- | --- | --- | --- |
| DMC | IP | 11.0 | 10.18434/T4D303 | exp | gas-phase ion energetics | G1_exp_transcribed |
| EC | IP | 10.4 | 10.18434/T4D303 | exp | 同上 | G1_exp_transcribed |
| DME | IP | 9.3 | 10.18434/T4D303 | exp | 同上 | G1_exp_transcribed |
| GBL | IP | 10.26 | 10.18434/T4D303 | exp | 同上 | G1_exp_transcribed |
| SL | IP | 9.8 | 10.18434/T4D303 | exp | 同上 | G1_exp_transcribed |
| AN | IP | 12.201 | 10.18434/T4D303 | exp | 同上 | G1_exp_transcribed |
| DMSO | IP | 9.1 | 10.18434/T4D303 | exp | 同上 | G1_exp_transcribed |
| TMP | IP | 10.0 | 10.18434/T4D303 | exp | 同上 | G1_exp_transcribed |
| AN | EA | 0.011 | 10.18434/T4D303 | exp | 同上 | G1_exp_transcribed |
| DMSO | EA | 0.014 | 10.18434/T4D303 | exp | 同上 | G1_exp_transcribed |

注：DME 另有 9.9 eV 的**计算**参考值（DOI 10.1038/s41467-019-11317-3，`G2_calc_reference`），不计入实验锚点数；所有 NIST WebBook 值均为**转录值**，`transcription_only_not_reverified_against_primary`（原始 87 行锚点表口径）。气相锚点的 `tier_3` 标签是对「溶液排序」而言的跨 tier 不可比，不表示气相 IP 本身不可用。

**与计算的可比性（气相 S2 = wB97X-D4/def2-TZVPD；PBE0-D4 气相未算，见限制）：**

| 物种 | 实验 IP / eV | 计算 wB97X-D4/def2-TZVPD/S2 / eV | 差 / eV |
| --- | ---: | ---: | ---: |
| EC | 10.400 | 11.694 | +1.294 |
| DMC | 11.000 | 11.386 | +0.386 |
| DME | 9.300 | 9.825 | +0.525 |
| GBL | 10.260 | 10.381 | +0.121 |
| SL | 9.800 | 10.402 | +0.602 |
| AN | 12.201 | 12.354 | +0.153 |
| DMSO | 9.100 | 9.094 | −0.006 |
| TMP | 10.000 | 10.868 | +0.868 |
| **统计** | | | **MAE 0.494 eV，bias +0.493 eV，RMSE 0.637 eV（n=8）** |

- 计算值系统性偏高约 **+0.49 eV**；EC 是最大离群（+1.29 eV）。锚点为 NIST WebBook 转录/取整值（DMC 11、TMP 10、DMSO 9.1），不确定性未登记，不能当高精度校准。
- **气相 EA：** AN 的实验 EA 0.011 eV、DMSO 0.014 eV（近零束缚），而 wB97X-D4/def2-TZVPD 气相计算给出 **−1.081 / −0.610 eV（均判为 unbound）**。弱束缚阴离子超出当前方法分辨率；这与 `unbound_anion` 规则一致，不强行给伪精确 adiabatic EA。
- **PBE0-D4 的气相 IP 对照未计算**（预算限制），只保留其 SMD 排序与成本作为灵敏度对照；如实登记为限制（§13）。
- 结论：外部可比性只支持「方法量级合理、排序趋势可比」，**不构成定量校准**；这与发展中的 P1v/P1a 层和 tier-1=0 的溶液限制一致。

### 10.2 溶液锚点分级

| tier | 条数 | 用途 | 关键限制 |
| --- | --- | --- | --- |
| tier 1（条件匹配、可定量） | **0** | 无 | 仓库内不存在条件匹配的绝对标定系列 |
| tier 2（单系列趋势） | 14 | 仅同系列相对排序 | Ue1994 via Okoshi2015；0.65 M Et₄NBF₄；298.15 K；5 mV/s；j_onset=1 mA/cm²；Li/Li⁺（原 SCE +3.28 V）；±0.10 V；原文未取得 |
| tier 3（不可用） | 73 | 不用于当前目标验证 | 气相 39 + 溶液估计 31 + DOE 二次来源 3；条件/判据不可统一 |

**同系列趋势核对：** tier-2 的 14 个物种中有 7 个被模型覆盖（EMC、PC、MA、SL、EC、DOL、DMSO）；用 P1 气相竖直 IP 与溶液值做秩相关，**Spearman ρ = 0.536（n=7）**——只有中等正相关，且为单一同系列、单一判据、原始正文未取得，**不构成定量外部验证**。

**validation_limitation（登记终态）：**

> `tier_1_condition_matched = 0`。本研究的溶液排序是 **computational target**，不声称已被定量外部验证。同系列比较只作相对趋势；气相 IP/EA 锚点为 NIST WebBook 转录值且与溶液量不同 tier。未来若取得合格新证据，创建新版本审计，不覆盖本结论。

---

## 11. 成本（allocated cores × wall-hours）

| 项目 | 作业数 | 核数/作业 | core-hours |
| --- | --- | --- | --- |
| 冻结矩阵 128 SP | 128 | 4 | 8.885222 |
| 弛豫腿 32 SP | 32 | 4 | 1.950444 |
| EMC Li 几何 r2SCAN-3c Opt | 1 | 4 | 0.115436 |
| **冻结审计合计** | 161 | — | **10.951102** |
| A03 登记 WPB1 共享成本（交叉核对） | — | — | 10.951 |
| 补充审计（本机） | 88 | 4 | 9.971793 |
| PC 方法带 add-on（Lead 追加） | 8 | 4 | 1.390450 |
| **补充合计** | 96 | 4 | **11.362243** |
| **失败/救援/重试（冻结矩阵）** | 0 / 0 / 0 | — | 0 |
| **未完成/未执行（补充）** | 见下 | — | 单列，不摊入单价 |

- 记账口径是 **allocated cores × wall-hours**，不用作业数冒充成本；wall 取实测墙钟。
- 冻结矩阵 128 SP 的失败/重试为 0（`work/audit` 下 9 个 `.err` 均为 0 字节，无异常终止）。
- 补充作业为本机 4 核小规模计算（非超算提交）：登记 **117** 个，完成 **88** 个、**9.971793 CH**；正常终止失败 0。**未完成/未执行 29 个单列**：17 个 PBE0 气相单点（预算裁剪）、11 个阴离子单点（预算裁剪）、1 个 EC 阴离子 S2（SCF 过慢中止）；这些不摊入成功单价，也不伪装成已完成。
- PC 方法带 add-on（Lead 追加）：8 SP 全部完成、实测 **1.390450 CH**（高于授权文件里 0.544 CH 的估计，按实测记账），无失败。
- 生产主计算（Opt/Freq）成本远大于 SP 审计：A03 登记的 main12 四态成功腿合计 453.75 CH，本审计的冻结 10.95 CH 仅占约 2.4%。

---

## 12. 生产协议冻结决定

### 12.1 决定

**唯一生产方法（目标标签）：** wB97X-D4 / def2-TZVPD / SMD(acetonitrile) / 298.15 K / 1 mol·L⁻¹；M、M+、[LiM]⁺、[LiM]²⁺ 四主态统一基组规则；几何与频率 VeryTightOpt + AnFreq。PBE0-D4/def2-TZVPD 只作独立灵敏度对照，不是第二生产方法。S1（def2-TZVP）只作历史 pilot/诊断，不得与 def2-TZVPD 带电腿相减。

### 12.2 五维选择依据（逐条对应审计数字）

| 维度 | 证据 | 结论 |
| --- | --- | --- |
| **数值稳定性** | 128/128 正常终止、SCF 收敛；含弥散设定 SCF 最大圈数不高于无弥散（79 vs 88） | wB97X-D4/def2-TZVPD 稳定 |
| **QC 可用率** | S2/S4 = 100%（32/32）；S1/S3 = 50%（Li 态因缺弥散无效） | 四主态必须统一带弥散 |
| **外部可比** | 8 实验气相 IP + 2 实验 EA 锚点；wB97X-D4 气相 IP MAE 0.494 eV（bias +0.49）；PBE0 气相对照未算（限制）；range-separated hybrid 是预注册的生产族 | 外部可比性支持量级合理与趋势可比，**不构成定量校准** |
| **排序敏感性** | Top-2/Top-3 四设定完全一致；28 对中 27/28 符号一致；唯一翻转对低于泛函分辨率 | 方法选择不改变决策级排序 |
| **成本** | S2 3.44 CH vs S4 1.97 CH（32 SP）；相对生产 Opt/Freq（453.75 CH）约 0.8% | 成本不构成换方法的理由 |

### 12.3 为什么不是别的选择

- **不选 PBE0-D4：** 它是全局 25% HF 杂化，不是预注册的 range-separated 族；虽然更便宜（约 40% SP 成本），但**气相 IP 对照未完成**（18 个 PBE0 气相单点中 17 个因预算未跑），无法在外部锚点上做同口径比较。它保留为 SMD 排序与成本的独立灵敏度对照，使方法不确定性可实测。wB97X-D4 自身对 8 个气相锚点的 MAE 为 0.494 eV（bias +0.49），量级合理但不足以称定量校准。
- **不选 r2SCAN-3c 作为目标标签方法：** 它是候选起点——廉价、几何优化与 P1/P2 筛选层可用；但本次 benchmark 显示它与生产方法的 IP 偏差 **MAE 0.637 eV（全部为负，最大 0.920 eV）**、排序相关 **ρ=0.950**。在通过气相锚点 + 排序 benchmark 之前，**不得写成既定真值**。
- **不选无弥散基组：** 无弥散下 Li 态 QC 只 50%、阴离子 EA 无物理意义（§5）。
- **不把 CPCM 当第二生产方法：** SMD 与 CPCM 是两种不同的物理实验（P2a vs P2eps），报告分开；continuum 敏感性见 §6。

### 12.4 禁止的选择依据（明令）

以下任何一项都**没有**参与选择：翻转数量更多、Top-k 更好看、与目标名单更一致、保留某个偏好的 pair 符号。本审计的排序敏感性结果（§9）只作证据登记，不反馈到方法选择。

### 12.5 变更控制与复审触发

- 生产方法、基组、溶剂、温度、几何/频率协议的改变必须**全局、整 cohort** 修订，禁止按腿择优（`production_method_freeze_v1.json` 的 `protocol_amendment` 条款）。
- 复审触发：新的合格外部锚点、AnFreq/热化学协议变更、或方法 benchmark 显示某一维度不达标。复审必须在新数据产生**之前**登记阈值，不按结果反推。
- 本审计**未**改动 `production_method_freeze_v1.json` 与 `physics_completion_v1.yaml`；只新增证据登记 `outputs/physics_completion/method_audit/wp1_audit_2026/audit_registry.json`。

---

## 13. 限制（必须随结论一起报告）

1. **口径限制：** 128 SP 冻结矩阵是 8 分子；DMSO 为新增完整四态，PC 为 Lead 追加的 4 态 × S2/S4（8 SP，生产几何；无 r2SCAN-3c Li 几何，**geometry 轴未估 ⇒ PC 边界仍 unresolved**），FEC 只覆盖氧化轴 + 阴离子（Li 态缺口）。阴离子弥散审计中只有 **DMC、EMC** 有完整且有效的 S1/S2 对照；EC 缺 S2（SCF 过慢中止），FEC 的 S2 为变分塌缩（判无效）；continuum 敏感性只覆盖 **3 个分子**（DMC、DME、AN）。不能把 10+1 分子或这些子集的结论写成 12 分子或 60+ 分子生产集已验证。
2. **层限制：** 审计只到电子能层（SP），不含频率、热化学、熵；不能替代生产腿的 AnFreq/qRRHO 验收。
3. **绝热腿限制：** 绝热腿是 r2SCAN-3c 冻结几何上的方法敏感性，不是各方法自洽弛豫的 P1a 热力学；几何来源效应用 DMC 单点核查（§8），不代表所有分子。
4. **连续介质限制：** continuum 敏感性只做 S2 设定、3 个分子的 gas/SMD/CPCM 对照；还原态/Li 态的 continuum 未覆盖；不构成全部分子/状态的 continuum 不确定性估计。
5. **锚点限制：** tier 1 = 0；气相锚点为 NIST WebBook 转录值、未回原文；**PBE0-D4 气相 IP 对照未完成**（18 个 PBE0 气相单点中 17 个因预算未跑；即表格中的 PBE0 列留空）；溶液只作同系列趋势（ρ=0.536, n=7）；不声称实验验证排序。
6. **采样限制：** 构象采样、Li motif 枚举不在本审计范围；方法轴通过不等于采样收敛。
7. **统计限制：** 泛函差异是方法敏感性，不自动构成校准概率误差；不得把 spread 直接当 95% 置信区间。
8. **QC 规则版本化：** `reduction_state_electron_count_qc` 为 2026-11-26 新增（`config/qc_state_machine_v1.json` revision `2026-11-26-r1`），**不追溯改写既有 label**；已补检 419 条还原态日志（418 通过、1 命中 FEC、0 无 Löwdin 数据）。旧日志若将来重判，以新规则重跑而不是改历史；PC 的 geometry 轴补测与 LOEWDIN 重扫都需 Lead 先批再算。

---

## 附录：证据文件清单

| 文件 | 内容 |
| --- | --- |
| `outputs/physics_completion/method_audit/wp1_audit_2026/audit_registry.json` | 机器可读审计登记（冻结协议、cohort、设定、复核、指标、QC、锚点、成本、限制） |
| `.../verify_ledger.csv`、`verify_summary.json` | 160/160 账本-日志逐格复核 |
| `.../ip_by_setting.csv`、`method_effects.csv` | 竖直/绝热 IP 与泛函/基组效应 |
| `.../pair_gap_recompute.csv` | 28 对 gap 与符号一致性 |
| `.../li_axis.csv` | Li 轴 Gox 按设定 |
| `.../qc_availability.csv`、`qc_summary.json` | QC 可用率 |
| `.../geometry_identity_check.json` | 同几何核验 |
| `.../anchor_gas_registry.csv`、`anchor_gas_comparison.csv`、`anchor_gas_ea_comparison.csv`、`anchor_solution_tier.csv`、`anchor_summary.json` | 外部锚点登记与可比性 |
| `.../supplement_dmso.csv`、`supplement_fec.csv`、`supplement_anion.csv`、`supplement_continuum.csv`、`supplement_r2scan3c.csv`、`supplement_metrics.json` | 补充审计 |
| `.../pc_method_band/pc_method_band.csv`、`pc_method_band.json`、`authorization.json`、`manifest.csv` | PC 边界方法带（Lead 追加）与授权文件 |
| `.../reduction_state_electron_count_check.csv`、`reduction_state_electron_count_summary.json` | 419 条还原态 Löwdin 电子数补检清单（418 通过 / 1 命中 / 0 无数据） |
| `config/qc_state_machine_v1.json` | revision `2026-11-26-r1`：`reduction_state_electron_count_qc`（fail-closed、不追溯） |
| `.../cost_ledger.csv` | 成本（cores × wall-hours） |
| `.../new_runs/manifest*.csv/json`、`new_runs/results.csv` | 补充作业 manifest 与结果 |
| `.../SHA256SUMS.txt` | 交付层文件哈希 |
