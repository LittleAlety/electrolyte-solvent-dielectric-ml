# T24 WPB1 方法审计输出审查（只读）

**审查对象：** `outputs/physics_completion/method_audit/wp1_audit_2026/`（35 个文件，含 `new_runs/`、`pc_method_band/`）
**参考：** `docs/67_wp1_method_audit_and_production_freeze_v2.md`、`config/production_method_freeze_v1.json`、`config/qc_state_machine_v1.json`
**方式：** 只读；逐文件重读 + 账本重算 + 原始日志抽查 + SHA256 复核。**未修改任何被审文件。**

## 0. 结论

核心证据链可复核：**160/160 格与原始 ORCA 日志一致（能量差 0.0、0 未终止、0 空 SCF 圈）**；方法设置、比较条件、QC 可用率、成本、锚点、失败登记互相自洽；**未发现任何 `accuracy validation` / 定量校准声明**（registry `validation_limitation` 与 docs/67 均写「不构成定量校准」）。

但有 **1 个 HIGH 级一致性缺陷 + 2 个 MEDIUM 级口径/归因问题 + 4 个 LOW 级标签/覆盖缺口**，需在下游引用前处理。**F1 未修复前，`pc_method_band.json/csv` 的 `DECIDABLE` 会误导消费者。**

## 1. Findings

| ID | 级别 | 发现 | 证据 | 建议 |
|---|---|---|---|---|
| **F1** | **HIGH** | `pc_method_band.csv/json` 仍写 `boundary_verdict=DECIDABLE`，与 Lead 2026-11-26 裁决、`audit_registry.pc_boundary_status.status`（method 闭合、geometry 未估 ⇒ 仍 UNRESOLVED）、docs/67 §9.1 矛盾；该文件已被 `SHA256SUMS.txt` 钉住，且 **registry 内部也自相矛盾**：`pc_boundary_status.status=UNRESOLVED` 而 `pc_method_band.boundary_verdict=DECIDABLE` | `pc_method_band/pc_method_band.json` 的 `boundary_verdict`/`boundary_reason`；`audit_registry.json` 的 `pc_method_band` 字段 vs `pc_boundary_status.status` | 改 `boundary_verdict="UNRESOLVED_METHOD_CLOSED_GEOMETRY_UNESTIMATED"`、重写 reason；**重算 SHA256SUMS**；重跑 `assemble_evidence.py` 同步 registry（否则 registry 仍带 DECIDABLE 字段） |
| **F2** | **MEDIUM** | 气相锚点比较未声明 vertical/adiabatic 定义：计算值是 **vertical**（M⁺ 在中性几何；DMC_G2_cation 坐标与中性逐原子一致），锚点表无定义/不确定性列；MAE **0.494 eV**、bias **+0.49** 可能含 vertical−adiabatic 位移。**不能把 0.494 当 accuracy** | `anchor_gas_comparison.csv` 无定义列；`geometry_identity_check.json`；`docs/67` §10.1 | 加 `definition`/`anchor_definition`/`anchor_uncertainty` 列；或补算 adiabatic 同口径；措辞写明「comparability check, not accuracy」 |
| **F3** | **MEDIUM** | r2SCAN-3c benchmark 是 **package 级**（r2SCAN-3c + def2-mTZVPP，无弥散）vs wB97X-D4/def2-TZVPD（有弥散）；−0.637 eV 不能只归因于 functional，含基组/弥散混杂 | `supplement_r2scan3c.csv`；registry `settings.S5`；docs/67 §7「对 IP 有约 −0.64 eV 低估」 | 改称「package/method 级偏差」；不得作为 functional accuracy 证据 |
| **F4** | **MEDIUM** | 两份 CSV 的 EA 符号约定相反：`supplement_anion.csv` 用 `E(M⁻)−E(M)`（负=束缚）；`anchor_gas_ea_comparison.csv` 用 `E(M)−E(M⁻)`（负=不束缚）。docs/67 §5 有文字警告，但 CSV 头无 `sign_convention` 字段 | 两 CSV 表头与数值（DMC +0.899 vs AN −1.081） | 两表各加 `sign_convention` 列或统一符号 |
| **F5** | LOW | `supplement_anion.csv` 的 `missing_or_failed` 混合了 11 个预算未跑、1 个 EC S2 中止、1 个 FEC S2 变分塌缩（已单列 spurious）；未跑与中止不可区分 | `supplement_anion.csv` 20 行；registry `supplement_execution` | 拆为 `not_run` / `aborted` / `spurious_state_invalid` / `computed` |
| **F6** | LOW | `geometry_identity_check.json` 覆盖 9 分子（8+DMSO），不含 PC；registry `audit_cohort.full_4state` 含 PC。PC 的竖直 frame 是构造保证（M⁺@PC__M.xyz），但未登记 | `geometry_identity_check.json` 9 行；registry `audit_cohort` | 补 PC 一行或 registry 注明「PC 不在 9 分子几何检查内，竖直 frame 由 manifest 构造保证」 |
| **F7** | LOW | `supplement_metrics.cost_supplement.n_failed=0`，但 29 个作业未完成（17 PBE0 气相 + 12 阴离子；EC S2 中止）。registry 有说明，metrics JSON 单独看会误导 | `supplement_metrics.json`；`cost_ledger.csv` | 加 `n_not_completed` / `n_aborted` 字段 |
| **F8** | LOW | FEC 的 r2SCAN-3c Opt 起点是 **week15 CPCM20** 几何（非审计气相协议），单构象；docs/67 §1.1/§13 未突出此起点差异 | `new_runs/manifest.csv` 的 `OPT_FEC_*` note | registry/docs 补一句「FEC 几何起点=CPCM20；单构象；不与 8 分子气相几何同源」 |

## 2. 逐项核对（任务要求）

| 审查项 | 结论 |
|---|---|
| 方法设置 | S1/S2=wB97X-D4（TZVP/TZVPD）；S3/S4=PBE0-D4（TZVP/TZVPD）；S5=r2SCAN-3c 仅 benchmark；与冻结配置一致 |
| 比较条件 | S1–S4 同介质（SMD）、同几何（每态冻结）、同状态；竖直/绝热定义已在 docs/67 §8 与 geometry_identity 核验。**跨方法轴公平**；**气相锚点与 r2SCAN 存在 F2/F3 定义/归因问题** |
| 数据来源 | 160/160 逐格回原始 ORCA 日志；`axis_sensitivity` 复算最大差 4.8e-7 eV；几何来源逐分子登记；锚点 DOI/转录状态登记 |
| 计算对象 | 4 主态 × 4 设定；电荷/多重度：M(0,1)、M⁺(1,2)、[LiM]⁺(1,1)、[LiM]²⁺(2,2)；[LiM]²⁺=M⁺+Li⁺ 的 doublet 自洽。**未做自旋态扫描**（登记为限制） |
| 计算状态 | 128/128 computed；160/160 terminated；0 空 SCF 圈；无 `SCF NOT CONVERGED`；32 格 no_diffuse 被标 invalid_for_decision |
| 输入结构 | 9/9 竖直 frame 逐原子=中性；弛豫阳离子 RMSD 0.05–0.97 Å；PC 用生产几何（F6）；FEC 起点 CPCM20（F8） |
| 输出完整性 | 35 文件；SHA256SUMS 34 条全匹配；registry 33 文件清单；**F1 的 stale verdict 被哈希钉住** |
| 方法差异 | functional 0.345 / basis 0.024 eV（8 分子）；排序 Spearman 0.976（1 反转 EMC\|EC）；r2SCAN package −0.637 eV；PC d_coord 带 0.002129 eV |
| 失败样本 | EC 阴离子 S2 中止、FEC M⁻ S2 变分塌缩、29 未完成——均在 registry/cost 登记；`n_failed=0` 标签问题见 F7 |
| 审计判据 | 五维选择 + 禁止按翻转/Top-k/目标名单；`selection_prohibition` 在 registry；未发现 accuracy validation 声明 |
| 不公平比较 | F2（vertical vs 锚点定义）、F3（package vs functional）、F1（PC 几何轴与 EC 不同层却写 DECIDABLE）、F8（FEC 起点几何不同源）；其余 S1–S4 受控 |

## 3. 关于 Method sensitivity ≠ Method accuracy

- 目录内**没有** `accuracy validation` / `定量验证` 声明；`validation_limitation`（tier1=0）与 docs/67「不构成定量校准」表述正确。
- 但 **F2/F3 是「把 sensitivity/comparability 读成 accuracy」的两个入口**：气相 MAE 0.494 是 vertical 计算 vs 未标定义的锚点，r2SCAN −0.637 是 package 差；两者都只能写「量级/趋势可比」，不能写「方法准确」。
- 建议在 registry `anchors.gas_comparison` 与 `supplement_r2scan3c` 各加 `claim_scope: comparability_only` 字段。

## 4. 处置建议（按优先级）

1. **F1**（必须，先于任何下游引用）：重生成 `pc_method_band.csv/json` 为 UNRESOLVED，更新 SHA256SUMS 与 registry。
2. **F2/F3**（高优先）：加定义/归因字段，收敛措辞。
3. F4/F5/F7（低）：CSV 字段与状态拆分。
4. F6/F8（低）：补登记。
5. 本轮只读审查，**未改任何文件**；上述修复需 Lead 授权后执行（不追溯改写既有 label）。
