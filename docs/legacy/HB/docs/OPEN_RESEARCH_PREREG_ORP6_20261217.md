# OPEN RESEARCH 预注册：OR-P6 — 配位位移三项分解的量级比

- 日期：2026-12-17（**在计算完整三项比值表之前冻结判据**）
- 分支：`codex/wpb5-d6-d8-20261212`
- 来源：`NOVELTY_MAP.md`（`OR-P6` 候选命题）、`OPEN_RESEARCH_PLAN.md` §6.4
- 性质：**对已有冻结数据的预注册再分析**。`G = E_el + thermal` 的精确恒等式与
  `D_ens` 的个别值（TMP/DME 等）已在 A1-3 修复报告中出现，故本检验**并非盲法**；
  但在看到完整 12 行三项比值表之前冻结下列判据，且不改写。

## 1. 命题

配位位移 `D_coord` 可分解为**电子项、热化学项、系综项**三部分，且三项**量级相当**
（因此不能只报告电子项）。

## 2. 记号约定（与仓库现有定义一致，不得混用符号）

仓库已有定义（`wpb7_20261216/coordination_decomposition.csv`）：

- 单构象 rung：`D_coord_single = D_electronic + D_thermal`
- 系综修正：`D_ens = D_coord_single - D_coord_ensemble`
  （正号表示系综使 `D_coord` **降低**）
- 于是系综 rung 的加法分解为：

  `D_coord_ensemble = D_electronic + D_thermal + C_ens`，其中 `C_ens ≡ -D_ens = D_coord_ensemble - D_coord_single`

> 命题里写的“+ D_ens”只有在 `D_ens` 取“系综 − 单构象”约定时成立。本仓库存的是
> “单构象 − 系综”，所以三项加法分解的第三项是 `C_ens = -D_ens`。报告同时列出两者，
> 避免符号误读。

## 3. 样本

- 主集 12（`cohort=main`）：12 个分子同时有 `D_elec`、`D_thermal`、`D_ens` 与
  `D_coord_ensemble`，是唯一能做三项量级比的集合。
- 扩展 11：**无系综标签**，`D_ens=0` 是构造上的 0，不是“测得为 0”。
  扩展 11 只报两项（`D_elec + D_thermal`），**不进入**三项量级判定。

## 4. 判据（先写死）

| 判据 | 要求 | 说明 |
|---|---|---|
| **OR-P6-a（闭合）** | 主集 12 全部满足 `|D_coord_ensemble - (D_elec + D_thermal + C_ens)| < 1e-5 eV` | 恒等式核对，不是发现 |
| **OR-P6-b（量级相当）** | **≥ 9/12** 个分子同时满足 `|D_thermal| ≥ 0.10·|D_coord_ensemble|` 且 `|C_ens| ≥ 0.10·|D_coord_ensemble|` | 10% 作为“不可忽略”门槛；若任一非电子项 <10% 属“小一个量级” |
| **OR-P6-c（不可只报电子项）** | `D_elec` 单独排序与 `D_coord_ensemble` 排序**不等价**：Spearman ρ < 0.95 **或** Top-6 集合不同 | 用 Top-6（主集一半）模拟筛选决策 |

**总判定**：`OR-P6 = a ∧ b ∧ c`。

- 若 **b 失败**（某项在多数分子中可忽略）→ “三项量级相当”被否定。
- 若 **c 失败**（电子项单独排序与完整排序一致）→ “不可只报电子项”被否定。
- 任一失败都按预注册记 FAIL，不改阈值、不换指标、不追加分子。

## 5. 对照与记录

- 单构象 rung（两项分解）单独列出 `|D_thermal|/|D_coord_single|`，仅作对照。
- 描述性统计：三项的均值/中位数/最小/最大、占 `|D_coord_ensemble|` 的比例；
  同时报告 `D_ens` 原符号下的量级，避免约定误读。
- 所有结论只适用于主集 12 的 protocol（wB97X-D4 def2-TZVPD SMD(acetonitrile) AnFreq qRRHO），
  不得外推为液相/电化学窗口结论。

## 6. 会推翻它的结果

- OR-P6-b 失败：例如 `|C_ens|` 在 ≥4/12 个分子中低于 `|D_coord|` 的 10%。
- OR-P6-c 失败：`D_elec` 与 `D_coord_ensemble` 排序几乎相同（ρ ≥ 0.95 且 Top-6 相同）。

## 7. 本轮不做

- 不启动任何新 DFT/构象计算（零新计算）。
- 不把扩展 11 的构造性 `D_ens=0` 当作系综项可忽略的证据。
- 不修改 H701–H703，不启动 T6。
