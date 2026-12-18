# WPB2-STRICT-48 路线判定：P4 候选塌缩分析与 single_basin_verified

日期：2026-12-10
状态：**D1 结论**（未提交任何 HPC 作业）
证据：`outputs/physics_completion/recovery/strict48_v2/p4_endpoint_analysis.json`
分析器：`scripts/production/ensembles/analyze_strict48_p4_endpoints.py`

---

## 1. 关键前提：P4 预筛**已经跑完**

`work/hpc_four_state_p4_xtb_screening_v1`（`submission_gate: HOLD`、`submitted: false`）
的 8 个任务目录里已存在 `xtbopt.xyz`、`normal_termination.utc`、`xtbopt.log`。

**8/8 任务的 GFN2-xTB 弛豫全部正常终止。** 因此草案里"第一批 6 任务/24 CH 预筛"不必重跑；
这 24 CH 预算可以释放。

任务清单（含必须排除的 DOL）：

| 状态 | 任务 |
|---|---|
| DMC / M_plus | `p4_01_torsion_tors_0_1_2_3`、`p4_02_torsion_tors_1_2_4_5` |
| DMC / LiM_2plus | `p4_01_torsion_tors_0_1_2_3`、`p4_02_li_coordination_toward_3` |
| EC / LiM_2plus | `p4_01_li_coordination_toward_4`、`p4_02_ring_pucker_twist` |
| DOL / LiM_2plus | （accepted，**不提交**） |

---

## 2. 决定性结果：所有候选在 GFN2 层塌回**已知**极小值

用**仓库自己的冻结原语**（`build_li_motifs.kabsch_rmsd`，重原子、纯旋转无反射）
比较各任务 `xtbopt.xyz` 与生产 primary 几何：

| 状态 | 端点 vs 生产极小值（重原子 RMSD, Å） | ≤0.35 Å |
|---|---|---|
| DMC / M_plus | 0.0524 / 0.0525 | ✅ |
| DMC / LiM_2plus | 0.2567 / 0.2570 | ✅ |
| EC / LiM_2plus | 0.0677 / 0.0740 | ✅ |

同态两候选之间也各自塌到**同一个端点**（每态 1 个聚集）。

### 2.1 一个必须记录的教训

用"全原子（含氢）"Kabsch 会得到 0.3789 / 0.6264 等数值，**看起来像发现了新盆地**。
氢原子自由旋转会显著抬高 RMSD。冻结去重规则是**重原子** 0.35 Å（
`heavy_array()` + `kabsch_rmsd`，见聚合器 line 260/497-499），必须严格照此比较。

⇒ **DMC/M_plus 那 0.3789 是方法错误造成的假象，不是新极小值。**

### 2.2 起点位移与终点无关

P3 记录里 `tors_0_1_2_3` 的 `heavy_pair_change_a = 0.2743`、`tors_1_2_4_5 = 0.2432`
描述的是**起点位移**，不是终点分离度。起点不同，弛豫后仍归同一极小值。

---

## 3. 路线判定

**`multi_basin_coverage` 不可用**：三态都没有发现新极小值，无法声称新盆地。

**唯一诚实路线：`single_basin_verified`** —— 证明已知极小值可被独立复现、
且搜索范围充分。

这与用户判断一致（"优先尝试这条路径，而不是为了增加构象数量而强行寻找新的极小值"）。

---

## 4. single_basin_verified 的证据要求（取自 DOL 先例）

`coverage_reviews.csv` 中已通过的 DOL 行：

```
route:            single_basin_verified
kept_pool_evidence:   DOL|LiM_2plus|p4_02_ring_pucker_twist
registered_starts:    p4_02_ring_pucker_twist
computed_new_members: DOL|LiM_2plus|p4_02_ring_pucker_twist
n_unique_after: 1
verdict: resolved
```

对应 structures 账本里的**真实 DFT 记录**（attempt 0 → 1）：

| 字段 | attempt 0 | attempt 1 |
|---|---|---|
| status | `superseded` | `computed` |
| failure_class | `verytight_convergence` | `strict_reopt_not_needed` |
| convergence_note | max_step 0.000247844 > 0.0002 | `first_point_convergence_geometry_never_moved` |
| opt_tier | verytight | verytight |
| frequency_hessian | analytical_hessian | analytical_hessian |
| n_freq / imag / lowest | 36 / 0 / 84.78 | 36 / 0 / 84.77 |
| relaxation_heavy_rmsd_a | 0.1372 | 0.0000 |
| qrrho / temp_k | True / 298.15 | True / 298.15 |

⇒ 完整工作流是：

1. 从候选起点跑 **DFT VeryTightOpt + AnFreq**（冻结方法/tier，不放宽）
2. 若 VeryTight 差一点未达 → **从收敛几何 reopt 重跑**（attempt+1）
3. 导入 structures 账本（`member_role` 为 first-class recovery role）
4. 去重后与 primary 相同 → `n_unique_after` 不增
5. 写 `single_basin_verified` 覆盖复核 → 状态从 `limited/provisional` 转 `accepted`

---

## 5. 对预算与工作量的修正

| 项 | 草案 | 修正后 |
|---|---|---|
| GFN2 预筛 6 任务 / 24 CH | 待跑 | **已完成**，24 CH 释放 |
| 生产腿 | 3 态 × 2 腿 = 6 | 建议 3 态 × **2 腿**保留（复现更强的独立性），若受限可 3 × 1 |
| 生产预算 | 65.5 CH | 若 6 腿 ≈ 65.5 CH；若 3 腿 ≈ 33 CH |

**建议保留每态 2 腿**：`single_basin_verified` 的说服力来自"独立复现"，
两条不同自由度的起点（例如 DMC/M⁺ 的两个片段扭转、
DMC/LiM²⁺ 的片段扭转 + Li 配位、EC/LiM²⁺ 的 ring-pucker + Li 配位）
即便终点相同，也比单腿更能证明搜索充分。

---

## 6. 剩余不确定性与必须诚实标注的点

1. **GFN2 塌缩不等于 DFT 塌缩。** 结论是"所有起点在 GFN2 层回到同一极小值"，
   这强烈提示但不等价于"DFT 层也只有这个极小值"。因此仍然必须跑 DFT 复现，
   这正是 D2–D4 要做的事。
2. **`multi_basin_coverage` 依然可能**：若另做一轮更宽的 GFN2 搜索
   （不同自由度 / 更高能量起点）找到新极小值。但这需要额外预算，
   且草案已明确"不为凑数而强找"。
3. **`single_basin_verified` 不等于"只有一个极小值存在"**，
   只等于"在已注册的搜索范围内，单盆地证据充分"。

---

## 7. 下一步（需要授权）

1. 用 v3 激活配置登记 6 条腿（`source_kind = strict48_v2_start`，
   `member_role = recovery_v1_start`），**不含 DOL**
2. 生成 6 个 ORCA 生产任务包（VeryTightOpt + AnFreq，冻结阈值）
3. 提交前需用户明确授权（原包 `submitted=false` / `HOLD` 保持不动）
4. 跑完 → 导入 → 去重 → 写 3 条 `single_basin_verified` 复核 → 重建 48 态账本
