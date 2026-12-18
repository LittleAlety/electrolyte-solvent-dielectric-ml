# WPB2-STRICT-48 三态阻塞机制精析

日期：2026-12-10
依据：`production_ensemble_dispositions.csv`、`production_ensemble_labels.csv`、
`scripts/production/validation/member_next_action.py`（冻结决策契约）、
`build_production_ensemble_aggregator.py::acceptance_decision`

---

## 1. 计数公式（聚合器实际代码）

```python
unresolved = n_pending + n_rescue + n_failed + n_geometry_blocked
```

```python
def acceptance_decision(unresolved, n_limited, cov, kept_keys):
    if unresolved:                          return "provisional"
    if n_limited and not cov_resolved:      return "limited"
    return "accepted"                       # 需要 resolved 的覆盖复核
```

**要点**：`unresolved > 0` 时无论覆盖复核如何都是 `provisional`；
`unresolved == 0` 时只差一份 `verdict=resolved` 的覆盖复核。

---

## 2. 冻结的补救路由（`member_next_action.next_action`）

| 条件 | disposition |
|---|---|
| 物种漂移 flags | `stop_species_drift`（终止） |
| `status == computed` | `accept_for_dedup` |
| `failure_class == abnormal_termination` | `technical_retry_after_diagnosis`（不计预算） |
| 真实计算次数 ≥ 2 | `limited_rescue_budget_exhausted`（终止） |
| `strict_reopt_required` / `verytight_convergence` | **`reopt_from_own_converged_geometry`** |
| `max_cycles_exhausted` | `continuation_only_if_restart_identity_matches` |
| 其它 | `manual_review` |

`MAX_REAL_ATTEMPTS = 2`；预算按 **(attempt, log_sha256) 去重对**计数（重导入同一份日志不算第二次）。

---

## 3. 三态逐成员状态

### EC / LiM_2plus — `provisional`，`n_unresolved = 2`

| 成员 | 已跑 | failure_class | disposition | 归入 | 补救 |
|---|---|---|---|---|---|
| `c03` | 2 | `imaginary_modes` | `rescue_budget_exhausted` | `n_limited` | 终止 |
| `p4_02_ring_pucker_twist` | 2 | `strict_reopt_required` | `rescue_budget_exhausted` | `n_limited` | 终止 |
| **`ec_v2_p4`** | **1** | `strict_reopt_required` | `unresolved_qc_failure` | **`n_rescue`** | **reopt** |
| **`ec_v2_p7`** | **1** | `strict_reopt_required` | `unresolved_qc_failure` | **`n_rescue`** | **reopt** |

⇒ `n_unresolved = 2`（正是这两个 `n_rescue`），所以 `provisional`。

**两条非法扭转 `tors_2_3_4_10` / `tors_5_3_4_10` 不参与计数**：
它们已在 `work/hpc_torsion_probe_v1_batch2_fragmentfix_20261022/manifest.json`
记为 `rejected`（理由 `central bond is not a verified single bond`），
且未进入 `production_ensemble_candidates.csv`（EC 的 `n_registered = 4` 只含上述四个）。
**它们不需要再处理，也不会被重新提交。**

### DMC / M_plus — `limited`，`n_unresolved = 0`

| 成员 | 已跑 | failure_class | disposition | 归入 |
|---|---|---|---|---|
| `28` (round1_extra) | 2 | `strict_reopt_required` | `rescue_budget_exhausted` | `n_limited` |
| `tors_8_0_1_2` | 2 | `strict_reopt_required` | `rescue_budget_exhausted` | `n_limited` |

⇒ 未注册的 `tors_6`/`tors_7`（`unresolved_qc_failure`, calcs=1）**不参与计数**。
状态只差一份覆盖复核。

### DMC / LiM_2plus — `limited`，`n_unresolved = 0`

同构：`c06`、`tors_7_0_1_2` 各 2 次 → `n_limited`；
未注册的 `tors_6`/`tors_8`（calcs=1, `max_cycles_exhausted`）不参与计数。

---

## 4. 因此工作量是

| 状态 | 必须先做 | 之后 |
|---|---|---|
| EC / LiM_2plus | **2 条 reopt**（`ec_v2_p4`、`ec_v2_p7`）→ 清 `n_rescue` | 覆盖复核 |
| DMC / M_plus | **不需要清 unresolved**；但 `single_basin_verified` 需要真实复现证据 → **1–2 条 DFT 复现腿** | 覆盖复核 |
| DMC / LiM_2plus | 同上 | 覆盖复核 |

**重要区分（防止走捷径而失真）**：
DMC 两态技术上"已无 unresolved、只差复核"，但**不能只补一份复核就宣布 accepted**——
`single_basin_verified` 要求复核所声明的成员确实在 `kept_keys` 里，
而当前 DMC 没有任何成功复现的 DFT 成员。所以仍需真实计算来支撑，否则就是"为凑数而写复核"。

---

## 5. 已有可用资产

1. **EC 两条腿包已建好且已授权**：`work/hpc_ec_recovery_v2_p4_authorized_20261029`
   （`ring_pucker/twist/-0.1`，`submission_gate: OPEN`、`submitted: False`）与
   `work/hpc_ec_recovery_v2_p7_authorized_20261029`（`ring_pucker/envelope/+0.2`）。
   **都是环褶皱，不是 C=O 扭转**；起点为 reopt 快照而非塌缩端点。
2. P4 GFN2 预筛 8/8 已完成 → 24 CH 预算释放。
3. DOL 先例证明 reopt 几乎必成：
   `first_point_convergence_geometry_never_moved`、`relaxation_heavy_rmsd_a=0.0000`。

---

## 6. 仍需授权

`ec_v2_p4` / `ec_v2_p7` 两包的 `submitted: False` 未改，等明确授权。
DMC 复现腿的包尚需新建（`source_kind = strict48_v2_start`，起点用 P4 原始扰动几何）。

---

## 7. 授权状态核查（2026-12-10）

### 7.1 2026-10-29 EC 战役授权**已消耗完毕**

`work/hpc_ec_recovery_v2_p4_authorized_20261029/AUTHORIZATION.json`：

```json
"authorized_at_utc": "2026-10-29T04:55:23Z",
"user_request": "能不能请你来写一个包现在提交计算",
"scope_interpretation": "EC existing p4 then conditional p7 campaign only; no DMC/WPB6/expansion authorization",
"campaign_cap_core_hours": 32,
"max_submitted_elements": 2,
"order": ["ec_v2_p4", "ec_v2_p7"],
"p7_condition": "p4 terminal, explicitly failed scientific QC, complete evidence and settled cost; never parallel"
```

两个包的 `submission_journal.json` 各记录 **1 次提交**：
- `ec_v2_p4` → job **3853042**
- `ec_v2_p7` → job **3885000**

⇒ `max_submitted_elements: 2` **2/2 已用尽**。二者的 attempt 0 均以
`strict_reopt_required` 结束（p4 另有 1 个虚频），这正是当前 `n_unresolved=2` 的来源。

**因此：EC 的 reopt（attempt 1）是第三次提交，需要新的显式授权。**
原文 `submitted` 标志与 HOLD 均未被改动。

### 7.2 已备好的三个包（全部 HOLD / 未提交）

| 包 | 任务 | 起点 | 用途 | 状态 |
|---|---|---|---|---|
| `hpc_strict48_v2_ec_reopt_20261210` | 2 | 各自收敛几何 | 清 EC 的 2 个 `n_rescue` | HOLD，校验通过 |
| `hpc_strict48_v2_dmc_repro_20261210` | 4 | P4 原始扰动几何 | DMC 两态的 `single_basin_verified` 复现证据 | HOLD，校验通过 |

reopt 起点已核验：`reopt_start == 收敛几何` 且 `≠ 原始扰动起点`（p4 `11805004…`、
p7 `17830a4c…`），确系 `reopt_from_own_converged_geometry` 而非重提同一输入。
