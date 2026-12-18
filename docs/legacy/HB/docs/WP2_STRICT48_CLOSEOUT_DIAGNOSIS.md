# WP2-STRICT-48 收尾诊断（2026-12-10）

## 当前：**46/48**

| 状态 | acceptance | 依据 |
|---|---|---|
| **EC / LiM_2plus** | ✅ accepted | `multi_basin_coverage`，`n_unique=2` —— ec_v2_p7 是**真新盆地** |
| **DOL / LiM_2plus** | ✅ accepted | `single_basin_verified`（修复后恢复）|
| DMC / M_plus | provisional | 欠 2 件事（见下）|
| DMC / LiM_2plus | provisional | 同上 |

## 已完成的 6 条腿（全部 HURRAY + 正常终止）

| 腿 | 虚频 | Gibbs (Eh) | 导入后 QC |
|---|---|---|---|
| `ec_v2_p7` | 0 | −349.73727889 | **computed** → EC 转 accepted |
| `ec_v2_p4` | 1 | −349.73637879 | qc_failed（鞍点）|
| DMC/M⁺ `tors_1_2_4_5` | 0 | −343.48547260 | 差 `max_step 2.39e-4 > 2e-4` |
| DMC/M⁺ `tors_0_1_2_3` | 1 | −343.48505603 | 鞍点 |
| DMC/LiM²⁺ `toward_3` | 0 | −350.92104863 | 差 `max_step 2.53e-4 > 2e-4` |
| DMC/LiM²⁺ `tors_0_1_2_3` | 0 | −350.92089674 | 差 `tolE 4.5e-7 > 2e-7` |

## 仿真验证（`work/hpc_wp6_tier1/ens_tools/simulate_endgame.py`）

把两条 reopt 腿标成 `computed` 后重跑双趟：

```
DMC|M_plus|p4_02_torsion_tors_1_2_4_5        kept=false dup_of=DMC|M_plus|primary
DMC|LiM_2plus|p4_02_li_coordination_toward_3 kept=false dup_of=DMC|LiM_2plus|primary
reviews: DMC|M_plus = resolved / single_basin_verified
         DMC|LiM_2plus = resolved / single_basin_verified
```

**⇒ reopt 一旦落地，两态的复核会正确判为 `single_basin_verified`。这条路走得通。**

## 但仿真暴露了 2 个仍会挡住 48/48 的关卡

### 关卡 A：`n_unresolved = 1`（每态）

来源是 `p4_01_torsion_tors_0_1_2_3`（**1 个虚频**）：
- 它只跑了 **1 次**真实计算
- `member_next_action` 因此返回 `reopt_from_own_converged_geometry`（"还能救"）
- 聚合器把它计为 `n_rescue` → `unresolved=1` → 强制 `provisional`

**处理**：预算规则是 `MAX_REAL_ATTEMPTS = 2`。跑第 2 次 attempt 后，
lineage 达到**终态** `limited_rescue_budget_exhausted`，不再声称"救援在途"。
这是预算规则本来的设计，**不是放宽阈值**。

已提交：`5065374`（index 0）、`5065375`（index 2）。

### 关卡 B（已关闭）：反作弊不是阻塞

用 `work/hpc_wp6_tier1/ens_tools/probe_evidence.py` 对四种证据写法各跑一次
暂存账本（真实账本未动）：

| kept_pool_evidence | acceptance | coverage | review_id |
|---|---|---|---|
| `primary` | provisional | review_resolved | 空 |
| 复现成员 | provisional | review_resolved | 空 |
| computed_new_members | provisional | review_resolved | 空 |
| primary + 复现成员 | provisional | review_resolved | 空 |

**四种结果完全相同** ⇒ 反作弊根本没有被触发。

直接调用判定函数确认：

```python
acceptance_decision(unresolved=1, n_limited=2, cov=resolved, kept_keys={...})
  -> ('provisional', 'in_progress', False, '')     # 第一分支直接返回
acceptance_decision(unresolved=0, n_limited=2, cov=resolved, kept_keys={...})
  -> ('accepted', 'complete', True, '')            # 复核被采纳
```

**⇒ 唯一阻塞是 `unresolved=1`，与证据写法无关。**
`acceptance_decision` 的第一分支是 `if unresolved: return "provisional"`，
复核在该分支下**完全不被使用**。

### 关卡 A 已用代码验证：第 2 次 attempt 必然清掉 n_rescue

`work/hpc_wp6_tier1/ens_tools/verify_saddle_terminal.py` 直接调用
`member_next_action` 枚举 attempt 2 的每种可能结果：

| 场景 | disposition | 终态？ |
|---|---|---|
| 1 次（当前） | `reopt_from_own_converged_geometry` → `unresolved_qc_failure` | ❌ 非终态 → `n_rescue=1` |
| 2 次，仍虚频 | `limited_rescue_budget_exhausted` → `rescue_budget_exhausted` | ✅ 终态 |
| 2 次，差阈值 | `limited_rescue_budget_exhausted` → `rescue_budget_exhausted` | ✅ 终态 |
| 2 次，完全收敛 | `accept_for_dedup` → `computed` | ✅ 终态 |

`MAX_REAL_ATTEMPTS = 2`。**三种可能结局全部是终态** ⇒ 只要那 2 条
第 2 次 attempt 落地，`n_unresolved` 必然归零，两态即可 accepted。

这不是放宽阈值：预算规则本来就是"最多两次真实计算，用尽即结案"。

## 提交的作业（全部因 QOS 排队）

| Job | 内容 | 状态 |
|---|---|---|
| 5065326 | index 1：DMC/M⁺ `tors_1_2_4_5` reopt | PD |
| 5065327 | index 3：DMC/LiM²⁺ `toward_3` reopt | PD |
| 5065374 | index 0：DMC/M⁺ `tors_0_1_2_3` 第 2 次 | PD |
| 5065375 | index 2：DMC/LiM²⁺ `tors_0_1_2_3` 第 2 次 | PD |

**阻塞原因（外部）**：QOS `MaxTRESPU = cpu=16`，已被同账号 `b77_hist`
的 4 个作业占满（4×4=16）。不抢占他人作业。

## 本轮修的代码缺陷

1. **`released_by_review` 不在认可列表** → DOL 每次重推导都被撤销历史裁决
   （committed 行是 review v2，当前代码 v3，prior-reuse 守卫从不触发）。
   这也是基线 `--check drifted` 的根源。
2. **`_probe_starts` 把空 seed 当作已登记起点**。
3. **reviewer 硬编码 dedup 路径** → 无法在暂存账本上验证（新增 `DEDUP_CSV` 常量）。

## 不改的东西

- 冻结 QC 阈值（TolE 2e-7 / max_step 2e-4 …）
- DOL 不重算
- 历史失败不删除
- 不把 `limited`/`provisional` 清零来凑数
