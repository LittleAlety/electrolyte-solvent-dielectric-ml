# WPB2-STRICT-48 执行计划

状态：**D0 进行中**（基线已冻结，代码接线已改造，尚未提交任何 HPC 生产作业）
创建：2026-12-10
基线提交：`fe2f629`

---

## 0. 这个专项要证明什么

**不是让报告显示 48/48，而是让 48 个状态都拥有经得起独立审查的生产级系综证据。**

允许的结局是 45/46/47/48 中的真实数值；不允许放宽冻结阈值来凑数。

---

## 1. 事实基线（已核验，非引用）

`outputs/physics_completion/ensembles/production_ensemble_labels.csv`（48 行）：

| acceptance_status | 数量 |
|---|---|
| accepted | 45 |
| limited | 2 |
| provisional | 1 |

| coverage_status | 数量 |
|---|---|
| not_reviewed | 34 |
| resolved_by_review | 11 |
| review_unresolved | 3 |

三个未通过状态（与 `coverage_reviews.csv` 逐一对应）：

| 状态 | acceptance | coverage | 限制原因 |
|---|---|---|---|
| DMC / M_plus | `limited` | `review_unresolved` | `rescue_budget_exhausted` |
| DMC / LiM_2plus | `limited` | `review_unresolved` | `rescue_budget_exhausted` |
| EC / LiM_2plus | `provisional` | `review_unresolved` | `rescue_budget_exhausted` |

**DOL / LiM_2plus 已是 `accepted`**，复核 `coverage_status=resolved_by_review`，
`coverage_review_id = coverage_review_v2_dedup_aware_20261027|strict_recovery_v1|DOL|LiM_2plus`。
**不得重算**，也不得把含它的旧 8 任务 P4 包原样提交。

---

## 2. 与用户草案的一处技术修正（重要）

用户草案写"新增 `recovery_v2_start` role"。核对仓库实际约定后，**role 不是批次版本号**：

- `config/recovery_start_activation_v1.json` → batch `dol_ec_recovery_v1`
- `config/recovery_start_activation_v2_ec_campaign.json` → batch `ec_recovery_v2`

两者 `member_role` **都是 `recovery_v1_start`**，批次信息由 `source_kind` + batch 文件区分。
`recovery_v1_start` 的语义是"来自某个严格恢复批次的独立新极小值"，不是"v1 代角色"。

因此真正的接线点是 **`source_kind`**，而不是新增 role。若强行新增 role 且漏改任一消费者，
反而**制造**用户担心的事故。

采取方案：**两者都支持，但只用正确的那个**
1. 保留 `recovery_v1_start` 作为实际使用的 first-class role（零风险，所有消费者已支持）；
2. 注册表同时识别 `recovery_v2_start`，使未来批次若使用它也不会被静默丢弃；
3. 新批次用新 `source_kind = strict48_v2_start` 标识；
4. 所有消费者改为引用**单一注册表**，并**fail-closed**：未登记的角色/来源直接报错，
   而不是静默跳过。

---

## 3. 已完成（D0）

### 3.1 基线快照
`scripts/production/ensembles/build_strict48_baseline.py`
→ `outputs/physics_completion/recovery/strict48_v2/baseline_snapshot.json`

记录：git HEAD、48 态计数、三目标态、DOL 守卫态、冻结协议/账本/代码的 sha256。

### 3.2 单一角色注册表
新增 `scripts/production/ensembles/recovery_roles.py`：

- `FIRST_CLASS_EXTRA_ROLES = (round1_extra, recovery_v1_start, recovery_v2_start)`
- `CEILING_ONLY_EXTRA_ROLES = (round2_audit_extra, round3_audit_extra, round4_audit_extra)`
- `START_SOURCE_KINDS` 枚举自**实际账本**：
  `free_conformer, li_motif, torsion_probe_v1_start, strict_recovery_v1_start,
   p4v2_screening_v1_start, strict48_v2_start, round2_pool_extension, rejected_identity`
  ＋ 前缀式 `production_leg:<slot>`
- `is_first_class_extra` / `is_recovery_role` / `is_recognised_probe_start`
- `assert_known_recovery_role` / `assert_known_source_kind`（fail-closed）

### 3.3 消费者接线改造

| 文件 | 改动 |
|---|---|
| `build_production_ensemble_aggregator.py` | `load_candidates()` 与 `latest_attempt_per_member()` 改用注册表；新增 fail-closed 校验 |
| `build_coverage_reviews.py` | 角色过滤改用 `is_recovery_role`；`_probe_starts` 改用 `is_recognised_probe_start` |
| `import_ensemble_structures.py` | 3 处 role 集合加入 `recovery_v2_start`（保留历史字面量） |

改造前先 stash 复验：这两处 `--check` 失败（`coverage_reviews drifted`、`index[inputs] STALE`）
在**改动前就存在**，属既有缺陷，不是本次引入。

### 3.4 测试
- 更新 `tests/test_recovery_import_wiring.py::test_aggregator_treats_recovery_members_as_first_class`
  由"源码字面量断言"改为"行为断言 + 禁止私有副本"，并覆盖 `recovery_v2_start`。
- 相关 34 项测试全绿。

---

## 4. 基线既有缺陷（必须先记账，不许静默）

完整跑 `pytest -q` 在**未改动代码**时即失败，至少包括：

| 测试 | 现象 | 性质 |
|---|---|---|
| `test_a00_v1_3_contract::test_every_claim_has_a_verifiable_source` | `work/evidence18_.../FINAL_VERDICT.json` 哈希与合约不符 | 该文件被 `.gitignore` 的 `work/*` 忽略，未纳入版本控制，却按哈希被引用 |
| `test_terminal_site::test_repo_inventory_matches_the_repository` | `src/electrolyte_ranking` 声明 18 文件，git 实际 19 | 站点清单过期 |
| `test_terminal_site` 另 2 项 | 同上族 | 站点/清单一致性 |
| `test_wp2_cost_semantics` | 进度索引/布局未登记 | 清单过期 |
| `test_run_wp2_pool_p0`（多项 ERROR） | fixture 失败 | 需单独定位 |

**这意味着用户草案里的最终门禁 `python -m pytest -q` 在基线就已经不通过。**
在宣称 48/48 之前，这些必须分别处置：修复、或作为**显式豁免**登记并说明理由。
不允许用 `--deselect` 假装通过。

---

## 5. 待办（按顺序，不并行抢跑）

### D0 收尾
- [ ] 完整基线失败清单落盘 `strict48_v2/baseline_test_failures.txt`
- [ ] 为 5 类既有失败各写一条处置决定（修 / 豁免）

### D0–D1 接线加固
- [ ] `build_production_ensemble_manifest.py` 的 `recovery_v1_start` 改为参数化 role
- [ ] 新增 `tests/test_recovery_role_registry.py`：注册表 ↔ 各消费者一致性 + fail-closed 行为
- [ ] 新增 `config/recovery_start_activation_v3_strict48.json`（成员角色、source_kind、预算上限）

### D1 三态候选
- [ ] DMC/M_plus：`tors_0_1_2_3`、`tors_1_2_4_5`（重原子片段扭转，位移 0.2743/0.2432 Å）
      先与历史 `tors_6/7/8` 失败结构做独立性比较（哈希 + Kabsch）
- [ ] DMC/LiM_2plus：`tors_0_1_2_3` ＋ `toward_3` Li 位移（后者必须登记为
      `li_coordination_change`，不得伪装成普通扭转）
- [ ] EC/LiM_2plus：**禁止**再提交 `tors_2_3_4_10`、`tors_5_3_4_10`（均穿越 C=O 双键）。
      改用 `ring_pucker_candidates()` ＋ `li_coordination_candidates()`
- [ ] 全部候选过 `validate_candidate_start()`、拓扑/碰撞检查、与历史失败结构的几何指纹比对

### D1–D2 预筛
- [ ] GFN2-xTB 预筛 6 任务，2 核/任务，2 h 墙钟，并发 ≤2

### D2–D4 生产
- [ ] ORCA 6.1.1 `wB97X-D4/def2-TZVPD Opt AnFreq SMD(acetonitrile)`，
      **VeryTightOpt 冻结阈值不放宽**（TolE 2e-7 / TolMaxG 3e-5 / TolRMSG 8e-6 /
      TolMaxD 2e-4 / TolRMSD 1e-4），qRRHO，298.15 K
- [ ] 预算：预筛 24 CH ＋ 生产 65.5 CH ＝ **89.5 CH**（不含新增独立搜索与重试）

### D4 归集
- [ ] 严格 QC 十项分层 → 导入 → 去重 → 覆盖复核

### D5 验收
- [ ] 重建 48 态账本；`multi_basin_coverage` 或 `single_basin_verified` 二选一
- [ ] 出 `strict48_acceptance_report.md` ＋ `SHA256SUMS`
- [ ] 全测试门禁通过（含第 4 节的处置）

---

## 6. 防再次"算完但数字不动"的硬约束

1. 任何新成员**必须先**在 `recovery_roles.py` 登记 role 与 source_kind，否则导入即报错。
2. 每个新成员必须在 `production_ensemble_candidates.csv` 与
   `production_ensemble_structures.csv` 两侧都能被查到。
3. 覆盖复核必须能列出该成员的 seed（`_probe_starts` 认得其 source_kind）。
4. 导入后立刻跑 `build_coverage_reviews.py --check` 与
   `build_production_ensemble_aggregator.py --check`，确认数字确实变化。
5. 拒绝/取消的任务必须有显式排除记录；缺失的 manifest **不得**当成空排除集合。

---

## 7. 当前不做的事

- 不提交任何 HPC 作业（尚未获得针对新包的明确授权，且候选与接线未完成）
- 不修改冻结阈值
- 不覆盖 v1 结果，不删除历史失败
- 不把 `limited` 清零当作成功
