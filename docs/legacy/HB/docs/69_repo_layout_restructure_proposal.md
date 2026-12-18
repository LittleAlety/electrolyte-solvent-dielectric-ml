# 仓库布局诊断与重组提案

日期：2026-12-10
状态：**提案，未执行任何移动**
基线：`fe2f629`，受版本控制文件 **11,344** 个

---

## 1. 现状（实测数字）

### 1.1 顶层

| 目录 | 文件数 | 性质 |
|---|---:|---|
| `outputs/` | 8,202 | 全部产物 |
| `deliverables/` | 1,286 | 交付镜像（part1/part2）|
| `docs/` | 900 | 文档 |
| `scripts/` | 452 | 入口脚本 |
| `tests/` | 228 | 契约测试 |
| `evidence/` | 103 | 证据 |
| `structures/` | 57 | 起始几何 |
| `work/` | 56 | 运行期暂存（**gitignored**）|
| `data/` `src/` `config/` | 20/19/12 | 数据、库、配置 |

### 1.2 核心问题：`outputs/` 的 88% 是历史

```
outputs/week*      7,254  (88%)   ← 历史周报载荷
outputs/physics_completion       609   ← 当前生产
outputs/physics_completion_v2    153
outputs/figures                   93
outputs/phase2_p1a                63
其余（smoke/state_identity/gate1/…）< 30
```

**当前生产只占 `outputs/` 的 9%，却被 88% 的历史埋在下面。**

### 1.3 仓库其实**已经**有布局治理

- `docs/65_repo_layout.md` 是正式骨架图
- `tests/test_repo_layout.py` **强制**覆盖：顶层目录、`scripts/` 子包、
  `outputs/physics_completion/` 子包、`outputs/` 非周子目录、每个 `outputs/weekNN/`、
  `src/electrolyte_ranking/` 模块、`data/` 子目录、`docs/NN_*.md` 编号区间
- 未登记 → 测试失败

⇒ **仓库不是"没结构"，而是"结构存在但入口太多、历史太重"。**

---

## 2. 真正该解决的三个痛点

1. **找不到"当前结果"** —— 打开 `outputs/` 看到 40+ 目录，26 个是历史周报。
2. **`work/` 不可见** —— 它是 gitignored 的机器本地层，但**所有原始 ORCA 输出（job.log/job.xyz/快照）都在里面**。
   换机器或新会话时，读者完全不知道它们在哪。
3. **同一份东西三个地方** —— `outputs/` + `deliverables/`（镜像）+ `docs/`（引用），
   且 `deliverables/` 有 523 处路径映射指向 `outputs/weekNN/`。

---

## 3. 不可移动的冻结项（硬约束）

| 对象 | 为什么不能动 |
|---|---|
| `outputs/**/SHA256SUMS*`（10+ 份） | 文件内容被哈希钉死，移动即失配 |
| `tests/test_repo_layout.py` + `docs/65_repo_layout.md` | 布局治理本体，改动需同步登记 |
| `config/*.json` 里的 `work/…` 路径（6 份） | 激活配置按路径解析 |
| 成员几何解析链 `log_path` / `task_relpath` | 去重/复核按路径找 `job.xyz` |
| `outputs/physics_completion/ensembles/*.csv` | 48 态账本，含路径列 |
| 正在跑的作业路径 | `~/project/electrolyte_wp2/hpc_strict48_v2_*` |

---

## 4. 三个选项（含量化代价）

### 选项 A：**导航层，零移动**（推荐先做）

新建/完善入口文档，不动任何既有文件：

| 新增 | 作用 |
|---|---|
| `INDEX.md`（仓库根） | 一张"我现在该看哪个"决策表 |
| `outputs/README.md` | 说明 `week*` = 历史、`physics_completion/` = 当前 |
| `work/README.md` | 说明它是机器本地层、原始 ORCA 输出在哪、换机器会缺什么 |
| 各主要结果目录 `README.md` | 每个目录一行"这是什么 / 何时生成 / 是否当前" |
| `docs/00_START_HERE.md` | 阅读顺序：结论 → 账本 → 协议 → 历史 |

**风险：零**（纯新增）。
**收益：高**（解决痛点 1 和 2 的 80%）。
**工期：今天可完成。**

### 选项 B：**归档式整理**（中等，需你批准）

把历史**移出**活动路径，但不破坏引用：

```
outputs/weekNN/            → archive/outputs/weekNN/    （26 个目录，7,254 文件）
outputs/figures/           → 保留（仍被引用）
deliverables/part1/week*   → 保留（交付镜像，另有 SHA256SUMS）
```

**代价（实测耦合）**：
- 329 个 `scripts/`+`src/` 文件引用 `outputs/week`
- 49 个测试
- 81 个文档
- 523 处 `deliverables/` 路径映射
- `tests/test_repo_layout.py` 的 `WEEK_RE` 与区间断言

⇒ 必须同步改 **~1,000 个文件**，并重写 layout 测试与骨架图。
**风险：高**（一次机械替换漏一处就红一片）。
**工期：2–4 天 + 全量回归。**
**收益：中等**（`outputs/` 从 8,202 降到 948，目录从 40+ 降到 ~14）。

### 选项 C：**顶层真重构**（不推荐）

重排 top-level（如 `src/`→`code/`、`outputs/`→`results/`、`docs/`→`documentation/`）。

**代价**：172 处 `work/` + 55 测试 + 39 测试 + 4 冻结清单 + 全部生成器 + 交付镜像 + 站点。
**风险：极高**（冻结哈希、A00 合约、交付镜像一致性全都会破）。
**工期：数天到一周，且难以完全回归。**
**收益：低**（现顶层只有 10 个目录，本来就不乱）。

---

## 5. 建议执行顺序

### 第 0 步（现在就能做，已授权范围内）
**选项 A 全集** —— 纯新增文档，零路径风险。

### 第 1 步（等 5061987/5061989 跑完并导入后）
补 `work/` 的可见性：
- `work/README.md` 写清"哪次计算的原始输出在哪个包目录"
- 在 `outputs/` 每个当前结果目录放 `README.md` 指回对应 `work/` 包

### 第 2 步（如果你确实要档案化）
**只在有 4 小时以上连续窗口、且 HPC 队列空闲时**做选项 B，并且：
1. 先写迁移脚本（一次性、可干跑 `--dry`）
2. 先更新 `tests/test_repo_layout.py` + `docs/65_repo_layout.md`
3. 分批迁移（每周一批），每批跑 `pytest -q tests/test_repo_layout.py`
4. 全绿后再继续下一批
5. 出问题 `git revert` 单批即可

### 不建议
选项 C。

---

## 6. 回滚方案

- 选项 A：删除新增文档即可，无副作用。
- 选项 B：按批 `git revert`；迁移脚本保留 `--dry` 模式。
- 任何情况下**不动** `work/`（gitignored，移动等于丢数据）。

---

## 7. 我的判断

你想解决的"不够条理"，**根因是历史体量与缺少入口，而不是目录结构本身**。
仓库已有 `docs/65_repo_layout.md` + 测试治理，说明骨架是有人管过的。

**建议先做选项 A（今天完成、零风险），观察一周是否还觉得乱；**
如果仍然觉得乱，再上选项 B，那时也有更明确的迁移目标。
