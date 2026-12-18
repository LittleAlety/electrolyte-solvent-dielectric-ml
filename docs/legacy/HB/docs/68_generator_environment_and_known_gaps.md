# 生成器的规范运行环境 & 两个已知口径缺口（t14 收口）

**日期：** 2026-11-26 · **来源：** t14 验收意见第 1 条（Lead）
**作用：** 指定 `scripts/build_physics_completion_batch.py` 的**规范环境**，并把两个容易被误判为"回归"的口径写死在文档里。

---

## 1. 为什么需要这一页

`build_physics_completion_batch.py`（以及经 `emit_wp2.py` 重打补丁后的版本）会 import
`src/electrolyte_ranking/{ranking,wp3,wp5}.py`，这些模块 `from scipy... import ...`。
而项目的 `.venv` **按设计不带 scipy**：

> `pyproject.toml:7` —— "Heavier scientific stacks (numpy/scipy/pandas/rdkit) live in the
> `science` extra and are pulled in by the analysis stages, not by the toolchain."

于是"在 `.venv` 里跑这个生成器"必然失败。此前一次临时 `pip install scipy` 到 `.venv`
造成了**"装了又没了 / 循环导入"的不稳定状态**（装到一半被卸载、元数据残留），
这种状态会让 `--check` 的结论随解释器而变——所以本页把口径固定下来。

### 1.1 关于 `.deps-wp2`（它在，但是**仓外**）

`E:\Claude Code\电解液溶剂-HB\.deps-wp2` **是存在的**，只是**不在 git 仓库里**——
wp2 的 manifest 用 `dependency_root_outside_repo = true` 表达的正是这个意思。
它是一个**依赖根**（没有解释器；`bin/` 里只有 `f2py.exe`/`numpy-config.exe` 这类脚本），
里面是 cp310 的 **numpy 2.2.6 + scipy 1.15.3**（与 review venv 同一对 pin），
由 `scripts/bootstrap_wp2_env.ps1` / `build_wp2_pool.py` 通过 `sys.path` 挂载使用。

**它不能替 `.venv`（3.12）装 scipy**：里面的二进制是 **cp310**，3.12 加载不了。
正确的用法只有两种：用 **review venv（3.10）**，或用 **3.10 解释器 + `PYTHONPATH` 指向 `.deps-wp2`**。
（`bootstrap_wp2_env.ps1` 是 wp2 自己的环境引导；为批生成器做仓内可重建 bootstrap 是**另一件事**，
本轮不做，见 §7。）

---

## 2. 规范环境（照这个跑）

| 用途 | 解释器 | 版本 | 说明 |
|---|---|---|---|
| **`build_physics_completion_batch.py` 的 `--check` / 重生成** | `../.venv-review-20261103/Scripts/python.exe` | **Python 3.10.11 / numpy 2.2.6 / scipy 1.15.3** | 2026-11-26 实测：`--check` 报 **89 files byte-identical** |
| 单元测试 / 工具链 / 各 `--check`（不需要 scipy 的） | `./.venv/Scripts/python.exe` | **Python 3.12.14 / numpy 2.5.5 / 无 scipy** | `pip check` = "No broken requirements found"；scipy absent 是**预期状态** |

```bash
cd 电解液溶剂HB-Code

# 批量生成器：必须用 review venv（3.10.11 + numpy 2.2.6 + scipy 1.15.3）
../.venv-review-20261103/Scripts/python.exe -B scripts/build_physics_completion_batch.py --check
# 期望：CHECK OK -- 89 batch files are byte-identical

# 不需要 scipy 的自检：项目 venv（3.12.14）即可
./.venv/Scripts/python.exe -B scripts/production/validation/build_geometry_provenance_reconciliation.py --check
./.venv/Scripts/python.exe -B scripts/production/validation/build_geometry_source_attribution.py --check
./.venv/Scripts/python.exe -B scripts/production/validation/build_legacy_replay_repro_disposition.py --check
./.venv/Scripts/python.exe -B scripts/production/analysis/build_compute_provenance.py --check
```

> `emit_wp2.py`（重打补丁）本身**不需要** scipy，项目 venv 可跑；它写完生成器后，
> **运行**生成器仍须用 review venv。

**这条要求已写进生成器本身**：`scripts/build_physics_completion_batch.py` 里有一个
`GENERATOR_ENV_REQUIREMENT` 常量（由 `emit_wp2.py` 的补丁块注入，所以**重打补丁也不会丢**），
`tests/test_physics_completion_batch.py` 有一条测试断言它存在且含关键约束。
原文：

> 本生成器需 scipy：用 review venv（3.10.11 / numpy 2.2.6 / scipy 1.15.3）或 `[science]` extra
> 的独立环境运行；**不要 `pip install -e .[science]` 到项目 `.venv`**，也不要往 `.venv` 临时装 scipy。

### 2.1 重生成产物时的一个坑（本机实测）——三条可执行命令

review venv 能**算**，但在本机受限进程下**不能写** `电解液溶剂HB-Code/` 子树
（该目录没有 Low 完整性标签）。所以"重生成"不能直接跑
`build_physics_completion_batch.py`（写盘那一步会 `PermissionError`）。
用仓库里已提交的辅助脚本 `scripts/production/validation/regen_batch_to_staging.py`
把流程固定成三步（**算—转—核**）：

```bash
cd 电解液溶剂HB-Code

# 1) 算：review venv 调生成器的 build_all()，把**指定的**产物写到仓外可写区
../.venv-review-20261103/Scripts/python.exe -B scripts/production/validation/regen_batch_to_staging.py \
    --out ../_staging/gen_out \
    outputs/week39/wp2_acceptance.csv docs/60_week39_wp2_free_energy_labels.md

# 2) 转：只把真正变了的文件拷回仓库（shell 写入不受该限制）
cp ../_staging/gen_out/outputs/week39/wp2_acceptance.csv outputs/week39/
cp ../_staging/gen_out/docs/60_week39_wp2_free_energy_labels.md docs/

# 3) 核：review venv 只读复核，必须逐字节一致
../.venv-review-20261103/Scripts/python.exe -B scripts/build_physics_completion_batch.py --check
# 期望：CHECK OK -- 89 batch files are byte-identical
```

说明：
- 辅助脚本**不传路径**时会导出全部 89 个产物（`--out ../_staging/gen_out_all`），
  那是用来整体 diff 的，**不要整批拷回**；只拷第 2 步里确认变了的。
- 在项目 `.venv`（无 scipy）里跑这个辅助脚本会得到明确指引（"用 review venv，不要往 `.venv` 装 scipy"），
  而不是裸 traceback——scipy 是懒加载的，缺它的时刻在 `build_all()` 内部，脚本已把两步一起护住。
- 2026-11-26 用这条流程重生成 5 个产物（acceptance + docs/60 + manifest + summary + labels），
  `--check` 仍报 **89 files byte-identical**；全程**没有**向 `.venv` 装任何包。

---

## 3. 硬规则（三条）

1. **不要往 `.venv` 里装 scipy**——包括 `pip install -e .[science]`。
   `.venv` 是工具链/测试环境，`science` extra 的成员不进去；本仓已因一次临时安装
   出现过"装了又没了 / 循环导入"，并使 `--check` 的结论随解释器漂移。
2. 需要 scipy 时，只有两条路：**review venv**（3.10.11 + numpy 2.2.6 + scipy 1.15.3），
   或**另建专用环境/依赖根并成对 pin**（cp310 可直接复用 `.deps-wp2`，见 §1.1；
   `.deps-wp2` 是 wp2 的仓外依赖根，不是 `.venv` 的一部分）。
   二者都**不是** `.venv` 的替代品，只是分析阶段的一次性运行环境。
3. 任何 `--check` 的结论**必须注明解释器**（3.10.11 review venv 还是 3.12.14 项目 venv）。
   浮点 repr 与依赖版本会变，不注明解释器的 `--check` 结论不可复核。

---

## 4. 已知口径缺口 A：`wp2_production_states_terminated_without_imaginary` = false（22/23）

**这不是回归，是 owner 裁决 OD-2 已定案的缺口。**

- 事实：60 条规范 wp2 生产日志**没有任何一条含 Opt 段**（t3 的 WPB0-B 实测），
  旧表里的 `opt_converged="true"` 没有日志支撑；
- 裁决：OD-2 把这 60 行定为 **NOT_VERIFIED**，因此"Opt 收敛"这项验收**必须**是 false；
- 生成器行为：`emit_wp2.py` 的闸门只认 `opt_converged_status == PASS`（legacy `true`
  折算为 `UNKNOWN`，不升级）——见 `config/qc_state_machine_v1.json`；
- 测试口径：`tests/test_physics_completion_batch.py` 的 `test_all_acceptance_rows_pass`
  改成 **白名单（只放行这一个 check_id）+ 其他任何 false 仍然失败**，并另有一条测试
  钉住白名单内容。这是"收紧到唯一已知缺口"，不是放宽。
- t14 产物里 `production_qc.csv` 的 60 行 **legacy 仍为 `true`**（历史声称不改写），
  新增列 60/60 = `UNKNOWN / DERIVED_FROM_LEGACY_CLAIM`。

**补齐路径**：若将来某腿真的执行了 Opt（有日志 + 收敛声明），该行会变成
`PASS`，验收自动转 true —— 不需要改闸门，也不需要动白名单。

---

## 5. 已知口径缺口 B：`test_emit_wp2_is_idempotent` 在本机的红

该测试用 `subprocess` 调项目 venv 重打补丁，并断言生成器 sha 不变。
在本机受限进程下，**该子进程对仓库目录的写入被拒**
（`PermissionError: … build_physics_completion_batch.py.bak-wp2`），
所以测试在"能否写文件"这一步就红了，**与生成器幂等性无关**。

人工证伪/证实（2026-11-26 实测）：

```bash
./.venv/Scripts/python.exe -X utf8 scripts/production/ingest/emit_wp2.py   # 成功
# 生成器 sha 前 = 7bc231a712cb3a9c…，再跑一次后 = 7bc231a712cb3a9c…（幂等成立）
```

**不因此改测试断言**（Lead 2026-11-26 明确）。
**原则：不为环境限制放宽断言。** 一旦为"本机跑不了"而放宽某条测试，它以后就再也
发现不了真问题——环境问题应该记在环境限制里，而不是换算成测试口径的让步。

---

## 6. 相关文件

| 主题 | 位置 |
|---|---|
| Opt 三态状态机（单一真源） | `config/qc_state_machine_v1.json` |
| QC 实现 | `scripts/production/validation/opt_converged_qc.py` |
| 验收表与 docs/60 的验收行 | `outputs/week39/wp2_acceptance.csv`、`docs/60_week39_wp2_free_energy_labels.md` |
| 白名单与测试 | `tests/test_physics_completion_batch.py` |
| 生成器环境的 `--check` | `scripts/build_physics_completion_batch.py --check`（用 review venv） |

---

## 7. 本轮**不做**的事（留给后续）

1. **为批生成器做仓内可重建的 bootstrap**（像 `scripts/bootstrap_wp2_env.ps1` 那样：
   固定 cp310 解释器 + 成对 pin 的 numpy/scipy 依赖根，落到**仓外**并由清单声明
   `dependency_root_outside_repo=true`）。本轮只把口径写清，不做引导脚本。
2. **不**把 `.deps-wp2` 挪进仓库、也**不**让它成为 `.venv` 的一部分（它是 wp2 的依赖根）。
3. **不**为了"消除 `test_emit_wp2_is_idempotent` 的红"而改动该测试（见 §5）。

---

## 8. 外部权威文档（不在 git 内，用哈希钉住）

本项目的既成约定是：**权威文档在 workspace，代码与产物在嵌套 git 仓库**。
`核心文件/` 不在任何 git 仓库里（工作区根不是仓库；t1 的 v2.1 方案文档同样如此）。
因此对这些文档**不做镜像**——镜像会制造一份必然漂移的副本——而是**哈希钉住的指针**：

> **不入库是设计选择**；`sha256` 用于**漂移检测**：下次引用前重算一次，与下表不同就说明文档改过。

| 文档（workspace 相对路径） | 字节 | 该时刻 `sha256`（2026-11-26） |
|---|---:|---|
| `核心文件/WPB5-独立不确定性与主动学习-报告-v1.md` | 25,562 | `0c283e9087f744d313fd6d8e5afd56305f86c2d685a82302af312d90161ad355` |
| `核心文件/ranking-electrolyte-materials-v2.1.md` | 10,337 | `84c4a554432ca39ae660b546208dd30d6f0525ec264fa0c0bc3d7ca4dccfa56c` |
| `核心文件/电解液排序稳定性-综合核心方案-v3.0.md` | 60,798 | `61b6938e33d3aad32a098b48ef2125ba70e6699f8cdae89ae4be5f53984598e6` |
| `核心文件/ranking-electrolyte-materials-v2.md`（v2 框架，v2.1 的前身） | 54,147 | `e55c1b07a127ef7d0bb2f25302ac39f0640f24f45c0547bb482a63b1f4f17c0e` |

**漂移检查（引用前跑一次）**：

```bash
cd ../核心文件
sha256sum "WPB5-独立不确定性与主动学习-报告-v1.md" ranking-electrolyte-materials-v2.1.md \
          "电解液排序稳定性-综合核心方案-v3.0.md" ranking-electrolyte-materials-v2.md
# 与上表逐行比对；不同 ⇒ 文档改过，引用时要注明"引用时刻的哈希"而不是假装没变
```

维护规则：
1. 这些文档**更新后**，本表要同步更新（属于 docs 变更，不是生成物，没有 `--check`）。
2. 引用这些文档的**代码/产物**不得只写文件名而不写哈希——至少在本页留一次哈希锚点。
3. 若将来决定把它们纳入版本控制，那是**流程变更**（另立任务），不是本页可以顺手做的事。
