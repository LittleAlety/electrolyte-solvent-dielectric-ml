# 几何来源表冲突消解（t14 第 1 项）

**版本：** v1 · **日期：** 2026-11-26 · **schema：** `geometry_provenance_reconciliation/v1`
**生成脚本：** [`scripts/production/validation/build_geometry_provenance_reconciliation.py`](../../scripts/production/validation/build_geometry_provenance_reconciliation.py)

## 0. 一句话

两张表**没有数据矛盾**：它们在"是否 VeryTight"上完全一致（2↔2），分歧全部落在 58 个 TightOpt 的子类；而 **60 个位置中只有 2 个的 `geometry_sha256` 相同** —— 它们描述的是**不同的文件**（`geometry_start` 起始几何 vs 生产输出几何）。对"生产标签用的几何是什么等级"这个问题，**权威是 V3**；MAIN 回答的是另一个问题，其 11/7/8 三类各有确定原因（见 §3）。**两表不合并。**

## 1. 来源与哈希

| 文件 | sha256 |
|---|---|
| `work\evidence18_strict_closure_20261116_codex\GEOMETRY_PROVENANCE_MAIN.csv` | `9c0674e987f894a4…` |
| `work\evidence18_strict_closure_20261116_codex\GEOMETRY_PROVENANCE_MAIN_summary.json` | `8a89fdbc5bf0de2a…` |
| `work\evidence18_strict_closure_20261116_codex\GEOMETRY_PROVENANCE_V3_AUTHORITATIVE.csv` | `3929f47f93466afe…` |
| `work\evidence18_strict_closure_20261116_codex\GEOMETRY_PROVENANCE_V3_summary.json` | `0fd899e54771f165…` |

## 2. 聚合计数复核（先证明我没抄错）

| 侧 | 实测（本脚本逐行统计） | summary 自述 | 是否复现 |
|---|---|---|---|
| V3 | TightOpt 58 / VeryTightOpt 2 | TightOpt 58 / VeryTightOpt 2 | 是 |
| MAIN | NOT_RELAXED_BY_THIS_INPUT 7 / RELAXED_AT_DEFAULT_OPT 11 / RELAXED_AT_TIGHTOPT 32 / RELAXED_AT_VERYTIGHTOPT 2 / NO_INPUT_NOT_FOUND 8 | 7 / 11 / 32 / 2 / 8 | 是 |

## 3. 逐位置差异矩阵（V3 归一化等级 × MAIN 归一化等级，n=60）

| V3 \ MAIN | VERY_TIGHT | TIGHT | DEFAULT_OPT | NOT_RELAXED_BY_THIS_INPUT | PRODUCER_INPUT_NOT_FOUND | UNKNOWN |
|---|---:|---:|---:|---:|---:|---:|
| **VERY_TIGHT** | 2 | 0 | 0 | 0 | 0 | 0 |
| **TIGHT** | 0 | 32 | 11 | 7 | 8 | 0 |

归因分布（每个位置一个码）：

| reason_code | n | 说明 |
|---|---:|---|
| `AGREE_TIGHT` | 32 | 两表一致：生产几何在 wB97X-D4 TightOpt 输入下优化 |
| `MAIN_DESCRIBES_START_GEOMETRY_AT_ANOTHER_LEVEL` | 11 | MAIN 描述的是 geometry_start：起始几何由 r2SCAN-3c 的 Opt 弛豫（不同对象、不同等级）；V3 描述的生产几何是另一个文件，由 wB97X-D4 TightOpt 输入优化 |
| `MAIN_PRODUCER_INPUT_NOT_FOUND_SEARCH_SCOPE` | 8 | MAIN 在 geometry_start 旁边找不到 producer input（其搜索范围不含 superseded_numfreq/）；V3 在该目录定位到生产 Opt 输入，证明不是'生产者不存在' |
| `MAIN_PRODUCER_INPUT_DOES_NOT_REQUEST_OPT` | 7 | MAIN 找到的 producer input 不请求 Opt（AnFreq-only 或等级串里没有 Opt 关键字），所以'这条 input 没弛豫它'为真；真正弛豫它的是 V3 定位的 superseded_numfreq Opt 输入 |
| `AGREE_VERY_TIGHT` | 2 | 两表一致：生产几何在 wB97X-D4 VeryTightOpt 输入下优化 |

**证据强度（决定权威的实测数字）：**

- V3 生产几何 sha 与 AnFreq manifest 一致：**60/60**
- V3 指认的 producing Opt 输入存在且含 `Opt`+等级关键字：**60/60**
- 两表 `geometry_sha256` 相同（即同一文件）的位置：**2/60**

## 4. 权威判定

| 项 | 结论 |
|---|---|
| 权威表 | **`GEOMETRY_PROVENANCE_V3_AUTHORITATIVE.csv`** |
| 它回答的问题 | 生产标签所依据的那个几何（work/wp2prod/..._opt.xyz）是在什么 Opt 等级下优化的 |
| 不作该问题之权威 | `GEOMETRY_PROVENANCE_MAIN.csv`（它回答的是：geometry_start（起始几何）是否被它旁边记录的 producer input 弛豫、等级为何） |

判定依据（逐条可复核）：

- V3 的生产几何 sha 与 AnFreq cohort manifest 逐个一致（本脚本复核 60/60）
- V3 指认的 producing Opt 输入文件全部存在，且真的含 Opt 与 TightOpt/VeryTightOpt 关键字（本脚本复核 60/60）
- 两表的 geometry_sha256 只在 2/60 个位置相同 ⇒ 它们描述的是不同文件（起始 vs 生产），不是同一对象的两种读法
- 两表在'是否 VeryTight'上零分歧（2↔2）；58 个 TightOpt 的子类分歧由 MAIN 的对象/搜索范围解释

**什么情况下应改判：** 若出现一个既能证明生产几何与 geometry_start 是同一文件、又能给出该文件 Opt 输入的表，则以那份证据重判；在此之前不合并两表

### MAIN 三类分歧的逐位置解释

- **`GEOMETRY_RELAXED_AT_DEFAULT_OPT`**：起始几何由 r2SCAN-3c 的 Opt 弛豫（producer_level = 'r2SCAN-3c Opt Freq' / 'r2SCAN-3c Opt'）；生产几何是随后由 wB97X-D4 TightOpt 输入优化出的另一个文件
- **`GEOMETRY_NOT_RELAXED_BY_THIS_INPUT`**：找到的 producer input 是 AnFreq-only（或等级串不含 Opt），它确实没弛豫该几何；弛豫它的是 V3 定位的 superseded_numfreq Opt 输入
- **`PRODUCER_INPUT_NOT_FOUND`**：MAIN 的搜索范围是 geometry_start 旁边，未覆盖 superseded_numfreq/；V3 在该目录找到生产 Opt 输入 ⇒ 该类别是**搜索范围产物**，不是'生产者不存在'

（上表 `reason_code` 已把每个位置归到具体一类；`geometry_provenance_reconciliation_v1.json` 的 `positions[]` 里保留了每条的 V3 等级原串、MAIN verdict、producer_level、两个几何路径与 两个 sha、producing Opt 输入的路径/sha，可逐条复核。）

## 5. 残余注意事项（不得省略）

- 11 条 DEFAULT_OPT 位置的**起始**几何来自 r2SCAN-3c：生产几何本身是 wB97X-D4 TightOpt，但它的**盆地**继承自另一次弛豫；这不构成矛盾，但影响'同一起点下重优化会不会换盆地'的解读，报告里必须写明，不得当作'起点一致'
- TightOpt ≠ VeryTightOpt：无论哪张表，冻结标准（VeryTightOpt）只有 2 条腿满足；58 条按 OD-1 仍是 legacy/pilot，不追认合规
- 本结论只回答'等级归属'，不重新认证几何收敛（Opt 段缺失的结论见 WP0-B / t3）

**不合并声明：** 本文件不产生任何合并后的等级列，也不写回两张来源表；逐位置记录同时保留两边的原始字段与各自的证据哈希

## 7. 续篇：week4 日志 vs V3 的 `geometry_opt_input`（并入 t13 的 producer_opt_evidence）

完整对账在 **`config\geometry_source_attribution_v1.json`**（sha256 `ced20e41fadc0a9e…`，schema `geometry_source_attribution/v1`）；下面是摘要，数字由该文件给出、不在此重算。

| 量 | 实测 |
|---|---|
| 腿数 | 60 |
| `superseded_numfreq/` 下有 Opt 日志 | 60 |
| 该日志含收敛声明 | 60 |
| 日志末几何 == 标签几何 | 60 |
| 标签几何归属 | {'ATTRIBUTABLE': 60} |
| Opt 等级 | {'TightOpt': 58, 'VeryTightOpt': 2} |
| t13 行数 → 建议升级 | 48 → 48 |

**两阶段链：** G1 --week4 r2SCAN-3c Opt--> G2 == 腿的 geom.xyz --superseded wB97X-D4 TightOpt Opt NumFreq--> <MOL>_<STATE>_opt.xyz（标签几何）；生产 AnFreq 在标签几何上跑（59/60；TMP|LiM_plus 例外）

**这条续篇解决了两个看似互斥的问题：**

- V3 与 MAIN 的冲突：V3 说的是标签几何的生产者（superseded Opt），MAIN 说的是起点几何旁边的 producer input
- t13 的 LOG_INPUT_SOURCE_SPLIT：week4 日志是**起点几何**的生产者，不是标签几何的生产者；两者是同一链的两级

**边界不变：** 等级口径仍是 58 TightOpt + 2 VeryTightOpt（`OPT_TIER_MISMATCH` 成立，冻结的 VeryTightOpt 从未在 58 个生产位置执行）；C01 的 `BASIS_MISMATCH` 属**起点阶段**，标签几何阶段是 wB97X-D4——两级不能混成一句。

## 8. 复现与自检

```bash
cd 电解液溶剂HB-Code
./.venv/Scripts/python.exe -B scripts/production/validation/build_geometry_provenance_reconciliation.py
./.venv/Scripts/python.exe -B scripts/production/validation/build_geometry_provenance_reconciliation.py --check
```

`--check` 只读：重算 60 行对账并逐字节比对 JSON 与本文件，任一不符即非零退出。

## 9. 变更记录

| 日期 | 变更 | 影响 |
|---|---|---|
| 2026-11-26 | 初版（t14 项1） | — |
| 2026-11-26 | 并入续篇（§7 引用 `geometry_source_attribution_v1.json` 的 sha256） | 只加引用 |
| 2026-11-26 | **跨解释器量化**：续篇的 rmsd/max 量化到 6 位有效数字、`|x| < 1e-12` 钉 `0.0`；本文件与 `geometry_source_attribution_v1.{json,md}` 因此**字节变更并重生成** | 根因：numpy 2.2.6 vs 2.5.5 的 SVD/`sum` 归约差异（近简并旋转可差 ~1e-10 相对、重叠 rmsd 只有 1e-16）。判据（1e-3 / 0.05 Å）比量化细 4 个数量级 ⇒ **60 位置的差异矩阵、11/7/8 的解释、结论与计数完全不变**。拿旧哈希对不上时看这一行。 |

