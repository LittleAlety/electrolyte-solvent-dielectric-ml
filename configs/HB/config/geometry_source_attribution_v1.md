# 几何来源归属对账（t14 第 1 项续篇，并入 t13 producer_opt_evidence）

**版本：** v1 · **日期：** 2026-11-26 · **schema：** `geometry_source_attribution/v1`
**生成脚本：** [`scripts/production/validation/build_geometry_source_attribution.py`](../../scripts/production/validation/build_geometry_source_attribution.py)
**输入哈希：** `outputs\physics_completion\production\producer_opt_evidence.csv` `8da21969a00ae3b3…`

## 0. 一句话

week4 的 `<MOL>_optfreq.out` 与 V3 的 `geometry_opt_input` **不是互斥的两份来源，而是同一链条的两级**：week4（r2SCAN-3c）产出腿的**起点几何**，`superseded_numfreq/` 下的**Opt 日志**（wB97X-D4 TightOpt）产出**标签几何**。t13 的 `LOG_INPUT_SOURCE_SPLIT` 是**阶段错配**（把起点生产者当标签生产者），不是数据矛盾；t13 没覆盖 `superseded_numfreq/`，所以那 44 条被记成 PARTIAL。

## 1. 关键实测（60 腿逐条重算）

| 量 | 实测 |
|---|---|
| 腿数（排除 2 个 `_saddle_attempt1`） | **60** |
| `superseded_numfreq/` 下有 Opt 日志 | **60** |
| 该日志含 `THE OPTIMIZATION HAS CONVERGED` | **60** |
| 日志末几何 == 标签几何（rmsd ≤ 0.05 Å） | **60** |
| 日志起始几何 == 腿的 `geom.xyz` | **60** |
| 腿的规范 AnFreq 日志起始 == `geom.xyz` | **25** |
| 腿的规范 AnFreq 日志起始 == 标签几何 | **59** |
| week4 日志末几何 == 腿起点 | **29** |
| Opt 等级分布（来自 superseded 输入关键字） | TightOpt 58、VeryTightOpt 2 |
| 协议层级 | FROZEN_STANDARD 2、LEGACY_PILOT 58 |
| 归属判定 | ATTRIBUTABLE 60 |

## 2. 三个问题的直接回答

### Q1 week4 输入几何 与 V3 的 `geometry_opt_input` 是否同一结构

**NO — 两级不同结构；且 V3 的 geometry_opt_input 目录里被引用的 geom.xyz 已不存在（inputs 与 logs 都在，起点几何文件不在）**

V3 的 `geometry_opt_input` 指向 superseded_numfreq/*.inp，其 `* xyzfile ... geom.xyz` 引用的文件在该目录**不存在**，所以不能直接与那份文件比坐标。可用替代证据是superseded Opt 日志的第一块坐标（= 该作业真正吃进去的几何）：它 60/60 腿与腿的 geom.xyz 一致；而 week4 的**输入**块与它不同（阶段不同），week4 的**末**块才等于腿的 geom.xyz（29 腿）。即：week4 产起点，superseded 产标签几何。

> 注意：V3 的 `geometry_opt_input` 是**关键字记录**，其 `* xyzfile ... geom.xyz` 指向的文件在`superseded_numfreq/` 里**已不存在**（60 腿的该文件都不在）。所以坐标级比对只能用superseded 日志的第一块（该作业真正读入的几何）代替，不能直接比那个缺失的文件——这点必须写清，否则等于用文件名冒充结构比较。

### Q2 哪一份是「该腿实际使用的几何」

**标签几何 = superseded_numfreq Opt 日志的末几何（逐坐标验证），week4 只产起点**

superseded 末几何 == 标签几何 60/60 腿；其起始 == 腿起点 60/60；两级链条：G1 --week4(r2SCAN-3c)--> geom.xyz --superseded(wB97X-D4 TightOpt)--> label

双向比对的意义：`superseded 末 == 标签`（终点对上）**并且** `superseded 起始 == 腿起点`（起点对上），两端都闭合才叫「这条日志产出了这条腿的几何」；只有一端不算。

### Q3 44 条 PARTIAL 里有多少能升级

| 项 | 值 |
|---|---|
| t13 行数 | 48 |
| 本脚本建议升级为「标签几何可归属」 | **48** |

凡 superseded 末几何与标签几何一致且日志含收敛声明者，其**标签几何**可归属到一份真实 Opt 日志；但 t13 的 `attributable` 语义若指'该腿几何的生产者日志'，则升级的是这条归属；若指'协议合规'，则仍需 OPT_TIER_MISMATCH 记录

**必须一并保留的两条**（不因升级而消失）：

- OPT_TIER_MISMATCH（TightOpt ≠ 冻结 VeryTightOpt）
- C01 的起点几何仍来自 r2SCAN-3c（BASIS_MISMATCH 属起点阶段）

## 3. 逐腿结果（60 行，机器可读版在 JSON 的 `legs[]`）

| leg | superseded 末 vs 标签 | superseded 起 vs 起点 | 规范AnFreq起 vs 起点 | week4末 vs 起点 | 标签归属 |
|---|---|---|---|---|---|
| `AN|LiM_2plus` | IDENTICAL 5.4e-07 | IDENTICAL 0.0000 | DIFFERENT 0.1325 | ATOM_COUNT_MISMATCH | superseded_opt_log_verified |
| `AN|LiM_plus` | IDENTICAL 3.9e-07 | IDENTICAL 0.0000 | SAME_STRUCTURE_NUMERICAL_DIFF 0.0106 | ATOM_COUNT_MISMATCH | superseded_opt_log_verified |
| `AN|M` | IDENTICAL 3.6e-07 | IDENTICAL 0.0000 | SAME_STRUCTURE_NUMERICAL_DIFF 4.9e-03 | IDENTICAL | superseded_opt_log_verified |
| `AN|M_plus` | IDENTICAL 4.8e-07 | IDENTICAL 0.0000 | DIFFERENT 0.0792 | IDENTICAL | superseded_opt_log_verified |
| `AN|M_tzvpd` | IDENTICAL 4.2e-07 | IDENTICAL 0.0000 | SAME_STRUCTURE_NUMERICAL_DIFF 5.0e-03 | IDENTICAL | superseded_opt_log_verified |
| `DEC|LiM_2plus` | IDENTICAL 4.3e-07 | IDENTICAL 4.9e-07 | DIFFERENT 0.0894 | ELEMENT_SEQUENCE_MISMATCH | superseded_opt_log_verified |
| `DEC|LiM_plus` | IDENTICAL 4.3e-07 | IDENTICAL 4.9e-07 | DIFFERENT 0.1393 | ELEMENT_SEQUENCE_MISMATCH | superseded_opt_log_verified |
| `DEC|M` | IDENTICAL 4.6e-07 | IDENTICAL 4.8e-07 | SAME_STRUCTURE_NUMERICAL_DIFF 0.0233 | ELEMENT_SEQUENCE_MISMATCH | superseded_opt_log_verified |
| `DEC|M_plus` | IDENTICAL 4.6e-07 | IDENTICAL 4.7e-07 | DIFFERENT 0.4139 | ELEMENT_SEQUENCE_MISMATCH | superseded_opt_log_verified |
| `DEC|M_tzvpd` | IDENTICAL 4.8e-07 | IDENTICAL 4.8e-07 | SAME_STRUCTURE_NUMERICAL_DIFF 0.0237 | ELEMENT_SEQUENCE_MISMATCH | superseded_opt_log_verified |
| `DMC|LiM_2plus` | IDENTICAL 4.6e-07 | IDENTICAL 0.0000 | DIFFERENT 0.2382 | ATOM_COUNT_MISMATCH | superseded_opt_log_verified |
| `DMC|LiM_plus` | IDENTICAL 4.7e-07 | IDENTICAL 0.0000 | DIFFERENT 0.1886 | ATOM_COUNT_MISMATCH | superseded_opt_log_verified |
| `DMC|M` | IDENTICAL 4.9e-07 | IDENTICAL 0.0000 | SAME_STRUCTURE_NUMERICAL_DIFF 0.0130 | IDENTICAL | superseded_opt_log_verified |
| `DMC|M_plus` | IDENTICAL 4.2e-07 | IDENTICAL 0.0000 | DIFFERENT 0.4440 | IDENTICAL | superseded_opt_log_verified |
| `DMC|M_tzvpd` | IDENTICAL 4.5e-07 | IDENTICAL 0.0000 | SAME_STRUCTURE_NUMERICAL_DIFF 0.0143 | IDENTICAL | superseded_opt_log_verified |
| `DME|LiM_2plus` | IDENTICAL 5.2e-07 | IDENTICAL 4.9e-07 | DIFFERENT 0.2755 | ATOM_COUNT_MISMATCH | superseded_opt_log_verified |
| `DME|LiM_plus` | IDENTICAL 4.2e-07 | IDENTICAL 0.0000 | DIFFERENT 0.0968 | ATOM_COUNT_MISMATCH | superseded_opt_log_verified |
| `DME|M` | IDENTICAL 4.5e-07 | IDENTICAL 0.0000 | SAME_STRUCTURE_NUMERICAL_DIFF 0.0384 | IDENTICAL | superseded_opt_log_verified |
| `DME|M_plus` | IDENTICAL 4.1e-07 | IDENTICAL 4.6e-07 | DIFFERENT 0.1009 | DIFFERENT | superseded_opt_log_verified |
| `DME|M_tzvpd` | IDENTICAL 4.8e-07 | IDENTICAL 4.7e-07 | IDENTICAL 1.2e-04 | DIFFERENT | superseded_opt_log_verified |
| `DMSO|LiM_2plus` | IDENTICAL 4.4e-07 | IDENTICAL 0.0000 | DIFFERENT 0.2376 | ATOM_COUNT_MISMATCH | superseded_opt_log_verified |
| `DMSO|LiM_plus` | IDENTICAL 4.0e-07 | IDENTICAL 0.0000 | DIFFERENT 0.0842 | ATOM_COUNT_MISMATCH | superseded_opt_log_verified |
| `DMSO|M` | IDENTICAL 4.9e-07 | IDENTICAL 0.0000 | SAME_STRUCTURE_NUMERICAL_DIFF 0.0312 | IDENTICAL | superseded_opt_log_verified |
| `DMSO|M_plus` | IDENTICAL 4.3e-07 | IDENTICAL 0.0000 | DIFFERENT 0.1247 | IDENTICAL | superseded_opt_log_verified |
| `DMSO|M_tzvpd` | IDENTICAL 4.5e-07 | IDENTICAL 0.0000 | SAME_STRUCTURE_NUMERICAL_DIFF 0.0303 | IDENTICAL | superseded_opt_log_verified |
| `DOL|LiM_2plus` | IDENTICAL 4.3e-07 | IDENTICAL 5.1e-07 | SAME_STRUCTURE_NUMERICAL_DIFF 0.0489 | ATOM_COUNT_MISMATCH | superseded_opt_log_verified |
| `DOL|LiM_plus` | IDENTICAL 4.3e-07 | IDENTICAL 0.0000 | SAME_STRUCTURE_NUMERICAL_DIFF 0.0276 | ATOM_COUNT_MISMATCH | superseded_opt_log_verified |
| `DOL|M` | IDENTICAL 4.0e-07 | IDENTICAL 0.0000 | DIFFERENT 0.3221 | IDENTICAL | superseded_opt_log_verified |
| `DOL|M_plus` | IDENTICAL 4.8e-07 | IDENTICAL 0.0000 | DIFFERENT 0.1002 | IDENTICAL | superseded_opt_log_verified |
| `DOL|M_tzvpd` | IDENTICAL 5.0e-07 | IDENTICAL 4.6e-07 | IDENTICAL 1.0e-05 | DIFFERENT | superseded_opt_log_verified |
| `EC|LiM_2plus` | IDENTICAL 4.5e-07 | IDENTICAL 0.0000 | DIFFERENT 0.1081 | ATOM_COUNT_MISMATCH | superseded_opt_log_verified |
| `EC|LiM_plus` | IDENTICAL 4.2e-07 | IDENTICAL 0.0000 | DIFFERENT 0.2906 | ATOM_COUNT_MISMATCH | superseded_opt_log_verified |
| `EC|M` | IDENTICAL 5.0e-07 | IDENTICAL 0.0000 | DIFFERENT 0.1718 | IDENTICAL | superseded_opt_log_verified |
| `EC|M_plus` | IDENTICAL 3.8e-07 | IDENTICAL 0.0000 | DIFFERENT 0.0730 | IDENTICAL | superseded_opt_log_verified |
| `EC|M_tzvpd` | IDENTICAL 4.2e-07 | IDENTICAL 0.0000 | DIFFERENT 0.1723 | IDENTICAL | superseded_opt_log_verified |
| `EMC|LiM_2plus` | IDENTICAL 4.7e-07 | IDENTICAL 4.1e-07 | DIFFERENT 0.2368 | ATOM_COUNT_MISMATCH | superseded_opt_log_verified |
| `EMC|LiM_plus` | IDENTICAL 4.2e-07 | IDENTICAL 4.1e-07 | DIFFERENT 0.1722 | ATOM_COUNT_MISMATCH | superseded_opt_log_verified |
| `EMC|M` | IDENTICAL 5.0e-07 | IDENTICAL 0.0000 | SAME_STRUCTURE_NUMERICAL_DIFF 0.0223 | IDENTICAL | superseded_opt_log_verified |
| `EMC|M_plus` | IDENTICAL 5.2e-07 | IDENTICAL 0.0000 | DIFFERENT 0.1683 | IDENTICAL | superseded_opt_log_verified |
| `EMC|M_tzvpd` | IDENTICAL 4.0e-07 | IDENTICAL 0.0000 | SAME_STRUCTURE_NUMERICAL_DIFF 0.0242 | IDENTICAL | superseded_opt_log_verified |
| `GBL|LiM_2plus` | IDENTICAL 5.4e-07 | IDENTICAL 5.4e-07 | DIFFERENT 0.1335 | ATOM_COUNT_MISMATCH | superseded_opt_log_verified |
| `GBL|LiM_plus` | IDENTICAL 4.2e-07 | IDENTICAL 0.0000 | DIFFERENT 0.0899 | ATOM_COUNT_MISMATCH | superseded_opt_log_verified |
| `GBL|M` | IDENTICAL 4.2e-07 | IDENTICAL 0.0000 | SAME_STRUCTURE_NUMERICAL_DIFF 9.6e-03 | IDENTICAL | superseded_opt_log_verified |
| `GBL|M_plus` | IDENTICAL 4.5e-07 | IDENTICAL 0.0000 | SAME_STRUCTURE_NUMERICAL_DIFF 0.0493 | IDENTICAL | superseded_opt_log_verified |
| `GBL|M_tzvpd` | IDENTICAL 5.1e-07 | IDENTICAL 0.0000 | SAME_STRUCTURE_NUMERICAL_DIFF 9.9e-03 | IDENTICAL | superseded_opt_log_verified |
| `PC|LiM_2plus` | IDENTICAL 5.2e-07 | IDENTICAL 4.7e-07 | SAME_STRUCTURE_NUMERICAL_DIFF 0.0150 | ATOM_COUNT_MISMATCH | superseded_opt_log_verified |
| `PC|LiM_plus` | IDENTICAL 4.5e-07 | IDENTICAL 5.0e-07 | DIFFERENT 0.2567 | ATOM_COUNT_MISMATCH | superseded_opt_log_verified |
| `PC|M` | IDENTICAL 5.0e-07 | IDENTICAL 0.0000 | SAME_STRUCTURE_NUMERICAL_DIFF 0.0163 | IDENTICAL | superseded_opt_log_verified |
| `PC|M_plus` | IDENTICAL 5.3e-07 | IDENTICAL 0.0000 | DIFFERENT 0.1001 | IDENTICAL | superseded_opt_log_verified |
| `PC|M_tzvpd` | IDENTICAL 4.3e-07 | IDENTICAL 0.0000 | SAME_STRUCTURE_NUMERICAL_DIFF 0.0173 | IDENTICAL | superseded_opt_log_verified |
| `SL|LiM_2plus` | IDENTICAL 4.7e-07 | IDENTICAL 4.5e-07 | DIFFERENT 0.3469 | ATOM_COUNT_MISMATCH | superseded_opt_log_verified |
| `SL|LiM_plus` | IDENTICAL 4.6e-07 | IDENTICAL 0.0000 | SAME_STRUCTURE_NUMERICAL_DIFF 0.0420 | ATOM_COUNT_MISMATCH | superseded_opt_log_verified |
| `SL|M` | IDENTICAL 4.9e-07 | IDENTICAL 0.0000 | SAME_STRUCTURE_NUMERICAL_DIFF 0.0291 | IDENTICAL | superseded_opt_log_verified |
| `SL|M_plus` | IDENTICAL 4.2e-07 | IDENTICAL 0.0000 | DIFFERENT 0.0637 | IDENTICAL | superseded_opt_log_verified |
| `SL|M_tzvpd` | IDENTICAL 5.1e-07 | IDENTICAL 0.0000 | SAME_STRUCTURE_NUMERICAL_DIFF 0.0290 | IDENTICAL | superseded_opt_log_verified |
| `TMP|LiM_2plus` | IDENTICAL 4.7e-07 | IDENTICAL 0.0000 | DIFFERENT 0.4186 | ATOM_COUNT_MISMATCH | superseded_opt_log_verified |
| `TMP|LiM_plus` | IDENTICAL 4.5e-07 | IDENTICAL 0.0000 | DIFFERENT 1.5375 | ATOM_COUNT_MISMATCH | superseded_opt_log_verified |
| `TMP|M` | IDENTICAL 5.0e-07 | IDENTICAL 0.0000 | DIFFERENT 0.0976 | IDENTICAL | superseded_opt_log_verified |
| `TMP|M_plus` | IDENTICAL 4.8e-07 | IDENTICAL 0.0000 | DIFFERENT 0.5141 | IDENTICAL | superseded_opt_log_verified |
| `TMP|M_tzvpd` | IDENTICAL 4.6e-07 | IDENTICAL 3.7e-07 | DIFFERENT 0.0875 | DIFFERENT | superseded_opt_log_verified |

## 4. 与 t13 的逐行交叉（只给证据与建议，**不改 t13 的表**）

| record_id | t13 tier | t13 attributable | 实测标签生产者 | rmsd | 建议 |
|---|---|---|---|---|---|
| `C16|M` | RECOVERABLE_FROM_PRODUCER_LOG | yes | superseded_opt_log_verified | 3.6e-07 | UPGRADE_TO_ATTRIBUTABLE |
| `C03|M` | RECOVERABLE_FROM_PRODUCER_LOG | yes | superseded_opt_log_verified | 4.6e-07 | UPGRADE_TO_ATTRIBUTABLE |
| `C01|M` | RECOVERABLE_FROM_PRODUCER_LOG | yes | superseded_opt_log_verified | 4.9e-07 | UPGRADE_TO_ATTRIBUTABLE |
| `C08|M` | RECOVERABLE_FROM_PRODUCER_LOG | yes | superseded_opt_log_verified | 4.5e-07 | UPGRADE_TO_ATTRIBUTABLE |
| `C15|M` | RECOVERABLE_FROM_PRODUCER_LOG | yes | superseded_opt_log_verified | 4.9e-07 | UPGRADE_TO_ATTRIBUTABLE |
| `C09|M` | RECOVERABLE_FROM_PRODUCER_LOG | yes | superseded_opt_log_verified | 4.0e-07 | UPGRADE_TO_ATTRIBUTABLE |
| `C04|M` | RECOVERABLE_FROM_PRODUCER_LOG | yes | superseded_opt_log_verified | 5.0e-07 | UPGRADE_TO_ATTRIBUTABLE |
| `C02|M` | RECOVERABLE_FROM_PRODUCER_LOG | yes | superseded_opt_log_verified | 5.0e-07 | UPGRADE_TO_ATTRIBUTABLE |
| `C13|M` | RECOVERABLE_FROM_PRODUCER_LOG | yes | superseded_opt_log_verified | 4.2e-07 | UPGRADE_TO_ATTRIBUTABLE |
| `C05|M` | RECOVERABLE_FROM_PRODUCER_LOG | yes | superseded_opt_log_verified | 5.0e-07 | UPGRADE_TO_ATTRIBUTABLE |
| `C14|M` | RECOVERABLE_FROM_PRODUCER_LOG | yes | superseded_opt_log_verified | 4.9e-07 | UPGRADE_TO_ATTRIBUTABLE |
| `C17|M` | RECOVERABLE_FROM_PRODUCER_LOG | yes | superseded_opt_log_verified | 5.0e-07 | UPGRADE_TO_ATTRIBUTABLE |
| `C16|M_plus` | RECOVERABLE_FROM_PRODUCER_LOG | yes | superseded_opt_log_verified | 4.8e-07 | UPGRADE_TO_ATTRIBUTABLE |
| `C03|M_plus` | RECOVERABLE_FROM_PRODUCER_LOG | yes | superseded_opt_log_verified | 4.6e-07 | UPGRADE_TO_ATTRIBUTABLE |
| `C01|M_plus` | RECOVERABLE_FROM_PRODUCER_LOG | yes | superseded_opt_log_verified | 4.2e-07 | UPGRADE_TO_ATTRIBUTABLE |
| `C08|M_plus` | RECOVERABLE_FROM_PRODUCER_LOG | yes | superseded_opt_log_verified | 4.1e-07 | UPGRADE_TO_ATTRIBUTABLE |
| `C15|M_plus` | RECOVERABLE_FROM_PRODUCER_LOG | yes | superseded_opt_log_verified | 4.3e-07 | UPGRADE_TO_ATTRIBUTABLE |
| `C09|M_plus` | RECOVERABLE_FROM_PRODUCER_LOG | yes | superseded_opt_log_verified | 4.8e-07 | UPGRADE_TO_ATTRIBUTABLE |
| `C04|M_plus` | RECOVERABLE_FROM_PRODUCER_LOG | yes | superseded_opt_log_verified | 3.8e-07 | UPGRADE_TO_ATTRIBUTABLE |
| `C02|M_plus` | RECOVERABLE_FROM_PRODUCER_LOG | yes | superseded_opt_log_verified | 5.2e-07 | UPGRADE_TO_ATTRIBUTABLE |
| `C13|M_plus` | RECOVERABLE_FROM_PRODUCER_LOG | yes | superseded_opt_log_verified | 4.5e-07 | UPGRADE_TO_ATTRIBUTABLE |
| `C05|M_plus` | RECOVERABLE_FROM_PRODUCER_LOG | yes | superseded_opt_log_verified | 5.3e-07 | UPGRADE_TO_ATTRIBUTABLE |
| `C14|M_plus` | RECOVERABLE_FROM_PRODUCER_LOG | yes | superseded_opt_log_verified | 4.2e-07 | UPGRADE_TO_ATTRIBUTABLE |
| `C17|M_plus` | RECOVERABLE_FROM_PRODUCER_LOG | yes | superseded_opt_log_verified | 4.8e-07 | UPGRADE_TO_ATTRIBUTABLE |
| `C16|LiM_plus` | RECOVERABLE_FROM_PRODUCER_LOG | yes | superseded_opt_log_verified | 3.9e-07 | UPGRADE_TO_ATTRIBUTABLE |
| `C03|LiM_plus` | RECOVERABLE_FROM_PRODUCER_LOG | yes | superseded_opt_log_verified | 4.3e-07 | UPGRADE_TO_ATTRIBUTABLE |
| `C01|LiM_plus` | RECOVERABLE_FROM_PRODUCER_LOG | yes | superseded_opt_log_verified | 4.7e-07 | UPGRADE_TO_ATTRIBUTABLE |
| `C08|LiM_plus` | RECOVERABLE_FROM_PRODUCER_LOG | yes | superseded_opt_log_verified | 4.2e-07 | UPGRADE_TO_ATTRIBUTABLE |
| `C15|LiM_plus` | RECOVERABLE_FROM_PRODUCER_LOG | yes | superseded_opt_log_verified | 4.0e-07 | UPGRADE_TO_ATTRIBUTABLE |
| `C09|LiM_plus` | RECOVERABLE_FROM_PRODUCER_LOG | yes | superseded_opt_log_verified | 4.3e-07 | UPGRADE_TO_ATTRIBUTABLE |
| `C04|LiM_plus` | RECOVERABLE_FROM_PRODUCER_LOG | yes | superseded_opt_log_verified | 4.2e-07 | UPGRADE_TO_ATTRIBUTABLE |
| `C02|LiM_plus` | RECOVERABLE_FROM_PRODUCER_LOG | yes | superseded_opt_log_verified | 4.2e-07 | UPGRADE_TO_ATTRIBUTABLE |
| `C13|LiM_plus` | RECOVERABLE_FROM_PRODUCER_LOG | yes | superseded_opt_log_verified | 4.2e-07 | UPGRADE_TO_ATTRIBUTABLE |
| `C05|LiM_plus` | RECOVERABLE_FROM_PRODUCER_LOG | yes | superseded_opt_log_verified | 4.5e-07 | UPGRADE_TO_ATTRIBUTABLE |
| `C14|LiM_plus` | RECOVERABLE_FROM_PRODUCER_LOG | yes | superseded_opt_log_verified | 4.6e-07 | UPGRADE_TO_ATTRIBUTABLE |
| `C17|LiM_plus` | RECOVERABLE_FROM_PRODUCER_LOG | yes | superseded_opt_log_verified | 4.5e-07 | UPGRADE_TO_ATTRIBUTABLE |
| `C16|LiM_2plus` | RECOVERABLE_FROM_PRODUCER_LOG | yes | superseded_opt_log_verified | 5.4e-07 | UPGRADE_TO_ATTRIBUTABLE |
| `C03|LiM_2plus` | RECOVERABLE_FROM_PRODUCER_LOG | yes | superseded_opt_log_verified | 4.3e-07 | UPGRADE_TO_ATTRIBUTABLE |
| `C01|LiM_2plus` | RECOVERABLE_FROM_PRODUCER_LOG | yes | superseded_opt_log_verified | 4.6e-07 | UPGRADE_TO_ATTRIBUTABLE |
| `C08|LiM_2plus` | RECOVERABLE_FROM_PRODUCER_LOG | yes | superseded_opt_log_verified | 5.2e-07 | UPGRADE_TO_ATTRIBUTABLE |
| `C15|LiM_2plus` | RECOVERABLE_FROM_PRODUCER_LOG | yes | superseded_opt_log_verified | 4.4e-07 | UPGRADE_TO_ATTRIBUTABLE |
| `C09|LiM_2plus` | RECOVERABLE_FROM_PRODUCER_LOG | yes | superseded_opt_log_verified | 4.3e-07 | UPGRADE_TO_ATTRIBUTABLE |
| `C04|LiM_2plus` | RECOVERABLE_FROM_PRODUCER_LOG | yes | superseded_opt_log_verified | 4.5e-07 | UPGRADE_TO_ATTRIBUTABLE |
| `C02|LiM_2plus` | RECOVERABLE_FROM_PRODUCER_LOG | yes | superseded_opt_log_verified | 4.7e-07 | UPGRADE_TO_ATTRIBUTABLE |
| `C13|LiM_2plus` | RECOVERABLE_FROM_PRODUCER_LOG | yes | superseded_opt_log_verified | 5.4e-07 | UPGRADE_TO_ATTRIBUTABLE |
| `C05|LiM_2plus` | RECOVERABLE_FROM_PRODUCER_LOG | yes | superseded_opt_log_verified | 5.2e-07 | UPGRADE_TO_ATTRIBUTABLE |
| `C14|LiM_2plus` | RECOVERABLE_FROM_PRODUCER_LOG | yes | superseded_opt_log_verified | 4.7e-07 | UPGRADE_TO_ATTRIBUTABLE |
| `C17|LiM_2plus` | RECOVERABLE_FROM_PRODUCER_LOG | yes | superseded_opt_log_verified | 4.7e-07 | UPGRADE_TO_ATTRIBUTABLE |

## 5. 边界（不得省略）

- **TightOpt ≠ 冻结的 VeryTightOpt**：本次只把等级**读回并确认**（58 TightOpt + 2 VeryTightOpt，与 V3 一致），`OPT_TIER_MISMATCH` 依然成立；冻结的 VeryTightOpt 从未在 58 个生产位置执行。
- **C01 的起点链仍是 r2SCAN-3c**：`BASIS_MISMATCH` 属**起点阶段**（week4 产 G2）；标签几何阶段是 wB97X-D4。这两个阶段不能混为一句「几何是 r2SCAN-3c」或「几何是 wB97X-D4」。
- 本脚本**不改**任何 acceptance/label 表、不改 t13 的 CSV、不写 `work/`。
- **max|d| 的两个口径都存了**：`max_abs_delta`（逐原子欧氏距离）与 `max_abs_component`（逐笛卡尔分量，恒 ≤ 前者）。Lead 2026-11-26 复核 AN|LiM_2plus 报的 4.8e-7 / 0.2266 是**逐分量**口径，与本文档的逐原子 7.07e-7 / 0.2472 同源、同一对文件与同一个末块——不是两套数据，只是两种 max 定义。
- `superseded_numfreq/*.log` 的收敛表是**生产者日志**的证据；腿的规范 AnFreq 日志仍无 Opt 段（t3 的结论不变：腿日志本身不能自证 Opt 收敛，只能由生产者日志转述）。

## 6. 复现与自检

```bash
cd 电解液溶剂HB-Code
./.venv/Scripts/python.exe -B scripts/production/validation/build_geometry_source_attribution.py
./.venv/Scripts/python.exe -B scripts/production/validation/build_geometry_source_attribution.py --check
```

## 7. 变更记录

| 日期 | 变更 | 影响 |
|---|---|---|
| 2026-11-26 | 初版（t14 项1 续篇） | — |
| 2026-11-26 | **跨解释器量化**：rmsd/max 量化到 6 位有效数字、`|x| < 1e-12` 钉 `0.0`；本文件与 `geometry_provenance_reconciliation_v1.{json,md}` 因此**字节变更并重生成** | 根因：numpy 2.2.6 vs 2.5.5 的 SVD/`sum` 归约差异（Kabsch 旋转在近简并方向可差 ~1e-10 相对、同一几何的重叠 rmsd 只有 1e-16）。判据（1e-3 / 0.05 Å）比量化细 4 个数量级 ⇒ **结论与计数完全不变**：60/60 属、48/48 t13 升级、同一例外 `TMP|LiM_plus`。拿旧哈希对不上时看这一行。 |

