# CROSS-REPO 1.1A 批次 A2（CR135–138，2.4 独立发布）

- 日期：2026-12-18；分支 `research/cross-repo-1.1a`；父包 v1.0 只读（`23149a3`，
  manifest `6fde87c3...`）；2.4 固定 SHA `8346572029fe95539c7c11b5160cc2e9f558d593`。
- 输出：`outputs/cross_repo_v1_1/export/`（FORMAL 增量）、
  `outputs/cross_repo_v1_1/audits/`；脚本 `scripts/cross_repo_v1_1/build_v1_1_export.py`、
  `validate_increment.py`；本批**零新量化**（2.4 已有 35 作业，不新增 HPC）。

## CR135 — 2.4 独立核验与四列判定

- 按 8346572 读取 2.4 报告/预测登记/HPC 台账/DEC 与电子束缚报告/输出索引：
  - 2.4 新 ORCA 作业 **35**（33 ok，2 failed）；累计台账 **178** 行、**174** ok；
    baseline 2.2+2.3 = 143/141；35 = 33+2（wp2450 的 AN/DME 失败）。
  - 2.4 提交输出索引 38 个文件（`TWO_POINT_FOUR_OUTPUT_INDEX.csv`）：2 个 2.4 极化学表格
    （allowed_feature）、8 个离子/显式/阴离子/DEC/场文件（forbidden_training）、28 个 QC 证据。
- **四列独立判定**（`TWO_POINT_FOUR_VERDICTS.csv`，逐 35 作业）：
  - 正常退出：**33 true / 2 false**（AN/DME 水相阴离子）；
  - 数值收敛：**35/35 true**（失败的两个也 SCF 收敛）；
  - 波函数稳定性：**32 not_assessed**（未跑 STAB，不得把 SCF 收敛当稳定）、
    **1 stable**（DMC SMD 水相阴离子）、**2 unstable**（AN/DME 5/5）；
  - 目标物理态：**20 LEGAL_TARGET_STATE**（polar 12 + 3D field 7 + capability 1）、
    **8 NOT_TARGET**（K⁺ 4 + 显式水壳层 4）、**5 PROVISIONAL**（DEC 4 + DMC 阴离子 1）、
    **2 ILLEGAL**（AN/DME）。
  - 每条链接 job_out 路径 + SHA256；结论不把"正常退出"当"物理合法"。
- 2.4 的关键边界：DEC r2SCAN vs wB97X；AN/DME 不稳定；DMC EA +0.741 eV；显式水壳层；
  深芯闭合是会计恒等式非机制证明。逐项见下。

## CR136 — DEC / AN-DME / DMC / 显式壳层 / 深芯闭合

- **DEC**：r2SCAN-3c 从 −61.36 cm⁻¹ 鞍点 ±0.30 Å 位移后两侧收敛到同一局部极小
  （0 虚频）；但该结构在 wB97X-D4/def2-TZVPD SMD(MeCN) 单点能上比鞍点 **高 +0.0186 eV**
  → 不能据此断言高层级势能面的极小点；C2 仍 PROVISIONAL；DEC 仍 MISSING_STATE。
- **AN/DME 阴离子**：正确 SMD(water)+STAB 下 SCF 收敛但 STAB 5/5 不稳定 → 无合法阴离子态。
- **DMC 阴离子**：SMD 水相 STAB stable，EA ≈ +0.741 eV；**只属于**该模型
  （wB97X-D4/ma-def2-TZVPP、SMD(water)、2.2 冻结几何、垂直 dSCF，非绝热/非显式），
  还原轴仍 NOT_ESTABLISHED。
- **显式水壳层**：Li⁺·DMC/DME·(H₂O)₂（xTB 几何 + r2SCAN-3c gas/water，4 SP）；
  轨道定义/参考依赖、有限样本（2 分子）、单局部极小；不能把水合 Li 团簇映射成无盐纯液
  体单体（`TWO_POINT_FOUR_SPLIT.csv`）。
- **深芯闭合**：`ΔHOMO = Δcore + Δinternal` 是会计恒等式，不是机制证明；参考定义混用已
  在 2.4 WP2402 诊断；不宣称唯一 ΔV_common。

## CR137 — 2.4 三分：QC 证据 / 允许特征 / 禁止训练

- `TWO_POINT_FOUR_SPLIT.csv`：
  - **允许分析的新特征**：仅 2.4 WP2423/2425 的 6 分子中性极化率面板（gas/water α_iso +
    各向异性比），落为 4 个 `p24.*` 特征、24 个观测/特征值（6 分子 × 2 介质 × 2 量）。
  - **禁止训练项**：K⁺ 离子配合物（wp2412）、显式水合 Li 团簇（wp2433）、AN/DME 水相阴离子
    （wp2450）、DEC LiMR⁺（wp2446）、DMC 3D 外场（wp2422）、capability 探针；均只作 QC 证据，
    不进中性无盐纯液体的特征矩阵。
  - **QC 证据**：其余 2.4 分析/报告/注册/审计输出（索引 38 文件）。
- 增量结构（`outputs/cross_repo_v1_1/export/`）：
  `FEATURE_CATALOG_DELTA.csv`（4）、`COMPUTATIONAL_OBSERVATIONS_DELTA.csv`（24）、
  `FEATURE_DELTA.csv`（24；action=KEEP、supersedes_id 空、source_commit=8346572）、
  `SOURCE_MAP_DELTA.csv`（12）、身份/微态/冲突增量表 header-only（无新身份）、
  `CONTEXT_SELECTION.csv`（11,597 = v1.0 11,573 + 24；KEEP 6,999 / REVIEW 131 / EXCLUDE 4,467）、
  `QC_EXCLUSIONS.csv`（4,598）、`CORE_PROVENANCE.csv`（17）、`COVERAGE.csv`（74）、
  `QC_COUNTS_DELTA.csv`、`RELEASE_NOTES.md`、manifest。
- 测试（`tests/cross_repo_v1_1/test_increment.py`，12 项）：
  重复主键、非解析微态、跨环境 Li 态误并、伪零、故障传播（requires_li）、父哈希篡改、
  单位错误、目标泄漏、干净目录重建、审计四列判定、2.4 三分、父包未改——全部通过。
- 2.4 极化的 gas α_iso 与 `core.orca_sp_polarizability_au` 是两次独立 ORCA 运行
  （DMC 46.80449 vs 46.80291 a.u.），保留为不同 context，不覆盖/不平均。

## CR138 — 发布与回执

- 正式增量：`outputs/cross_repo_v1_1/export/`（manifest、16 文件、父清单 SHA、源提交 8346572、
  生成器提交 = 本分支构建时 HEAD；`PACKAGE_STATUS=FORMAL`）。
- 发布数据提交与 manifest SHA 在提交后写入 `docs/cross_repo_v1_1/A_RECEIPT_1_1.json`
  （清单不自哈希）；回执含：完整发布 SHA、父版本 23149a3、manifest SHA、特征新增 4/撤销 0/
  隔离 4,598、影响 B 的身份（无新身份）、执行命令。
- CR139–140 由 B 执行（本任务不代 B）：B 按 v1.0 → v1.1 增量顺序导入，写
  `IMPORT_RECEIPT_1_1.json` 与 `RETURN_TO_A.csv`；三条轨道（原包重演、严格重评、加入 2.4）分开。
- 后续只依据新的物理证据发勘误版本；2.5 新结果不进入本增量。
