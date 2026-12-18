# UER v1.0 — 迁移验收与首批基础设施审计（首轮）

日期：2026-12-19。分支：`research/uer-v1.0`（base `86dd0e14`，已推送 origin）。

## 1. 可核验事实

- 远端 main HEAD 与本地一致：`86dd0e14391253a6664e24e6d645c1454cb7f4`。
- 工作区根：`E:\Claude Code\electrolyte-solvent-workspace`，12 个一级目录齐全；`configs/workspace.json` 相对路径可解析。
- 迁移记录：858,750 条（普通副本 317,528 + 归档成员 541,222），权限恢复补充 17,251 条。
- 代表性 37 项测试：37/37 通过（此前 1 项 Windows 模拟 ORCA 启动器失败在迁移后消失）。
- 历史锚点全部可定位：619844a / 23149a3 / 8346572 / eee35fc / f409f70 / dafff59 / f1fe696 / c0aecc8 / b424750。

## 2. 迁移合并缺口（已在 research/uer-v1.0 修复）

main 的迁移合并（126a6a17 / 86dd0e14）**未把以下历史分支并入 main 祖先**，仅保留在 legacy 分支与 worktree 中：

| 历史线 | 分支 head | 状态 |
|---|---|---|
| DESIGN-07 | 6b13726c (legacy/ML/design07) | 未入 main → 404ddee7 已并入 |
| DESIGN-08 | b4247507 (legacy/ML/design08) | 未入 main → 404ddee7 已并入 |
| CROSS-REPO 1.1B（含 A v1.1 导入） | bf4c1cfd (legacy/ML/research/cross-repo-1.1b) | 未入 main → 404ddee7 已并入 |
| OPEN RESEARCH 2.5 | dafff595 (legacy/HB/research/open-research-2.5) | 未入 main → 5f4ccf3c 已并入 |
| DESIGN-06 已提交输出 | 25212726 | 被 squash 删除 → f317d2e6 恢复 |

`126a6a17` 删除 3,906 个 outputs/ 文件；其中 design06 的 docs/design06 与 outputs/design06 已从 25212726 恢复。

## 3. A v1.1 正式增量

- 路径：`outputs/cross_repo_v1_1/import/a_1_1/`（manifest.json、A_RECEIPT_1_1.json、VERIFICATION.json、export/ 15 文件）。
- manifest SHA256：`ae41cdcb7a1952c453951d96387fc9970e08b0d76d6315f117571a6300ec57a7`。
- 15/15 文件字节+行数哈希逐一核验通过；A release commit `eee35fc`，父 v1.0 `23149a3`，新增 4 特征 / 24 值 / 24 观测 / 0 新身份。
- 结论：**A v1.1 正式增量已在总仓库中正确存在并可验证**；B 侧 `IMPORT_RECEIPT_1_1` 记录 READY_IMPORT_VERIFIED。H804 仍为 PARTIAL，未被宣称支持。

## 4. 字节保真修复

迁移/合并后，`.gitattributes` 的 LF 归一化把冻结清单引用的 61 个文件（design06/07/08 docs、cross_repo_v1_1 docs、design06_1 输入等）改成了 LF，导致 SHA256SUMS 与 D7_INPUT_LOCK 校验失败。已为这些目录添加 `-text` 规则并把文件字节恢复为冻结清单记录的 CRLF；`outputs/design07/blind/BLIND_STATUS.json` 的 UTC 变化已回退为原值。修复后相关 34 项测试通过，全套 119 项通过。

## 5. 仍开放 / 未解决

- CROSS-REPO 1.1A（legacy/HB/research/cross-repo-1.1a, f409f70）与 main 在 `docs/cross_repo_v1/FINAL_REPORT.md` 有 add/add 冲突（A 侧 1.0 报告 vs B 侧 1.1B 报告），未自动合并，需人工/Lead 裁决后处理。
- 130 WP 全量状态的批量推进尚未开始（本批完成基础设施）。
- 高成本计算（UER057/058/059/062/063/065 等）未授权未启动；无 HPC 新作业。
- UER119 无湿实验资源 → 将标记 BLOCKED_RESOURCE（尚未落表）。
- 本批新模型调用 1 次（本会话），新 HPC 作业 0。

## 6. 第二轮补充（CROSS-REPO 1.1A 合并与可移植性修复）

- 合并 `legacy/HB/research/cross-repo-1.1a`（d25b50cf）：恢复 A 侧 v1.0 正式包（364 母体 / 401 微态 / 11573 观测 / 70 特征 / 11573 特征值 / 100 冲突 / 47 QC）、A 侧 v1.1 正式增量包（15 文件）及 A 侧合同测试；A 侧 v1.0 `manifest.json` SHA256 = `6fde87c380aa4b4eefd667abe29c5b33c6a2e375712259d1b987376ec084acc8`，v1.1 `manifest.json` SHA256 = `ae41cdcb...`。
- 冲突裁决：`docs/cross_repo_v1/FINAL_REPORT.md` 在 A 分支（1.0 报告）与 B 分支（1.1B 报告）间 add/add。保留 B 侧 1.1B 报告在原路径（与 A 分支 SHA256SUMS 中的哈希一致），A 侧 1.0 报告存为 `docs/cross_repo_v1/A_SIDE_FINAL_REPORT.md`（字节与 A 分支相同）。
- 可移植性修复（53c5400a）：`scripts/cross_repo_v1/common.py` 的 `REPO_A`/`REPO_B` 改为 `uer.paths`（支持 `UER_A_REPO`、`UER_LEGACY_ROOT_ML` 覆盖）；A/ 源键在统一树不存在时回退到 A 导入 worktree；`build_v1_1_export.py` 去掉旧盘符硬编码；冻结基线校验改为比较 6b13726 blob 与迁移后副本（脚本仅 ROOT 解析行改写）。
- 测试：164 项通过（unified 41 + cross_repo_v1 + cross_repo_v1_1 + open_research_2_5 + design06_1/07/08 + 5 个历史代表文件）。
- 远端推送当时失败（connection reset，网络），本地 53c5400a 领先 origin/research/uer-v1.0 三个提交；后续重试。
