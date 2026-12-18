# CROSS-REPO 1.0 — A 侧最终报告

- 日期：2026-12-18
- 仓库/分支：`LittleAlety/electrolyte-ranking-stability` / `research/cross-repo-1a`
- 基准：A `e245f91`（2.3 最终；`research/open-research-2.4` 最终提交 `8346572` 已另行核验）
- 契约：v1.0.0，SHA256 `cc4990709d5aa6f6b23bd37c324d58181f62f60e2012eba258261bfc58529942`
- 正式包：`outputs/cross_repo_v1/export/`（FORMAL）
- 发布数据提交：`23149a307be304539b5921cf008c8077bfa94a62`（manifest SHA256
  `6fde87c380aa4b4eefd667abe29c5b33c6a2e375712259d1b987376ec084acc8`）
- 回执：`docs/cross_repo_v1/A_RECEIPT.json`（提交后报告；清单不自哈希）
- 测试：`tests/cross_repo_v1/test_contract.py` 16 项 + `tests/test_repo_layout.py` 15 项，全部通过

## 1. 交付

- 契约原始字节、schema、path_map、导出/校验/diff/合成/审计命令、最小合成包（SYNTHETIC）。
- 正式只读包 8 张表（364 母体、401 微态、556 来源映射、11573 观测、70 特征、11573 特征值、
  100 冲突、46 QC 计数）+ manifest + 契约副本。
- CR01–08、CR09–18、CR19–28 审计（`docs/cross_repo_v1/CR*.md` 与 `outputs/cross_repo_v1/audits/`）。
- `A_RELEASE.md`（特征族、适用任务、不能回答的问题、首次版本、覆盖分母、Q1/Q2）、
  `A_RECEIPT.json`、`ACCEPTANCE_GATES.csv`、`state.csv`。

## 2. 验收 A1–A5

见 `ACCEPTANCE_GATES.csv`：**A1 PASS、A2 PASS、A3 PASS、A4 PASS、A5 PASS**（各项限制列在表中）。
- A1：360/360 InChIKey/往返一致；NMA 双微态隔离；盐/配合物分开；无重复；9/9 副本对账。
- A2：62 个零给体 Li 特征全 null/QC-D；负 Li 2 个隔离；非法值哨兵重建不变；中性特征保留。
- A3：21 个 constructed 零（A23 扩展）不作为测量；验证器拒绝伪零。
- A4：37 个源文件哈希、观测的 source_path/sha/方法/版本；历史几何哈希缺失如实记录。
- A5：全新路径重建字节一致；合成破坏测试全部拒绝。

## 3. 关键发现（CR 摘要）

- **证据/依赖**：A 内部 `CROSS_REPO_HANDOFF_2_1.md` 两个副本哈希不同（wp1 vs 根；B 拿到根）；
  9/9 B 副本匹配预期 A 源；A23 23/27 列版本未找到（当前 15 列）；2.4 输出 14/14 在
  `research/open-research-2.4@8346572` 可用但不并入本包。
- **身份**：239/246/125/360；364 母体 = 360 union + 4 A23-only；401 微态 = 360 基础 + 1 NMA
  + 4 A23-only + 36 STRICT 电子态；27 盐 + 1 配合物；4 别名；4 个前缀碰撞是立体/结构差异；
  STRICT-48 = 12 分子 × 4 态（不是 48 分子）。
- **合法性**：62 零给体（60 有值 + 2 无值）；156 有效中性给体 → 155 Li eligible（NMA 隔离）；
  n-Hexane/Ethylcyclobutane Li Mulliken −8.1342/−7.7309 为 dissociated（原始 xTB 输出缺失 →
  隔离、不做单一阈值诊断）；26/239 极化率缺失全部是 GFN2（ORCA SP/Opt 0）；
  DEC/EA 0.852/2.557 的归属未查明（双记录、不平均）；A23 extension D_ens 为构造零。
- **泄漏/冻结**：70 特征全部 `uses_target=false`；无 target_* 列；A23 自预测风险、ALPB 介质
  参数、IP/EA/legality 负对照均已分类；9,909 个旧值 0 个数值差异；701 个旧值因隔离规则置空。

## 4. Q1/Q2 结论

- **维持**：身份并集/重叠、盐/配合物/别名/互变异构分类、156 有效中性给体（155 eligible）、
  26/239 缺失归因、还原轴 NOT_ESTABLISHED、Li 特异性 NOT_IDENTIFIABLE、多体 NOT_IDENTIFIABLE、
  C2 PROVISIONAL、OR-P5 未确认、Repo B D04/D05 负结果。
- **降级/隔离**：任何依赖无效 Li、target 派生量、NMA 未解决微态、A23-only 结构、
  A23 扩展构造零、A23 23/27 列版本、DEC/EA 0.852/2.557 归属的结论不得作 A 侧确定证据；
  2.2 AN/DME 水相阴离子失败的解释修正为"输入缺 SMD + 修正后 STAB 不稳定"。
- **仍可供 B 检验**：core.*（239）、w21 中性 free（218）、w21 合法 Li（155，仅排序代理）、
  a23.* main 12（QC-B）、ens.* STRICT M 12（QC-A）。B 用自有实验标签/折/泄漏验收判断信息增益；
  A 不主张模型增益，不把诊断增益当独立验证。

## 5. 仍未解决 / 下一笔最值得补的信息

- 原始 Li Mulliken xTB 输出与元素索引/自旋复核（2 个 dissociated 态）；
- A23 23/27 列审计版本的来源；DEC/EA 0.852/2.557 的来源；
- 历史 CORE/W21/A23 的逐分子几何文件/哈希（当前只有 STRICT-48 有）；
- A23-only 4 个分子（PS/SN/THTO/ES）的结构与身份；
- 2.4 的极化率面板/显式壳层/DEC/AN-DME 结果作为独立特征族（需另立版本/分支合入）；
- B 侧导入后的真实覆盖、折内泄漏验收与信息增益结论（A 侧不可替代）。

## 6. 复现与导入

```bash
python -X utf8 scripts/cross_repo_v1/make_synthetic.py --out outputs/cross_repo_v1/synthetic
python -X utf8 scripts/cross_repo_v1/export.py --out outputs/cross_repo_v1/export
python -X utf8 scripts/cross_repo_v1/validate.py outputs/cross_repo_v1/export
python -X utf8 scripts/cross_repo_v1/run_audits.py
python -X utf8 -m pytest tests/cross_repo_v1 tests/test_repo_layout.py -q -p no:cacheprovider
```

B 导入时使用完整提交 `23149a3...` + manifest SHA256
`6fde87c3...` + 契约 SHA256 `cc499070...`；先验哈希，再语义校验；不得用浮动分支/未提交快照做
最终验收；A 更新后只失效受影响缓存。
