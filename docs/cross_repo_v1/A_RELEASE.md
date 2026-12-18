# A_RELEASE — CROSS-REPO 1.0 (A side), contract v1.0.0

- 仓库：`LittleAlety/electrolyte-ranking-stability`（A）
- 契约：`CROSS_REPO_CONTRACT_v1.md`，版本 **1.0.0**，SHA256
  `cc4990709d5aa6f6b23bd37c324d58181f62f60e2012eba258261bfc58529942`
  （与 `核心文件/CROSS_REPO_CONTRACT_v1.md` 逐字节一致）
- 发布分支：`research/cross-repo-1a`（从 `e245f91` 建立；独立 worktree）
- 正式包：`outputs/cross_repo_v1/export/`
- 包状态：**FORMAL**（`PACKAGE_STATUS.txt`）；契约/清单/哈希见 `export/manifest.json`
  与 `A_RECEIPT.json`（发布提交后生成；清单不自哈希）
- 发布提交 SHA 与 manifest SHA256：见 `A_RECEIPT.json`（提交后单独报告）
- 阶段：A 侧只读数据包；B 侧实验观测/折/模型由 B 维护；A 未修改 B。

## 1. 包含内容

- 契约、schema（`docs/cross_repo_v1/schema/export_schema.json`）、path_map、审计报告
  （CR01–08 / CR09–18 / CR19–28）、最小合成包（`outputs/cross_repo_v1/synthetic/`，**SYNTHETIC**，
  仅契约测试，不替代正式交付）。
- 正式包 8 张表 + manifest：
  `MOLECULE_IDENTITY_MASTER`（364）、`MICROSTATES`（401）、`SOURCE_MAP`（556）、
  `COMPUTATIONAL_OBSERVATIONS`（11573）、`FEATURE_CATALOG`（70）、`FEATURE_VALUES`（11573）、
  `CONFLICTS`（100）、`QC_COUNTS`（46）。
- 覆盖分母：见 `QC_COUNTS.csv` 与 §3。

## 2. 特征族（适用任务 / 不能回答的问题 / 首次版本 / 覆盖）

| 特征族 | 数量 | 来源/首次版本 | 适用任务 | 不能回答 | 覆盖/分母 |
|---|---:|---|---|---|---|
| `core.*` | 17 | CORE239；2.1 重建（2.0 历史层） | 中性单分子气相电子描述符：ε/η 的公平特征消融、方法/几何层比较、排序 | 不是液相/氧化还原自由能；不跨方法直接比较绝对轨道能；不含 Li 配位 | 239 分子；GFN2 极化率 213/239（缺 26，全部 GFN2）；B3LYP 235/239；ORCA SP/Opt 239/239 |
| `w21.*` 中性 free（HOMO/LUMO/gap、water/thf/benz HOMO、env amp） | 7 | W21-246；2.1（B W23） | 中性分子环境响应/排序、敏感性分析；ε 特征候选（与 core 分层） | ALPB 介质参数不是实验 ε；绝对轨道/自由能不能跨层；不含盐/配合物主模型 | 218 中性单分子 × 特征；28 盐/配合物为 QC-C |
| `w21.*` Li 响应（Li HOMO/LUMO/gap、D_orb、env_amp_li） | 9 | W21-246；2.1（B W23 探针） | 合格 Li 配位响应的排序/趋势；Li 层消融（仅排序代理） | **Li 特异性 NOT_IDENTIFIABLE**；不是自由能；不是电化学窗口；不能用于盐/配合物或无效 Li 态 | 156 有效中性给体 → 155 eligible（NMA 隔离）；62 零给体 null/QC-D |
| `w21.*` IP/EA/legality（free、C1、D_IP、state_legal 等） | 13 | W21-246；2.1（B W23/W24/legality） | 仅审计/负对照；还原轴 NOT_ESTABLISHED | 不可作可靠还原/氧化标签或 Gibbs；不能跨电荷态直接与 HOMO 比 | 246 行有/部分有；全部 QC-C、eligible=false |
| `a23.*` | 8 | A23；2.0 引入、2.4 纳入正式导出 | 协议内 OR-P5 探索、配体/取代基分析；仅敏感性/探索（QC-B） | 不是中性溶剂 ε 特征；extension 无 ensemble；不外推 360；不得预测自身/派生量 | 23（12 main + 11 extension；4 A23-only 未解析；extension D_ens 构造 0） |
| `ens.*` STRICT-48 | 16（4 态 × 4 量） | STRICT-48；2.2 生产系综、2.4 导出 | 中性 M 态的构象系综分析（G_min/G_ensemble/lowering/weight_sum）；12 分子 | 48 状态≠48 分子；M_plus/LiM 是非目标电子态（QC-C）；不能代表 360 | 48 状态 / 12 分子；M 48 eligible，其余 144 QC-C |
| 目标/标签 | 0 | — | — | 实验 ε 等 target_* **不进入**本导出；B 侧自行 join 标签 | 无 |

- 主模型 eligible=true 仅 **QC-A**；QC-B 为敏感性/探索；QC-C 负对照；QC-D 缺失/失败/隔离。
- 合法 Li 特征：155 个分子 eligible；62 个零给体、1 个 NMA 冲突、4 个 A23-only 全部隔离。

## 3. 隔离与缺失（不可用于主模型）

- 身份/物理隔离：62 个 `donor_atoms=0`（60 有数值 + 2 无值；含 n-Hexane/Ethylcyclobutane
  Li Mulliken −8.13/−7.73、dissociated）、27 盐 + 1 配合物（QC-C）、NMA 互变异构冲突（2 微态）、
  4 个 A23-only 未解析结构（PS/SN/THTO/ES）、DEC/EA 0.852/2.557 外部审计值（未查明，双记录）。
- 缺失：GFN2 极化率 26/239；B3LYP 4/239（dipole+gap 各 4）；Li 值 7/246（2 零给体 + 5 非中性）；
  A23 extension D_ens/D_coord/D_coord_positive（构造零，null/QC-B）；STRICT 缺失值（若有）。
- 版本未查明：A23 23/27 列版本差异（当前 15 列；A 历史/B 副本均无）。
- 2.4 输出：在 `research/open-research-2.4@8346572` 可用（14/14 关键文件），**未并入**本次包。

## 4. Q1/Q2 结论（A 侧数据真实性）

- **维持**：360 身份并集（239/246/125）；125 重叠 InChIKey 一致；27 盐 + 1 配合物 + 4 别名 +
  1 互变异构；156 有效中性给体（155 eligible）；26/239 缺失仅为 GFN2 极化率；
  还原轴 NOT_ESTABLISHED；Li 特异性 NOT_IDENTIFIABLE；多体 NOT_IDENTIFIABLE；C2 PROVISIONAL；
  OR-P5 未确认；Repo B D04/D05 负结果保留。
- **降级/限制**：所有依赖无效 Li 特征、target ε 派生量、NMA 未解决微态、A23-only 结构、
  A23 extension D_ens 构造零、A23 23/27 列版本或 DEC/EA 0.852/2.557 归属的结论不得作为
  A 侧确定证据；2.2 的 AN/DME 水相阴离子失败解释为"输入缺 SMD + 修正后 STAB 不稳定"。
- **仍可供 B 检验**：core.*（239）、w21 中性 free（218）、w21 合法 Li（155，仅排序代理）、
  a23.* main 12（QC-B 探索）、STRICT M 12（QC-A）；B 在自有的实验标签、折与泄漏验收下判断
  是否带来信息增益。A 不主张模型增益，不把诊断增益当独立验证。

## 5. 复现命令

```bash
python -X utf8 scripts/cross_repo_v1/make_synthetic.py --out outputs/cross_repo_v1/synthetic
python -X utf8 scripts/cross_repo_v1/export.py --out outputs/cross_repo_v1/export
python -X utf8 scripts/cross_repo_v1/validate.py outputs/cross_repo_v1/export
python -X utf8 scripts/cross_repo_v1/run_audits.py
python -X utf8 -m pytest tests/cross_repo_v1 tests/test_repo_layout.py -q -p no:cacheprovider
```

- 测试：`tests/cross_repo_v1/test_contract.py`（16 项）；合法合成包通过；重复主键、孤立外键、
  单位冲突、哈希篡改、同键异构、非法 Li 泄漏、缺失插补、构造伪零、折间重叠、标签污染、
  缺失必需文件、diff 变更检测等破坏均拒绝；正式包重建/非法 Li 哨兵不变性通过。
