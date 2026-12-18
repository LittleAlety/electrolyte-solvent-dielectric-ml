# CROSS-REPO 1.0｜共同数据契约 v1.0.0

适用于 LittleAlety/electrolyte-ranking-stability（A）与 LittleAlety/electrolyte-solvent-dielectric-ml（B）。两份执行指令末尾包含此文件的同字节副本。A 对电子态与计算来源负责，B 对实验观测、拆分、建模与结论负责。A 发布只读包，B 按完整提交与清单哈希导入；双方各自只改自己的仓库。

## 共同目标与版本

研究什么条件下增加微观物理信息能改变宏观预测和筛选决策。首先恢复可解释的比较，再判断信息价值。A 审计基准 e245f91cb6e9ba9f8deef6dda48ecfcd68d9a9a5，B 审计基准 6b13726cf9faa270be48edbec02a8454380bd963。B 历史 D04 f0fde1d、D05 cdf8f7e、D06 2521272、D06.1 be8bee9。启动时核实完整 SHA、远端分支、工作区、AGENTS.md 和后续修复。基准用于历史重演，不覆盖更新后的研究。分别用独立 worktree 和 research/cross-repo-1a、research/cross-repo-1b，若已有则核对后续做。禁强推、改 main、覆盖用户文件、改写历史门。按已有授权提交推送并核对远端，无权限则保存本地提交和可传递补丁。默认 CPU，禁止自动提交新 HPC、湿实验或收费任务。

## 文件与身份

统一根目录 docs/cross_repo_v1/、scripts/cross_repo_v1/、tests/cross_repo_v1/、outputs/cross_repo_v1/。若现有布局强制不同路径，保留逻辑文件名及 path_map.json。CSV 为 UTF-8、LF、英文小数点、空字段为 null，ID 作为字符串读取；布尔只允许 true/false，未知显式 null 并写原因。哈希为原始字节 SHA256；排序键、浮点输出精度、单位、软件版本冻结。禁止按名称或行号连接，禁止 Python hash()。保留原始精度，比较容差按物理量登记。每个数值列定义单位、来源、适用域和缺失语义。

A 发布 outputs/cross_repo_v1/export/，最低字段如下。首字段为主键，复合键另注明。
- MOLECULE_IDENTITY_MASTER.csv：molecule_id,standard_inchikey,parent_smiles,family,entity_type,identity_status。母体仅作索引，盐和配合物不自动去盐。
- MICROSTATES.csv：microstate_id,molecule_id,explicit_smiles,tautomer_id,formal_charge,multiplicity,stereo_status,identity_status。显式连接、质子位置、立体或电子态变化保留独立 ID。未解析标隔离。
- SOURCE_MAP.csv：source_dataset,source_record_id,molecule_id,microstate_id,match_rule,review_status,source_sha256；前两列联合唯一。实验未解析微观态可仅关联母体，不自动赋予某个计算态。
- COMPUTATIONAL_OBSERVATIONS.csv：observation_id,calc_id,microstate_id,conformer_id,geometry_sha256,method,basis,software_version,environment,property,value,unit,value_origin,qc_grade,reason,source_path,source_sha256。value_origin 区分 computed、derived、constructed、missing。历史原值可留，不能直接作为模型输入。
- FEATURE_CATALOG.csv：feature_id,definition,unit,scope,requires_li,requires_ensemble,allowed_domain,depends_on,available_before_decision,uses_target。列出多状态差分符号及完整上游依赖；依赖关系无环。
- FEATURE_VALUES.csv：feature_value_id,molecule_id,microstate_id,feature_id,context_id,value,unit,qc_grade,eligible,missing_reason,source_observation_ids。context_id 绑定几何与方法选择或完整热力学循环。多 ID 列用 JSON 数组。跨状态差分须引用全部状态，不得跨方法拼接。组合物特征另表记录双组分及方向，禁止把单体 Li 响应当成中性 AB 相互作用。
- CONFLICTS.csv：conflict_id,affected_ids,kind,evidence,disposition,owner。QC_COUNTS.csv 记录每一步单位、总数、排除原因及交集。

B 本地维护：
- EXPERIMENTAL_OBSERVATIONS.csv：obs_id,property,molecule_a,molecule_b,x_a,x_basis,T_K,pressure_Pa,frequency_Hz,phase,value,unit,uncertainty,original_doi,compilation,source_record_id,model_ready,eligibility_reason,source_sha256。纯液体 B 端留空。未知频率和静态极限分开。保留重复测量及来源链。
- FOLD_MANIFEST.csv：task_id,obs_id,group_id,outer_fold,inner_fold,split_version；内折键包含其父外折。PREDICTIONS.csv.gz 每条含 task_id,run_id,arm,model,outer_fold,seed,feature_hash,train_hash,prediction,truth,status,fallback,cost。真值在预测冻结后由评分器合并。
- IMPORT_RECEIPT.json：A 完整发布提交、manifest 哈希、契约哈希、逐文件核验、拒收原因、B 输入版本及时间。禁止使用浮动分支或未提交快照进行最终验收。

## 强制准入与验收

QC-A 为与任务匹配且证据齐全；QC-B 待判，仅敏感性；QC-C 非目标态，仅负对照；QC-D 缺失或失败。原有字段保留并提供映射。主模型仅接收 eligible=true 的 QC-A 且合法域、依赖与来源均合格。任何上游不合格必须传播至差分、绝对值、比值、交互项、AB 聚合与预计算缓存。非法值在构造派生量和插补之前置空；不存在的物理状态不得插补成合法观测。零给体仅在当前目标给体配位域外，不推出所有相互作用都不存在。中性有效特征独立保留。constructed 的系综零值不得当测量。模型端严禁使用目标本身、由目标生成的特征及测试集拟合量。

A 先提交数据包及 manifest.json，含契约版本、契约哈希、源提交、生成代码提交、环境、生成命令、文件路径、字节、行数、主键、SHA256。清单不自哈希；发布提交及清单哈希在提交后单独报告，避免自引用。B 拉取该提交到只读目录，先验哈希再做语义校验。不得用审计预期数量替代真实文件。若 A 迟到，B 可做历史复现和合成契约测试；最终跨仓库结论保留 BLOCKED_INPUT。A 更新后仅精准失效受影响的缓存，重新核验。

两边都要实现契约测试：重复主键、孤立外键、单位冲突、哈希篡改、同键异构、非法 Li 经派生泄漏、结构性缺失被插补、伪零、折间重叠及标签污染。双方各测试适用项；至少一组合成合法包应通过，破坏任一强制条件应被拒绝。将 B 发现的差异写入 RETURN_TO_A.csv，不自动改 A。A 交付不依赖 B 回执，B 验收依赖 A 冻结包。证据不足可按特征族隔离，不阻塞独立研究。

## 回接 DESIGN-08

保留原 DESIGN-08 编号。WP01–08 并入本次来源与勘误结果；WP09–20 数学边界及独立合成验证继续；WP21–28、31–32 在确认不依赖污染数据后继续；WP29–30、H804、G6 仅在相应输入通过契约、训练和泄漏验收后开放。WP33–40 的 CLI、图谱、报告按证据分层发布。模型未增益不证明信息不可能有用。诊断增益不构成独立验证。技术验收无需正面科研结果。每批写 state.csv、命令、结果、失败、下一恢复入口；不为每个 WP 单独调用模型。
