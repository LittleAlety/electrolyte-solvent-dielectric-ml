# Sμ 指标定义勘误

2026-12-03，适用于 B774 离子描述符 schema v1 → v2。当前生成器为 build_ionic_descriptors/2.0.0。

v1 的 dipole_sensitivity_S_mu 实际存储 (μ_max−μ_min)/μ_mean。预注册使用的 Sμ 为 population σμ/μ_mean，即 ddof=0 的变异系数。v2 将 dipole_sensitivity_S_mu 统一为预注册公式，并新增 dipole_range_over_mean 保留此前的相对极差。

| 盐 | Sμ，σ/均值 | 相对极差，极差/均值 |
|---|---:|---:|
| BMIM BF4 | 0.0342 | 0.0784 |
| BMIM PF6 | 0.0335 | 0.0809 |
| EMIM 乙基硫酸盐 | 0.1842 | 0.4095 |

因此，旧报告中 0.41、0.08、0.08 对应相对极差。三个盐的定性构型敏感度排序保留，数值必须注明相应公式。该表覆盖三个气相试点盐，没有新增液相机制或预测增益结论。

当前 ionic_multiscale_descriptors_v77.csv 每行包含 descriptor_schema=b774.ionic_descriptors/v2。b774_summary.json 包含两个指标的公式、样本要求、metadata_columns 与迁移说明。Sμ 至少需要两个构型和正均值，全零或单构型的 Sμ 留空。极差/均值在单个正偶极构型时为 0。

已检查依赖。B779 台账生成器引用字段和敏感度排序，没有硬编码这三个数。B776 expanded_validation.py 存在旧文案 S_mu 0.41，已通知主代理改为相对极差表述。旧轮次报告保留原始历史，由本文件提供定义纠正。test_v77_contracts.py 未修改。

tests/test_b774_sensitivity_definition.py 的 7 项测试验证两种公式、零均值、单构型、非有限或负偶极拒绝，以及真实试点 CSV 与 JSON schema 一致性。与特征装配的 21 项测试合计 28 项通过，相关代码 Ruff 通过。
