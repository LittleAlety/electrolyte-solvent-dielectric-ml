# v7.7 第十四轮进展

本轮推进了非咪唑鎓构型回收、ORCA 偶极单位验收和原文介电模型复现。v7.7 最终验收仍在进行。

## 新增构型结果

预检数组 4818135 的任务 1、2 已运行，任务 3 等待账户 CPU 配额。已回收 1/12 个起点并通过源图、正常终止、优化、SCF、ORCA 6.1.1、r²SCAN-3c、电荷/多重度及原生 XYZ 核验。该结果属于 1-丁基-1-甲基吡咯烷鎓二氰胺盐的第二个起点，偶极为 14.558536526 D，极化率为 150.49114 a.u.，离子质心距为 4.9822 Å。其余 11 个起点保留在待完成分母中。

通过的是气相几何代理门槛，频率及电子态复核仍待完成。三盐频率数组 4821687 当前 9/9 等待终态。首个非咪唑鎓结果增加了一个盐身份，当前已验证的气相几何覆盖为 4 个盐、10 个起点。跨家族增益仍待完整共同队列。

## 偶极单位修复

B772 后处理器将 ORCA 的 Total Dipole Moment 三分量模长标为 Debye，实际该向量以原子单位输出。修复后保留原子单位向量，转换 Debye 向量，并优先使用日志打印的 Magnitude (Debye) 作为模长。与 9 份既有试点日志逐个 SHA256 核对后，9/9 解析模长与规范三盐表一致，最大绝对偏差为 0 D。

ORCA 6.1.1 打印值使用的旧转换因子约为 2.541798，和标准换算 2.541746473 有约 2.0e-5 相对差。单位一致性筛查允许 3e-5 相对差，保留原始打印值用于与历史证据对照。该容差仍可拒绝把原子单位数直接当 Debye 的量级错误。既有 v7.6 三盐规范表原本已使用打印的 Debye 模长。

## 原文弛豫方程修复与统计结果

核对 Nakamura 与 Shikata 的原文 p. 289 方程（3）后，复现代码改为两个 Debye 项加一个慢 Cole–Cole 项。β 只作用于第三项，第三项的 ns 时间单位转换为 ps。此前复现遗漏第三项，并把 β 用在前两项。旧实现保留为诊断列。

8 个盐、144 个实测频点中，原文模型的盐等权 MAE 为 0.348891，RMSE 为 0.451279，Bias 为 −0.252192。逐盐 RMSE 中位数为 0.372，Pearson r 中位数为 0.993。这些值更新此前基于不同方程实现得到的摘要。

相对全部三项均为 Debye 的敏感性模型，原文模型的配对 ΔMAE 为 +0.013948，正值表示原文模型误差较低。按整盐聚类的 95% 区间为 [−0.001241, 0.033300]，跨越零。按阳离子链长、阴离子分组重抽样及逐盐、逐链长、逐阴离子删除均已输出。分组重抽样时保留整组全部盐与频率点，以维持盐等权估计对象。

参数直接来自已登记的原始表，没有针对 Bennett 数据重新拟合。区间条件于这些参数和两个实验团队，涵盖 8 个咪唑鎓盐，不能据此估计未见团队或非咪唑鎓家族的迁移能力。微波窗口内实部吻合可作为描述性复核，低频机制归属还需原始低频证据。

原文定位为 DOI 10.1002/cphc.200900642，p. 289，Eq. (3)。本轮核对载体为已登记的原文索引镜像。

[原文 DOI](https://doi.org/10.1002/cphc.200900642) · [原文索引镜像](https://www.academia.edu/13880512/Systematic_Dielectric_and_NMR_Study_of_the_Ionic_Liquid_1_Alkyl_3_Methyl_Imidazolium)

## 复现入口

- scripts/b772_multiconformer_orca/collect_preflight.py
- scripts/b772_multiconformer_orca/audit_parser_units.py
- scripts/b775_dielectric_spectra/model_vs_measured.py
- scripts/b775_dielectric_spectra/cluster_spectral_validation.py

保留三类逐项产物，即 preflight/acceptance.json 的构型分母、dipole_parser_unit_audit.csv 的原生日志核对，以及 equation3_per_salt_metrics.csv、equation3_leave_group_out.csv、equation3_cluster_summary.json 的频谱统计。
