# B761 复算结果验收

对应 WHU-HPC 数组 `4714143`。以提交回执和输入清单锁定 9 个任务。回收目录以构型 ID 分组，每组放置 `job.out`、`job.xyz`，以及存在时的 `job_trj.xyz`。

```powershell
python scripts/b761_ionic_representation/validate_pair_remediation.py --results <回收目录> --output <验收目录>
```

程序核验提交清单、输入哈希和原子顺序。最终几何须有明确的优化收敛、驻点 SCF、有限驻点能量和正常结束证据。日志坐标须与原生 XYZ 一致，已回收的轨迹末帧也须一致。沿用 v7.6 的源图键距和跨离子过短接触筛查。全部 9 个构型保留在 `acceptance.json`，仅通过筛查的逐构型代理进入 `accepted_geometry_proxies.csv`。

未返回的日志计入待回收，日志不完整单独登记。当前筛查基于原子索引和距离，不能确认电子态或结合能。因只有三个盐具备本批输入，验收后先报告各盐通过数、能量与几何的构型间变化及重复构型，再判断是否有足够的按盐、按来源独立覆盖运行 M2。这批气相代理不能用于液相机制判定。
