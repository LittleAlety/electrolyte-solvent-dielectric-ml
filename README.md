# 电解液溶剂多尺度统一仓库

统一远程仓库：[LittleAlety/electrolyte-solvent-multiscale](https://github.com/LittleAlety/electrolyte-solvent-multiscale)。

`src/uer` 提供统一资产路径解析和延迟加载入口。`src/electrolyte_ml`、`src/electrolyte_ranking` 保留两套原始科研实现及导入名称。算法接口的进一步重构需要逐模块复验，迁移本身不替代科学验收。

大型数据、文献、计算输出、会话、论文交付和现场归档位于外层统一工作区，通过 `configs/workspace.json` 解析。设置 `UER_WORKSPACE_ROOT` 可覆盖工作区位置。原始环境定义保存在 `environments/ML`、`environments/HB`；统一运行环境位于外层 `99_本机环境与临时工作/environments/unified`。

```python
from uer.paths import asset_path
from uer.backends import load
data_root = asset_path('data')
orca = load('quantum.orca')
```

原脚本和测试分别位于 `scripts/ML`、`scripts/HB`、`tests/ML`、`tests/HB`。需要旧仓库相对布局的入口在外层 `05_代码与工作流/worktrees`，保留各工作树的 HEAD 和原始暂存状态。请通过统一环境运行；旧脚本中的外部服务器路径仍需对应服务器存在。

历史引用分别保存在 `refs/archive/ML/*`、`refs/archive/HB/*`，同名分支和标签不会互相覆盖。迁移工作树使用 `legacy/ML/*`、`legacy/HB/*` 分支。历史 Git SHA、冻结包和原始结论不因目录迁移而改写。

完整路径映射、SHA256、压缩包成员校验、代码路径变更和恢复材料见外层 `90_历史归档与迁移`。隔离区中的旧数据不自动获得新的准入状态；历史文献许可和私有软件限制继续适用。本地合并不自动发布这些资产。

运行统一入口测试：

```powershell
python -m unittest discover -s tests/unified
```

