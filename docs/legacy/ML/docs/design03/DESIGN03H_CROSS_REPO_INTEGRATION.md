# DESIGN03H — Cross-repository joint research pre-check (DESIGN-03H)

- 日期：2026-12-17
- 分支：`design03`；脚本：`scripts/design03/cross_repo.py`；
  输出：`outputs/design03/{cross_repo_identity_map.csv, robust_pareto_candidates.csv,
  joint_information_requirements.csv}`。

## 1. 身份映射

- 对 `CANDIDATE_SOLVENTS.csv` 的 12 个候选建立统一身份表（InChIKey / canonical SMILES /
  名称 / CAS / 类型 / 状态 / 条件 / 不确定性来源）。
- 第一仓库（`电解液溶剂-HB`）的本地文件本轮**未找到可读的 CSV 证据**（0 个）→
  未合并任何第一仓库数值；**不计算联合加权总分**（遵循指令）。

## 2. 多目标约束（分别保留，不合并）

- 第二仓库：ε（De 实测编译）、黏度（实测）、混合设计可靠性（DESIGN-01/02）；
- 第一仓库：电化学稳定性排序 / Li+ 配位证据（本轮未读取，保留为独立来源）；
- 每项保留自己的定义、条件与不确定性；**气相热力学氧化还原指标不等同于电解液稳定窗口**。

## 3. 鲁棒 Pareto 预检

- 12 个候选中同时有 ε 与黏度的全部 12 个；按“ε 高、黏度低”的确定性支配关系给出
  `dominated_by` 计数（`robust_pareto_candidates.csv`）；
- 未做区间/概率支配（因第一仓库证据未接入）；`joint_information_requirements.csv`
  列出每个候选还缺哪些测量（ε / 黏度 / 稳定性证据）。

## 4. 诚实边界

- 仅预检；第一仓库数据未接入；未宣称发现新电解液；
- 12 个候选均为已知溶剂；无盐混合物 ≠ 电解液性能验证。
