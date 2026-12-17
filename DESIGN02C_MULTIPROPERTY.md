# DESIGN-02C — Multi-property (ε + viscosity) design on independent systems with both properties

- 日期：2026-12-17
- 数据：`outputs/design02/binary_viscosity_candidates.csv`（全归档二元混合黏度扫描：
  **111,664 行 / 2,114 对 / 786 DOI**）与 DESIGN-01 独立测试集（介电）在
  **同一 DOI/pair/T/x** 上的交集。
- 结果：**只有 7 个体系（3 个 DOI）、49 个匹配点**同时具有 ε 与黏度（同一温度、同一组成）。
  - 这 7 个体系来自：`10.1016/j.jct.2010.10.016`（硝基甲烷+2-丁氧基乙醇 / +2-乙氧基乙醇）、
    `10.1016/j.jct.2014.09.015`（烷烃+exo-四氢二环戊二烯 4 对）、
    `10.1016/j.tca.2016.03.002`（甲醇+1-丁胺）。
  - 其中 5 对是 aprotic（ε 范围 1.9–2.2，对比度很小），2 对含醇/胺（protic）。
- 方法：ε 用 Lichtenecker（实测端点），黏度用 log-linear（Arrhenius，实测端点）；
  设计任务：ε 目标区间（半宽 max(0.5, 5%)）与黏度上限（中位实测黏度），在满足黏度约束的
  组成中选最接近 ε 目标的 x；查实测曲线判断命中。

## 1. 结果（21 个设计任务）

| 指标 | 值 |
|---|---:|
| ε 命中率 | 0.571（12/21）|
| 黏度命中率 | 0.095（2/21）|
| **两约束同时命中** | **0.095（2/21）** |

- 失败主要来自**黏度预测**：log-linear 端点规则对黏度的预测误差大（黏度随组成变化强
  非线性/氢键效应），而 ε 在 5 个低对比度 aprotic 体系上几乎都命中（1.9–2.2）。
- 只有 `HDGQICNBXPAKLR...`（2,4-二甲基己烷 + exo-THDCPD）和
  `LAIUFBWHERIJIH...`（3-甲基庚烷 + exo-THDCPD）在 x*=0.7 两个约束同时命中。

## 2. 诚实边界

- 同时有 ε 和黏度数据的独立体系**只有 7 个**（49 点），样本很小；
- 黏度是 Pa·s（部分文献为运动黏度 m²/s，已按 prop_name 保留、未换算）；
- 5 个 aprotic 体系的 ε 对比度只有 1.9–2.2（近乎无 ε 设计空间）；
- 设计目标由实测曲线分位数构造；无新实验；
- 该结果说明：**多物性设计的主要瓶颈从 ε 转向黏度**（当 ε 目标容易满足时），
  但 7 个体系的结论不能外推为普适规律。

## 3. 产出

- `scripts/design02/{scan_binary_viscosity.py, multiproperty_design.py}`
- `outputs/design02/{binary_viscosity_candidates.csv, binary_viscosity_scan.json,
  multiproperty_design.json, multiproperty_systems.csv}`
