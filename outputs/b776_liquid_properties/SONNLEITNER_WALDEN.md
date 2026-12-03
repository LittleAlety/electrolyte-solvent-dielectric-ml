# B776 同盐温度序列的 Walden 检验

Sonnleitner 表 3.1 共有 52 条物性观测，来自同一实验来源簇（10.1021/jp502935t）。按盐、实验及原报温度精确匹配密度、动力黏度与电导率。26 个盐–温度组合全部列入 sonnleitner_walden.csv，缺项逐一标明。相同实验的论文与学位论文载体只计一次。

| 盐 | 温度数 | 三项齐全 | 缺项 |
|---|---:|---:|---|
| 硝酸乙铵（ethylammonium nitrate，EAN） | 14 | 6 | 8 个温度缺密度，其中 1 个同时缺黏度 |
| 硝酸丙铵（propylammonium nitrate，PAN） | 12 | 0 | 12 个温度均缺电导率 |

EAN 的 6 个配对温度为 288.15–338.15 K，间隔 10 K。以 SI 单位计算摩尔电导率 Λ = κM/ρ，并对 ln Λ 与 ln(1/η) 作等权最小二乘拟合。斜率为 0.885725，逐温度删除后的斜率范围为 0.858472–0.902348。该范围只描述单点影响。六点共享实验来源，无法估计跨来源不确定性。

证据等级为 EXPLORATORY。观察量是 EAN 在这段温区内的输运耦合。PAN 缺少同表配对，无法估计指数。该分析没有新增静态介电标签或独立来源，禁止将斜率解释为自由离子比例。

复现命令为 `python scripts/b776_liquid_properties/sonnleitner_walden.py`。原表定位、PDF 哈希、误差类型及原始单位保存在 [逐单元格数据](../b771_independent_data/sonnleitner_table31_liquid_properties.csv)。
