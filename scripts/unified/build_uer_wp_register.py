#!/usr/bin/env python3
"""Build the 130-WP UER v1.0 research register and dependency graph.

Deterministic generator.  Writes CSVs to the external workspace
(00_project_management/work_packages) and the public repo mirror
(registry/work_packages).  Inputs: none (tables embedded below; the
canonical source of titles is the UER v1.0 master prompt, section 8).
"""
from __future__ import annotations

import csv
import hashlib
import json
import os
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
WORKSPACE = Path(os.environ.get("UER_WORKSPACE_ROOT", REPO.parents[1])).resolve()

# (wp_id, title, scientific_question, theory_track)
ENTRIES = [
    # M00 历史冻结与迁移验收
    ("UER001", "核对两个旧仓库与当前总仓库的真实历史", "INFRA", "T00"),
    ("UER002", "核对本地 worktree、历史 refs、bundle 和归档", "INFRA", "T00"),
    ("UER003", "核对大型计算资产、轨迹、外部数据及恢复记录", "INFRA", "T00"),
    ("UER004", "验收英文工作区路径及配置迁移", "INFRA", "T00"),
    ("UER005", "完成迁移差异和恢复测试", "INFRA", "T00"),
    # M01 科研资产与依赖审计
    ("UER006", "全量文件清点", "INFRA", "T00"),
    ("UER007", "历史代码依赖图", "INFRA", "T00"),
    ("UER008", "重复科研数据识别", "INFRA", "T00"),
    ("UER009", "历史实验文献清点", "INFRA", "T00"),
    ("UER010", "量化和 MD 资产清点", "INFRA", "T00"),
    ("UER011", "历史模型与预测资产清点", "INFRA", "T00"),
    ("UER012", "已知错误影响范围追踪", "INFRA", "T00"),
    ("UER013", "建立统一资产注册入口", "INFRA", "T00"),
    # M02 统一身份与物理契约
    ("UER014", "母体分子身份统一", "Q1", "T01"),
    ("UER015", "互变异构与微态统一", "Q1", "T01"),
    ("UER016", "盐、离子、配合物身份统一", "Q1", "T01"),
    ("UER017", "构象及几何哈希统一", "Q1", "T01"),
    ("UER018", "电子态及自旋合法性", "Q1", "T01"),
    ("UER019", "计算方法与软件注册", "Q1", "T01"),
    ("UER020", "物理量单位统一", "Q1", "T01"),
    ("UER021", "实验条件与组成定义", "Q1", "T01"),
    ("UER022", "数据准入与证据等级统一", "Q1", "T01"),
    ("UER023", "科学契约独立破坏测试", "Q1", "T01"),
    # M03 统一数据基础设施
    ("UER024", "导入 CORE239、W21、A23、STRICT", "Q1", "T01"),
    ("UER025", "A v1.0 与 1.1 正式增量导入", "Q1", "T01"),
    ("UER026", "ThermoML 与其他实验数据统一", "Q1", "T01"),
    ("UER027", "ORCA、xTB、MD 结果统一", "Q1", "T01"),
    ("UER028", "冲突与隔离数据处理", "Q1", "T01"),
    ("UER029", "建立冻结面板生成器", "Q1", "T01"),
    ("UER030", "重建数据血缘与增量更新", "Q1", "T01"),
    ("UER031", "统一科研资产分类系统", "Q1", "T01"),
    # M04 历史错误修复与重新验收
    ("UER032", "Ridge 调参实际模型路径", "Q4", "T05"),
    ("UER033", "非法 Li 特征屏蔽", "Q4", "T05"),
    ("UER034", "NMA 与其他冲突身份", "Q4", "T05"),
    ("UER035", "model_ready 准入修复", "Q4", "T05"),
    ("UER036", "嵌套特征消融修复", "Q4", "T05"),
    ("UER037", "组成基准与混合规则修复", "Q4", "T05"),
    ("UER038", "导数、数值差分与误差传播", "Q4", "T05"),
    ("UER039", "聚类 bootstrap 和统计权重", "Q4", "T05"),
    ("UER040", "历史训练折及泄漏复查", "Q4", "T05"),
    ("UER041", "DESIGN04/05 重新验收", "Q4", "T05"),
    ("UER042", "DESIGN06/07/08 依赖审计", "Q4", "T05"),
    ("UER043", "历史负结果及反例总核验", "Q4", "T05"),
    # M05 统一科研软件
    ("UER044", "统一量化计算适配器", "INFRA", "T00"),
    ("UER045", "统一 MD 工作流接口", "INFRA", "T00"),
    ("UER046", "统一特征与面板接口", "INFRA", "T00"),
    ("UER047", "统一 ML 训练与评估器", "INFRA", "T00"),
    ("UER048", "统一不确定性与风险接口", "INFRA", "T00"),
    ("UER049", "HPC 作业及成本管理", "INFRA", "T00"),
    ("UER050", "全局集成测试与软件基准", "INFRA", "T00"),
    # M06 微观物理与环境响应
    ("UER051", "四种偶极矩逐方法比较", "Q1", "T01"),
    ("UER052", "极化率方法近似比较", "Q1", "T01"),
    ("UER053", "HOMO/LUMO 参考依赖", "Q1", "T01"),
    ("UER054", "gap 冗余与物理意义", "Q1", "T01"),
    ("UER055", "构象与方法差异分解", "Q1", "T03"),
    ("UER056", "计算成本与精度曲线", "Q1", "T01"),
    ("UER057", "DEC 高层级极小诊断", "Q1", "T01"),
    ("UER058", "C2/C3 系综与构象覆盖", "Q1", "T03"),
    ("UER059", "AN/DME 电子束缚诊断", "Q2", "T02"),
    ("UER060", "还原轴可靠性", "Q2", "T02"),
    ("UER061", "共同静电势移研究", "Q2", "T02"),
    ("UER062", "Li/Na/K 特异性对照", "Q2", "T02"),
    ("UER063", "连续介质与显式壳层", "Q2", "T02"),
    ("UER064", "有限场响应张量", "Q2", "T02"),
    ("UER065", "二体与三体非加和性", "Q2", "T02"),
    ("UER066", "微观预测充分性模型", "Q4", "T05"),
    # M07 液相统计物理与输运
    ("UER067", "介电响应统一物理定义", "Q3", "T04"),
    ("UER068", "Kirkwood–Fröhlich 理论复核", "Q3", "T04"),
    ("UER069", "偶极涨落及相关分解", "Q3", "T04"),
    ("UER070", "液相有效偶极与极化", "Q3", "T04"),
    ("UER071", "固定电荷 MD 历史复核", "Q3", "T04"),
    ("UER072", "极化力场能力验证", "Q3", "T04"),
    ("UER073", "代表性纯液体 MD", "Q3", "T04"),
    ("UER074", "氢键和液相结构", "Q3", "T04"),
    ("UER075", "密度、自由体积与液相关联", "Q3", "T04"),
    ("UER076", "温度依赖及热力学一致性", "Q3", "T04"),
    ("UER077", "黏度及应力涨落", "Q3", "T04"),
    ("UER078", "扩散与有限尺寸影响", "Q3", "T04"),
    ("UER079", "二元混合物介电非理想性", "Q3", "T04"),
    ("UER080", "混合物黏度与超额性质", "Q3", "T04"),
    ("UER081", "盐和离子集体响应", "Q3", "T04"),
    ("UER082", "跨尺度物理机制竞争", "Q3", "T04"),
    # M08 物理信息与机器学习
    ("UER083", "P0/P1/P2/P3/P4 面板重新对账", "Q4", "T05"),
    ("UER084", "原始实验来源图追溯", "Q4", "T05"),
    ("UER085", "结构基线与强基线比较", "Q4", "T05"),
    ("UER086", "四种偶极矩独立增量", "Q4", "T05"),
    ("UER087", "极化率与电子响应增量", "Q4", "T05"),
    ("UER088", "轨道信息与精确冗余", "Q4", "T05"),
    ("UER089", "合法配位及环境信息", "Q4", "T05"),
    ("UER090", "构象、二体及多体信息", "Q4", "T05"),
    ("UER091", "训练总体与化学家族效应", "Q4", "T05"),
    ("UER092", "模型、正则化及超参数敏感性", "Q4", "T05"),
    ("UER093", "物理信息成本—收益关系", "Q4", "T05"),
    ("UER094", "预测增益的事前识别", "Q4", "T05"),
    # M09 可信决策与逆向设计
    ("UER095", "DESIGN-08 数学边界独立审计", "Q5", "T06"),
    ("UER096", "Lipschitz、曲率及幅度约束", "Q5", "T06"),
    ("UER097", "有限观测相容性及双见证", "Q5", "T06"),
    ("UER098", "端点误差及组成误差传播", "Q5", "T06"),
    ("UER099", "H801 失败原因分解", "Q5", "T06"),
    ("UER100", "条件风险模型竞争", "Q5", "T06"),
    ("UER101", "不确定性及拒绝预测机制", "Q5", "T06"),
    ("UER102", "最少实验测量理论", "Q5", "T06"),
    ("UER103", "顺序采集与实验成本", "Q5", "T06"),
    ("UER104", "纯溶剂多目标筛选", "Q5", "T06"),
    ("UER105", "二元混合物逆向设计", "Q5", "T06"),
    ("UER106", "含盐材料决策", "Q5", "T06"),
    # M10 独立与前瞻验证
    ("UER107", "原始文献来源恢复", "Q5", "T06"),
    ("UER108", "新独立纯介电数据", "Q5", "T06"),
    ("UER109", "新独立黏度与输运数据", "Q5", "T06"),
    ("UER110", "新独立混合物数据", "Q5", "T06"),
    ("UER111", "新氧化与还原实验数据", "Q5", "T06"),
    ("UER112", "CRAFT 训练重叠重新审计", "Q5", "T06"),
    ("UER113", "微观计算近似独立验证", "Q5", "T06"),
    ("UER114", "环境响应独立验证", "Q5", "T06"),
    ("UER115", "液相物理独立验证", "Q5", "T06"),
    ("UER116", "ML 盲测及外部泛化", "Q5", "T06"),
    ("UER117", "最少实验策略前瞻设计", "Q5", "T06"),
    ("UER118", "候选材料预注册", "Q5", "T06"),
    ("UER119", "湿实验或外部真实前瞻核验", "Q5", "T06"),
    ("UER120", "独立科学审计", "Q5", "T06"),
    # M11 理论整合与论文体系
    ("UER121", "Q1 微观充分性理论整合", "Q1", "T01"),
    ("UER122", "Q2 环境响应理论整合", "Q2", "T02"),
    ("UER123", "Q3 液相集体响应理论", "Q3", "T04"),
    ("UER124", "Q4 物理信息价值理论", "Q4", "T05"),
    ("UER125", "Q5 可信决策理论", "Q5", "T06"),
    ("UER126", "跨理论竞争与统一条件", "Q5", "T06"),
    ("UER127", "原创性及文献对照", "INFRA", "T00"),
    ("UER128", "论文图表和可复现材料", "INFRA", "T00"),
    ("UER129", "UER v1.0 最终独立审计", "INFRA", "T00"),
    ("UER130", "下一阶段开放研究计划", "INFRA", "T00"),
]

MODULE_OF = {}
for i, (wp, *_rest) in enumerate(ENTRIES):
    n = int(wp[3:])
    if n <= 5:
        MODULE_OF[wp] = "M00"
    elif n <= 13:
        MODULE_OF[wp] = "M01"
    elif n <= 23:
        MODULE_OF[wp] = "M02"
    elif n <= 31:
        MODULE_OF[wp] = "M03"
    elif n <= 43:
        MODULE_OF[wp] = "M04"
    elif n <= 50:
        MODULE_OF[wp] = "M05"
    elif n <= 66:
        MODULE_OF[wp] = "M06"
    elif n <= 82:
        MODULE_OF[wp] = "M07"
    elif n <= 94:
        MODULE_OF[wp] = "M08"
    elif n <= 106:
        MODULE_OF[wp] = "M09"
    elif n <= 120:
        MODULE_OF[wp] = "M10"
    else:
        MODULE_OF[wp] = "M11"

MODULE_FIRST_DEP = {
    "M01": "UER005", "M02": "UER013", "M03": "UER023", "M04": "UER031",
    "M05": "UER043", "M06": "UER050", "M07": "UER050", "M08": "UER031",
    "M09": "UER094", "M10": "UER106", "M11": "UER120",
}
EXTRA_DEPS = {
    "UER030": ["UER024", "UER025", "UER026", "UER027"],
    "UER031": ["UER030"],
    "UER083": ["UER031"],
    "UER095": ["UER094"],
    "UER107": ["UER031"],
    "UER121": ["UER120", "UER050"],
    "UER122": ["UER120", "UER050"],
    "UER123": ["UER120", "UER045"],
    "UER124": ["UER120", "UER047"],
    "UER125": ["UER120", "UER048"],
    "UER126": ["UER121", "UER122", "UER123", "UER124", "UER125"],
    "UER129": ["UER120", "UER121", "UER122", "UER123", "UER124", "UER125"],
    "UER130": ["UER129"],
}

OWNER_BY_MODULE = {
    "M00": "Agent-A", "M01": "Agent-A", "M02": "Agent-B", "M03": "Agent-B",
    "M04": "Agent-B", "M05": "Agent-A", "M06": "Agent-C", "M07": "Agent-D",
    "M08": "Agent-E", "M09": "Agent-E", "M10": "Agent-F", "M11": "Lead",
}

HIGH_COST = {"UER057", "UER058", "UER059", "UER062", "UER063", "UER065",
             "UER073", "UER077", "UER078", "UER079", "UER081", "UER114",
             "UER115", "UER119"}
NO_NEW_COMPUTE_ALGORITHM = {
    "M00": "审计与清单脚本：读取既有台账/refs/哈希，不重算科学结果",
    "M01": "静态清点与索引脚本；对既有文件做哈希与去重分析",
    "M02": "身份/契约实现 + 破坏性输入测试",
    "M03": "导入与面板生成脚本；只读既有历史资产",
    "M04": "修实现并重跑既有统计流程（确定性种子）",
    "M05": "适配器与集成测试（复用既有算法实现）",
    "M06": "先做零新计算分析；仅资源核验通过后新增高成本计算",
    "M07": "先做零新计算分析；新增 MD 须资源与信息价值核验",
    "M08": "冻结面板上的消融/置换/重采样统计（确定性种子）",
    "M09": "数学推导 + 既有预测/面板的验证分析",
    "M10": "独立数据检索与冻结验证；无数据时记录 NOT_TESTED",
    "M11": "理论整合与证据复核；只引用已注册资产",
}


def build():
    rows = []
    deps_rows = []
    wps = [e[0] for e in ENTRIES]
    assert len(wps) == 130 and wps[0] == "UER001" and wps[-1] == "UER130"
    for (wp, title, q, track) in ENTRIES:
        mod = MODULE_OF[wp]
        deps = []
        if wp != wps[0] and wp != "UER001":
            idx = wps.index(wp)
            if MODULE_FIRST_DEP.get(mod) and wp == [e[0] for e in ENTRIES if MODULE_OF[e[0]] == mod][0]:
                deps.append(MODULE_FIRST_DEP[mod])
            else:
                deps.append(wps[idx - 1])
        for d in EXTRA_DEPS.get(wp, []):
            if d not in deps:
                deps.append(d)
        deps_rows.append({"wp_id": wp, "depends_on": ";".join(deps),
                          "module": mod})
        high = wp in HIGH_COST
        rows.append({
            "wp_id": wp, "title": title, "module": mod,
            "scientific_question": q, "theory_track": track,
            "why_needed": f"{mod} 工作包：{title}（UER v1.0 总表第 8 节）",
            "owner": OWNER_BY_MODULE[mod],
            "dependencies": ";".join(deps),
            "input_asset_ids": "",
            "expected_output_types": "audit_report;registry_table;evidence",
            "algorithm": NO_NEW_COMPUTE_ALGORITHM[mod] if not high else
                         "先做零新计算可行性分析；资源核验通过后才新增高成本计算",
            "physical_assumptions": "",
            "statistical_protocol": "预注册后确定性复跑；保存失败原因与随机种子",
            "preregistration_required": "true" if mod in ("M06", "M07", "M08", "M09", "M10", "M11") else "false",
            "acceptance_criteria": f"交付物可核对：{title}；失败时记录 BLOCKED/NOT_TESTED 原因",
            "required_tests": "tests/unified",
            "expected_compute_cost": "new_compute_requires_approval" if high else "zero_new_compute",
            "model_call_budget": 0,
            "fallback": "记录阻塞原因并可切换到其他可执行 WP",
            "status": "pending",
            "evidence_ids": "",
            "output_asset_ids": "",
            "commit_sha": "",
        })
    return rows, deps_rows


def write_csv(path: Path, rows, fields):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)


def main():
    rows, deps = build()
    fields = list(rows[0].keys())
    dep_fields = ["wp_id", "depends_on", "module"]
    ext = WORKSPACE / "00_project_management" / "work_packages"
    rep = REPO / "registry" / "work_packages"
    for base in (ext, rep):
        write_csv(base / "WORK_PACKAGE_REGISTER.csv", rows, fields)
        write_csv(base / "WP_DEPENDENCIES.csv", deps, dep_fields)
    # manifest
    for base in (ext, rep):
        digest = {}
        for name in ("WORK_PACKAGE_REGISTER.csv", "WP_DEPENDENCIES.csv"):
            digest[name] = hashlib.sha256((base / name).read_bytes()).hexdigest()
        (base / "MANIFEST.json").write_text(
            json.dumps({"schema": "uer.wp_register/1.0", "count": len(rows),
                        "sha256": digest}, ensure_ascii=False, indent=2) + "\n",
            encoding="utf-8")
    print(f"wrote {len(rows)} WPs, {len(deps)} dependency rows to {ext}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
