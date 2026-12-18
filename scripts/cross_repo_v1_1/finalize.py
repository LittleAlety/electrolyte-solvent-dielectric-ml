#!/usr/bin/env python
"""CR147-152 final deliverables: joint docs, release matrix, final report, SHA, state."""
from __future__ import annotations

import datetime as dt
import hashlib
import json
import shutil
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "outputs/cross_repo_v1_1"; DOC = ROOT / "docs/cross_repo_v1_1"; D8 = ROOT / "docs/design08"; D8O = ROOT / "outputs/design08"
NOW = dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def main():
    h801 = json.loads((D8O / "metrics/H801_results.json").read_text(encoding="utf-8"))
    p1 = h801["arms"]["primary_tol1"]
    receipt = json.loads((OUT / "IMPORT_RECEIPT_1_1.json").read_text(encoding="utf-8"))
    comp = pd.read_csv(DOC / "CORE_BLOCK_ABLATION.csv")
    dec = pd.read_csv(DOC / "EFFECT_DECOMPOSITION.csv")
    rob = pd.read_csv(DOC / "SOURCE_ROBUSTNESS.csv")
    # copy CSV deliverables to docs/design08 (CR152 names)
    for fn in ["EFFECT_DECOMPOSITION.csv", "CORE_BLOCK_ABLATION.csv", "SOURCE_ROBUSTNESS.csv"]:
        shutil.copyfile(DOC / fn, D8 / fn)
    release = [
        {"branch_or_wp": "WP01-WP08", "status": "DONE", "evidence": "D07_AUDIT, QUESTION_CROSSWALK, DATA_LINEAGE, D07_ERRATUM, CR_PREREGISTRATION", "note": "historical/audit; not blind"},
        {"branch_or_wp": "WP09-WP20", "status": "DONE", "evidence": "bounds.py/witnesses.py/ranking.py/acquire.py, THEORY_CHECKS 16 pass, THEOREMS_AND_ASSUMPTIONS", "note": "Lipschitz/amplitude assumptions; midpoint geometry classical; L not measured"},
        {"branch_or_wp": "WP21-WP28", "status": "PARTIAL", "evidence": "H801 FAIL; decomposition/training switch; core blocks/model sensitivity; H802-H805", "note": "no positive H801 claim; A v1.1 increment absent"},
        {"branch_or_wp": "WP29-WP30", "status": "READY_RETROSPECTIVE_IMPORT_VERIFIED", "evidence": "A v1.0 release 23149a3 manifest 6fde87c3 imported; B a_transfer; 1.1 CR-H1 NOT_ESTIMABLE", "note": "v1.1 increment BLOCKED_INPUT; no incremental cross-repo confirmation"},
        {"branch_or_wp": "WP31-WP32", "status": "QUARANTINED", "evidence": "legacy A handoff/target-derived/illegal Li contexts quarantined", "note": "use only contract-qualified v1.0/v1.1"},
        {"branch_or_wp": "H804", "status": "BLOCKED_INPUT", "evidence": "A v1.1 increment absent; 2.4 excluded from v1.0", "note": "needs CORE_PROVENANCE/CONTEXT_SELECTION/FEATURE_DELTA/QC_EXCLUSIONS/COVERAGE"},
        {"branch_or_wp": "G6", "status": "FAIL/BLOCKED", "evidence": "H801 FAIL; CR-H1 NOT_ESTIMABLE; v1.1 absent", "note": "no reliability/guarantee claim"},
        {"branch_or_wp": "WP33-WP40", "status": "DONE", "evidence": "boundary_cli, CLI demos, six figures, BOUNDARY_ATLAS, state/manifest", "note": "layered evidence grades; no calibrated probability"},
        {"branch_or_wp": "unseen source", "status": "NOT_TESTED", "evidence": "no new untouched DOI", "note": "historical replay not called blind"},
        {"branch_or_wp": "prospective/wet-lab", "status": "NOT_TESTED", "evidence": "no wet-lab", "note": "protocol frozen; no experiment"},
    ]
    pd.DataFrame(release).to_csv(D8 / "DESIGN08_RELEASE_MATRIX.csv", index=False)
    # 1.1 hypothesis/gate register
    hyp = [
        {"hypothesis": "CR-H1 strict P1 Ridge epsilon", "status": "NOT_ESTIMABLE", "evidence": "P1 n=106, combined source+identity graph 3 components, giant 104/106=98.1%; no primary fit; auxiliary DOI/scaffold descriptive", "note": "preregistration forbids switching split/panel"},
        {"hypothesis": "CR-decomposition fixed P0 OOF", "status": "DESCRIPTIVE", "evidence": f"eps delta_P0={dec.query('panel==\"P0_fixed_OOF\" and target==\"eps\"').delta_P0.iloc[0]:.3f}, delta_P4={dec.query('panel==\"P0_fixed_OOF\" and target==\"eps\"').delta_P4.iloc[0]:.3f}, delta_rest={dec.query('panel==\"P0_fixed_OOF\" and target==\"eps\"').delta_rest.iloc[0]:.3f}; P0-vs-P4 training switch flips sign", "note": "closure residual 0; not causal"},
        {"hypothesis": "CR-source robustness", "status": "PARTIAL", "evidence": "eps DOI-grouped/ scaffold/ family CIs cross 0; source_quality CI excludes 0 but effective clusters 3.4; eta mostly crosses 0", "note": "scaffold CI not cross-DOI; exchangeability untrusted"},
        {"hypothesis": "CR-core block ablation", "status": "PARTIAL", "evidence": "eps dipole block robust add -2.013; all core17 -1.723 P1 n=106; gap=lumo-homo exact; eta null; GFN2->ORCA SP -1.401 cost unknown", "note": "P1 not P0; no independent"},
        {"hypothesis": "H801", "status": "FAIL", "evidence": f"acceptance {p1['acceptance_B09']['point']*100:.2f}%; diff {p1['correct_release_diff_B09_minus_global']['point']*100:.2f}pp CI {[round(x*100,2) for x in p1['correct_release_diff_B09_minus_global']['ci95']]}pp; released failures {p1['released_failure_B09']['n_failure']}/{p1['released_failure_B09']['n_released']}; upper {p1['released_failure_B09']['one_sided_95_upper_task_CP']:.3f}", "note": "3 releases, 2 failures; baseline 0; not reliable"},
        {"hypothesis": "A v1.1 increment", "status": "BLOCKED_INPUT", "evidence": f"increment files found {receipt['v1_1_increment']['found']}, status {receipt['v1_1_increment']['status']}", "note": "v1.0 imported; 2.4 excluded"},
    ]
    pd.DataFrame(hyp).to_csv(DOC / "HYPOTHESIS_REGISTER.csv", index=False)
    gates = [
        {"gate": "CR-H1", "status": "NOT_ESTIMABLE", "evidence": "combined components giant 98.1%"},
        {"gate": "CR-decomposition", "status": "DESCRIPTIVE_PASS_CLOSURE", "evidence": "closure residual 0; P4 vs rest difference"},
        {"gate": "CR-training_population", "status": "REVERSAL", "evidence": "P4-specific -0.552 vs P0-trained on P4 test +0.004"},
        {"gate": "CR-source_robustness", "status": "FAIL_CONFIRMATORY", "evidence": "DOI/scaffold/family CIs cross 0; source_quality effective clusters 3.4"},
        {"gate": "CR-core_blocks", "status": "PARTIAL", "evidence": "dipole block only robust on eps P1; eta null"},
        {"gate": "CR-v1.1_increment", "status": "BLOCKED_INPUT", "evidence": "no increment files"},
        {"gate": "H801", "status": "FAIL", "evidence": "as above"},
        {"gate": "H803", "status": "NOT_TESTED", "evidence": "no prospective cost"},
        {"gate": "H804", "status": "BLOCKED_INPUT", "evidence": "no v1.1/2.4 features"},
        {"gate": "unseen/prospective", "status": "NOT_TESTED", "evidence": "no new source/wet-lab"},
    ]
    pd.DataFrame(gates).to_csv(DOC / "GATE_STATUS.csv", index=False)
    # final joint report
    final = f"""# CROSS-REPO 1.1B + DESIGN-08 — FINAL REPORT

- Date: {NOW}. B branch `research/cross-repo-1.1b` (base `f1fe6965742da0890543c9cf12448c92df81e88e`), design08 commit merged; A v1.0 release `23149a307be304539b5921cf008c8077bfa94a62` manifest `6fde87c380aa4b4eefd667abe29c5b33c6a2e375712259d1b987376ec084acc8`; A 1A末端 `619844a`; A 2.4 `8346572` (not in v1.0); A v1.1 increment absent -> BLOCKED_INPUT. No new blind/prospective data.

## 真实例子（普通中文）

历史 D06/D07 的 1,104 个逆向设计任务，都有纯端点和一次中点测量；模型先推荐一个组成，再看该组成的实测介电是否在目标 ±1 内。我们试图用可见信息（端点、体积比、温度、目标位置、已知网格、中点残差）学一个条件误差界，只有当误差界不超过 1 才“放行”。结果 B09 条件界只在 3 个任务放行，其中 2 个实际失败；全局常数界一个也不敢放行。因此“看起来能估误差”不等于“能在看答案前可靠放行”。

## 五行表：Q1–Q5

| 问题 | 已知 | 何时足够 | 何时失效 | 能否事前判断 | 还缺什么 |
|---|---|---|---|---|---|
| Q1 廉价→目标排序/状态身份 | A 状态/排序审计；A v1.0 契约导入通过；NMA/Li/池限制明确 | 合法状态/上下文下的排序问题 | 非法 Li、NMA、未验证 2.4、簇<10 | 部分，仅带不确定性与合法性 | 新来源、A v1.1、前瞻 |
| Q2 mean shift 与 dispersion / 排序稳定 | A 历史 18 点审计 dispersion 主导；非独立 | B09/边界可计算 | 共享分子、有限样本、2.4/新对未测 | 否 | 独立样本、配对簇功效 |
| Q3 微观→宏观预测增益 | A v1.0 core：纯 ε 主面板 +19.6/18.3% CI 排除 0；覆盖 +3.74%；η/混合物 null；固定 P0 分解 ΔP4 -1.539 / rest +0.612 | 主面板 ε 且 17 core 齐、同训练样本、同折 | 覆盖/η/混合/家族；换训练总体（P0 vs P4）使 P4 符号翻转；source+identity 图 98.1% 巨分量 -> CR-H1 NOT_ESTIMABLE | 部分，仅可见特征条件性 | A v1.1/2.4、独立盲源、前瞻 |
| Q4 学习模型能否看答案前识别失效 | H801：放行 3/1104、失败 2/3、diff 0.09pp CI [0,0.32pp]、H801 FAIL；零失败用 CP 上界，不用全零 bootstrap | 仅当有限样本 90% 条件界≤τ 且校准簇足够 | 保守 q90+尺度模型导致几乎全弃权；簇交换性不可信；基线零放行 | 只可条件性校准；无保证 | 新数据、更大校准簇、不同风险模型、A v1.1 |
| Q5 可靠决策所需信息与费用 | Lipschitz 包络/见证/LP 排序/采集理论成立；b=0 无锚点无界；中点极小极大半径 L/(12√3)（经典几何） | 有可追溯 L/幅度/噪声界与相容观测 | 新体系 L 未测；成本未测；H803 未前瞻测试 | 部分（给 L_crit/边界，不给实际保证） | 实测 L/误差分布、前瞻成本实验 |

## 三个命题分开

1. **有预测增益**：纯 ε 主面板 A v1.0 core/w21 neutral 有方向性增益（+19.6/18.3%，CI 排除 0），但覆盖仅 3.74%、η 与混合物 null、换训练总体翻转、source+identity 主拆分 NOT_ESTIMABLE；**不是普适增益，不是独立验证**。
2. **达到任务精度**：H801 任务条件误差界几乎不放行（0.27%），放行中 2/3 失败；**未达到可可靠放行的任务精度**。
3. **足以保证决定**：Lipschitz/幅度/误差假设下可给数学保证/双见证；但 L 不是从有限噪声曲线测得的，H801 只是经验校准；**不把理论保证外推为实际保证**。

## 1.1B 关键结果

- 面板：eps P0=210, P1=106 (17 core 齐，不依赖 Li/W21/A6), P2=210, P3=148, P4=87；eta P0=166, P1=114, P2=116, P3=92, P4=58；P1并非预设 123；源+身份联合图 eps P0 10 分量/巨 192、P1 3 分量/巨 104（98.1%），故 CR-H1 **NOT_ESTIMABLE**。
- 分解：固定 P0 OOF（eps）MAE 7.461→7.182，ΔP0 -0.279；ΔP4 -1.539；Δrest +0.612；closure residual 0；P4-specific 重训 Δ=-0.552；用 P0 训练在 P4 测试 Δ=+0.004（符号翻转）；η ΔP0 +0.005（null）。CR113 缺 core 回退 B0，fallback 增量严格为 0（104 行回退）；CR112 训练总体切换见上。
- 17 core 块（eps P1 n=106）：dipole add Δ -2.013 CI [-2.229,-0.542]；polarizability -0.019 CI 跨 0；frontier +0.101 CI [0.002,0.988]；gap +0.075 跨 0；all core17 -1.723 CI [-1.933,-0.273]；eta 全弱；gap− (lumo−homo) 最大差 1.8e-15（精确线性冗余）；GFN2→+ORCA SP Δ -1.401 CI [-1.593,-0.066]，但实际成本未记录；模型敏感性中 Ridge/ElasticNet/PLS/GP 改善，KRR/ExtraTrees 不改善；未按冠军挑选。
- source robustness：eps DOI-grouped Δ -0.382 CI [-1.021,1.726] 跨 0；scaffold -0.193 CI [-0.990,0.671]；family 跨 0；source_quality -1.205 CI [-2.437,-0.771] 但有效簇 3.4；eta 多跨 0；不以 scaffold CI 冒充跨 DOI 验证。
- 1B-contract/sentinel：A v1.0 导入验证通过；v1.1 increment 7 个文件均缺 -> BLOCKED_INPUT；10 个合成破坏/sentinel 通过（NMA/Li/伪零/target/方法几何/重复 KEEP 等）；A_RECEIPT 2.4 明确不包含；A main 2.4 与 1A 两线已核对。
- H801：见上；H801 数据/H801_results.json、H801_predictions.csv；H802-H805：H802 描述性、H803 未测、H804 阻塞、H805 描述性。
- 理论/CLI：16 theory checks pass；同观测反证决策、包络收缩、中点极小极大、L/(12√3)、LP 排序极端见证、采集网格、b=0 无界、假设冲突、端点保守外推、交换对称、无 target 入 API；`boundary_cli.py` 六类 demo；6 图。
- 测试：design08 **10 passed**；cross_repo_v1_1 **7 passed**；cross_repo_v1（1B 回归）**11 passed**；D05 29/1 fail、D06 10/1 fail、D06.1 6/0、D07 9/1 fail（行尾 checkout，预存）；D04 无测试目录；full historical root suite 未全跑。
- 未执行/阻塞：A v1.1 增量、A 2.4 特征纳入、H804、H803 前瞻、新未接触来源、湿实验；L 实测；成本核算；完整 root suite。

## 提交与回执

- B 1.1B branch `research/cross-repo-1.1b`；design08 branch `design08`（已合并入 1.1B 并把 math/H801 docs 作为锁定输入）；A v1.0 23149a3/manifest 6fde87c3；A 1A末端 619844a；A 2.4 8346572。最终 B/remote SHA 在交付说明报告（提交后另报，避免自引用）。
- 文件：docs/cross_repo_v1_1/{{CR_PREREGISTRATION.md,PANEL_MANIFEST.csv,OVERLAP.csv,IDENTITY_COLLISIONS.csv,HISTORICAL_REPLAY.csv,EFFECT_DECOMPOSITION.csv,CORE_BLOCK_ABLATION.csv,SOURCE_ROBUSTNESS.csv,BOUNDARY_EVIDENCE.csv,SENTINEL_TESTS.csv,RETURN_TO_A.csv,HYPOTHESIS_REGISTER.csv,GATE_STATUS.csv,CR_FINAL_REPORT.md,REPRODUCIBILITY.md}}；docs/design08/{{QUESTION_CROSSWALK.csv,D07_ERRATUM.md,PREREGISTRATION.md,THEOREMS_AND_ASSUMPTIONS.md,DATA_LINEAGE.csv,HYPOTHESIS_REGISTER.csv,GATE_STATUS.csv,REQUEST_TO_REPO_A.csv,EXPERIMENT_PROTOCOL.md,NEGATIVE_RESULTS.md,REPRODUCIBILITY.md,DESIGN08_COMPLETION_REPORT.md,FINAL_REPORT.md,RELEASE_MATRIX,DESIGN08_RELEASE_MATRIX.csv,EFFECT_DECOMPOSITION.csv,CORE_BLOCK_ABLATION.csv,SOURCE_ROBUSTNESS.csv,SHA256SUMS.txt}}。
"""
    (D8 / "FINAL_REPORT.md").write_text(final, encoding="utf-8")
    (DOC / "CR_FINAL_REPORT.md").write_text(final, encoding="utf-8")
    # CR-specific reproducibility
    (DOC / "REPRODUCIBILITY.md").write_text(f"""# CROSS-REPO 1.1B REPRODUCIBILITY

- Branch `research/cross-repo-1.1b` from f1fe696; worktree `electrolyte_cross_repo_1_1b`; A v1.0 read-only import 23149a3/manifest 6fde87c3; A v1.1 absent; design08 merged (design08 commit in history).
- Commands: `python scripts/cross_repo_v1_1/build_panels.py`; `python scripts/cross_repo_v1_1/analysis.py`; `python scripts/cross_repo_v1_1/sentinel.py`; `python scripts/cross_repo_v1_1/reproduce_failures.py`; design08 `python scripts/design08/run.py all --resume` and `run.py blind`; `python scripts/cross_repo_v1_1/finalize.py`; tests `python -m pytest tests/cross_repo_v1_1 tests/design08 -q`.
- Inputs frozen: outputs/cross_repo_v1 frozen/v1.0; docs/cross_repo_v1_1/CR_PREREGISTRATION.md (commit a0de393); target outputs in outputs/cross_repo_v1_1 and outputs/design08.
- Seeds: 20261217/20261218; no Python hash; LF .gitattributes; fixed gzip where present; no old hash refreshed.
- Tests in delivery: cross_repo_v1_1 7 passed; design08 10 passed; cross_repo_v1 regression 11 passed; affected D04-D07 regression results listed in FINAL_REPORT.
- No force push/main merge; A read-only.
""", encoding="utf-8")
    # state
    pd.DataFrame([
        {"stage": "B1 panels/prereg", "status": "DONE", "artifacts": "PANEL_MANIFEST, OVERLAP, IDENTITY_COLLISIONS, HISTORICAL_REPLAY, CR_PREREGISTRATION", "next": "none"},
        {"stage": "B2 decomposition/robustness/blocks", "status": "DONE/PARTIAL", "artifacts": "EFFECT_DECOMPOSITION, SOURCE_ROBUSTNESS, CORE_BLOCK_ABLATION, MODEL_SENSITIVITY, BOUNDARY_EVIDENCE", "next": "prospective/new source"},
        {"stage": "B2 sentinel/v1.1 import", "status": "BLOCKED_INPUT", "artifacts": "SENTINEL_TESTS, IMPORT_RECEIPT_1_1, RETURN_TO_A", "next": "A v1.1 increment"},
        {"stage": "DESIGN-08 theory/H801", "status": "DONE_FAIL", "artifacts": "docs/design08, outputs/design08", "next": "new calibration/prospective"},
        {"stage": "joint final", "status": "DONE", "artifacts": "docs/design08/FINAL_REPORT.md, docs/cross_repo_v1_1/CR_FINAL_REPORT.md", "next": "A/B joint review"},
    ]).to_csv(OUT / "state.csv", index=False)
    # update design08 SHA after joint docs
    lines = []
    for p in sorted(D8.glob("*")):
        if p.is_file() and p.name != "SHA256SUMS.txt":
            lines.append(f"{sha(p)}  {str(p.relative_to(ROOT)).replace('\\', '/')}")
    (D8 / "SHA256SUMS.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    # 1.1 SHA
    lines2 = []
    for p in sorted(DOC.glob("*")):
        if p.is_file() and p.name != "SHA256SUMS.txt":
            lines2.append(f"{sha(p)}  {str(p.relative_to(ROOT)).replace('\\', '/')}")
    (DOC / "SHA256SUMS.txt").write_text("\n".join(lines2) + "\n", encoding="utf-8")
    # manifest outputs 1.1
    files = []
    for p in sorted(OUT.rglob("*")):
        if p.is_file() and p.name != "manifest.json" and "__pycache__" not in str(p):
            files.append({"path": str(p.relative_to(ROOT)).replace("\\", "/"), "bytes": p.stat().st_size, "sha256": sha(p)})
    (OUT / "manifest.json").write_text(json.dumps({"schema": "cross_repo_v1_1.manifest/v1", "generated_utc": NOW, "b_basis": "f1fe696", "a_v1_0": "23149a3", "a_v1_1": "BLOCKED_INPUT", "files": files}, indent=2, ensure_ascii=False), encoding="utf-8")
    print("finalize done", len(files), "1.1 files;", len(lines), "design08 docs;", len(lines2), "1.1 docs")


if __name__ == "__main__":
    main()
