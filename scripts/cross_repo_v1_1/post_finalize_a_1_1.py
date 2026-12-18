#!/usr/bin/env python
"""Update final reports/matrices after A v1.1 import and refresh SHA."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
DOC = ROOT / "docs/cross_repo_v1_1"; D8 = ROOT / "docs/design08"; OUT = ROOT / "outputs/cross_repo_v1_1"; D8O = ROOT / "outputs/design08"
REL = "eee35fc17d2beb6449c96a2437a7baff09b24e7e"; MAN = "ae41cdcb7a1952c453951d96387fc9970e08b0d76d6315f117571a6300ec57a7"
A_HEAD = "f409f70e87fc60cf153c9f0342cdb6819185ac6f"


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def rep(s, a, b):
    return s.replace(a, b)


def main():
    addendum = f"""

## A v1.1 increment 对接更新（2026-12-18）

- A v1.1 increment 已发布并导入：release `{REL}` / manifest `{MAN}`（parent v1.0 `23149a307be304539b5921cf008c8077bfa94a62` / `6fde87c380aa4b4eefd667abe29c5b33c6a2e375712259d1b987376ec084acc8`；A_RECEIPT_1_1 在 `a2d3498`；A HEAD `{A_HEAD}`；source 2.4 `8346572029fe95539c7c11b5160cc2e9f558d593`；contract `cc4990709d5aa6f6b23bd37c324d58181f62f60e2012eba258261bfc58529942`）。B 状态：**READY_IMPORT_VERIFIED**（0 errors）。
- 验证：A worktree clean；release commit 上 manifest 哈希复算一致；15 个文件逐字节/行数/SHA 一致；parent v1.0 `validate_package` 通过；无新身份/微态（delta header-only）；无 overwrite/supersedes；`CONTEXT_SELECTION` 11597 行（KEEP 6999 / REVIEW 131 / EXCLUDE 4467），同一任务键重复 KEEP = 0，全部 24 个新值 KEEP 且 QC-A eligible；`COVERAGE` 74 特征；`QC_EXCLUSIONS` 4598 行；4 个 p24 特征（`p24.alpha_iso_gas_au`、`p24.alpha_iso_water_au`、`p24.anisotropy_ratio_gas`、`p24.anisotropy_ratio_water`）仅 6 个中性分子（gas/water），requires_li=false、requires_ensemble=false、uses_target=false；2.4 禁用训练项（K+/Li 簇、水合 Li 团簇、AN/DME 水阴离子、DEC LiMR+、DMC-only 3D finite-field、diagnostic/audit）未进入特征清单；2.5 未包含。
- 关键限制：新增仅 **4 特征 / 24 值 / 6 分子**；B ε P0 覆盖 **5/6**（缺 `WVLBCYQITXONBZ-UHFFFAOYSA-N`）、P4 **2/6**；η P0 5/6、P4 2/6。N 轨 exploratory 拟合 n=5（ε MAE B0 13.095 / core 35.130 / core+p24 34.054；η 0.513 / 1.328 / 1.260；极小样本、无 CI，不能作任何主结论或 H804 支持）。p24 `alpha_iso_gas` 与 `core.orca_sp_polarizability_au` 仅 3 分子重叠、r=0.99993、平均绝对差 0.296；p24 `alpha_iso_water` r=0.99940、平均差 17.13（不同环境，分开 context，禁止平均）。
- 因此 **CR-H1 仍 NOT_ESTIMABLE**（P1 106、3 分量、巨分量 98.1% 不变），历史 A v1.0 core 结论不变；**H801 不变（FAIL）**，因 H801 使用 D06/D07 M09 逆任务数据，不依赖 A 特征；H804 由 BLOCKED_INPUT 改为 **PARTIAL_IMPORTED**；A23/L6/L8、几何哈希、NMA 冲突等 A1 BLOCKERS 仍开放；无新盲测/前瞻/湿实验。
- 文档：`docs/cross_repo_v1_1/A_1_1_IMPORT_REPORT.md`、`N_TRACK_2_4.csv`、`N_TRACK_P24_CORE_REL.csv`、`outputs/cross_repo_v1_1/import/a_1_1/VERIFICATION.json`、`IMPORT_RECEIPT_1_1.json`、`SENTINEL_TESTS.csv`、`RETURN_TO_A.csv`。
"""
    for f in ["docs/cross_repo_v1_1/CR_FINAL_REPORT.md", "docs/design08/FINAL_REPORT.md"]:
        p = ROOT / f; s = p.read_text(encoding="utf-8")
        s = rep(s, "A v1.1 increment absent -> BLOCKED_INPUT", f"A v1.1 increment imported: release {REL} / manifest {MAN} (parent v1.0 23149a3/6fde87c3), B status READY_IMPORT_VERIFIED")
        s = rep(s, "A v1.1 increment absent -> BLOCKED_INPUT.", f"A v1.1 increment imported: release {REL} / manifest {MAN} (parent v1.0 23149a3/6fde87c3), B status READY_IMPORT_VERIFIED.")
        s = rep(s, "A v1.1 increment absent -> BLOCKED_INPUT", f"A v1.1 increment imported: release {REL} / manifest {MAN} (parent v1.0 23149a3/6fde87c3), B status READY_IMPORT_VERIFIED")
        s = rep(s, "A v1.1 增量缺失，N 轨 **BLOCKED_INPUT**", "A v1.1 增量已导入（4 个 p24 特征/6 个中性分子），N 轨仅描述性 n=5，H804 PARTIAL；主结论不变")
        s = rep(s, "- 1B-contract/sentinel：A v1.0 导入验证通过；v1.1 increment 7 个文件均缺 -> BLOCKED_INPUT；10 个合成破坏/sentinel 通过（NMA/Li/伪零/target/方法几何/重复 KEEP 等）；A_RECEIPT 2.4 明确不包含；A main 2.4 与 1A 两线已核对。", "- 1B-contract/sentinel：A v1.0 导入验证通过；v1.1 increment 已导入并验证（4 p24 特征/24 值/6 分子；15 文件字节/行/SHA；无新身份/覆盖；selection 唯一 KEEP；禁用 2.4 项未进入；状态 READY_IMPORT_VERIFIED）；15 个 sentinel 全通过（S-15 带限制）；A_RECEIPT 2.4 支持 4 p24；A main 2.4 与 1A 两线已核对。")
        s = rep(s, "- H801：见上；H801 数据/H801_results.json、H801_predictions.csv；H802-H805：H802 描述性、H803 未测、H804 阻塞、H805 描述性。", "- H801：见上；H801 数据/H801_results.json、H801_predictions.csv；H802-H805：H802 描述性、H803 未测、H804 PARTIAL_IMPORTED（4 p24/6 分子，B P0 5/6、P4 2/6，探索 n=5 不作主结论）、H805 描述性。")
        s = rep(s, "- 未执行/阻塞：A v1.1 增量、A 2.4 特征纳入、H804、H803 前瞻、新未接触来源、湿实验；L 实测；成本核算；完整 root suite。", "- 未执行/阻塞：A v1.1 增量已导入但覆盖仅 4 p24/6 分子（B P0 5/6、P4 2/6）；A23/L6/L8、CORE/W21 几何哈希、A23-only 结构、NMA 冲突等 A1 BLOCKERS 仍开放；2.5 未包含；H804 仅 PARTIAL；H803 前瞻、新未接触来源、湿实验未做；L 实测/成本核算/完整 root suite 未做。")
        s = rep(s, "| Q1 廉价→目标排序/状态身份 | A 状态/排序审计；A v1.0 契约导入通过；NMA/Li/池限制明确 | 合法状态/上下文下的排序问题 | 非法 Li、NMA、未验证 2.4、簇<10 | 部分，仅带不确定性与合法性 | 新来源、A v1.1、前瞻 |", "| Q1 廉价→目标排序/状态身份 | A 状态/排序审计；A v1.0 契约导入通过；A v1.1 4 p24/6 分子导入；NMA/Li/池限制明确 | 合法状态/上下文下的排序问题 | 非法 Li、NMA、p24 仅 6 分子/簇<10 | 部分，仅带不确定性与合法性 | 新来源、更广 2.4/2.5、前瞻 |")
        s = rep(s, "| Q3 微观→宏观预测增益 | A v1.0 core：纯 ε 主面板 +19.6/18.3% CI 排除 0；覆盖 +3.74%；η/混合物 null；固定 P0 分解 ΔP4 -1.539 / rest +0.612 | 主面板 ε 且 17 core 齐、同训练样本、同折 | 覆盖/η/混合/家族；换训练总体（P0 vs P4）使 P4 符号翻转；source+identity 图 98.1% 巨分量 -> CR-H1 NOT_ESTIMABLE | 部分，仅可见特征条件性 | A v1.1/2.4、独立盲源、前瞻 |", "| Q3 微观→宏观预测增益 | A v1.0 core：纯 ε 主面板 +19.6/18.3% CI 排除 0；覆盖 +3.74%；η/混合物 null；固定 P0 分解 ΔP4 -1.539 / rest +0.612；A v1.1 仅 4 p24/6 分子 | 主面板 ε 且 17 core 齐、同训练样本、同折 | 覆盖/η/混合/家族；换训练总体（P0 vs P4）使 P4 符号翻转；source+identity 图 98.1% 巨分量 -> CR-H1 NOT_ESTIMABLE | 部分，仅可见特征条件性 | 更广 2.4/2.5、独立盲源、前瞻 |")
        s = rep(s, "| Q4 学习模型能否看答案前识别失效 | H801：放行 3/1104、失败 2/3、diff 0.09pp CI [0,0.32pp]、H801 FAIL；零失败用 CP 上界，不用全零 bootstrap | 仅当有限样本 90% 条件界≤τ 且校准簇足够 | 保守 q90+尺度模型导致几乎全弃权；簇交换性不可信；基线零放行 | 只可条件性校准；无保证 | 新数据、更大校准簇、不同风险模型、A v1.1 |", "| Q4 学习模型能否看答案前识别失效 | H801：放行 3/1104、失败 2/3、diff 0.09pp CI [0,0.32pp]、H801 FAIL；零失败用 CP 上界，不用全零 bootstrap；A v1.1 仅 4 p24/6 分子且不进入 H801 | 仅当有限样本 90% 条件界≤τ 且校准簇足够 | 保守 q90+尺度模型导致几乎全弃权；簇交换性不可信；基线零放行 | 只可条件性校准；无保证 | 新数据、更大校准簇、不同风险模型、更广 2.4 |")
        s = rep(s, "A v1.1 增量冻结", "A v1.1 增量已导入")
        if "## A v1.1 increment 对接更新" not in s:
            s = s.rstrip() + addendum
        p.write_text(s, encoding="utf-8")
    # release matrices
    for path in [D8 / "DESIGN08_RELEASE_MATRIX.csv", D8 / "RELEASE_MATRIX.csv"]:
        if not path.exists():
            continue
        d = pd.read_csv(path)
        m = d["branch_or_wp"].astype(str).str.contains("H804", case=False)
        d.loc[m, "status"] = "PARTIAL_IMPORTED"
        d.loc[m, "evidence"] = "A v1.1 increment release eee35fc / manifest ae41cdcb imported: 4 p24 features/24 values/6 neutral molecules; B P0 overlap 5/6, P4 2/6; exploratory n=5 only"
        d.loc[m, "note"] = "A23/L6/L8/CORE-W21 hashes still blockers; no H804 primary claim; 2.5 not included"
        d = d[d["branch_or_wp"].astype(str) != "A v1.1 increment"]
        d = pd.concat([d, pd.DataFrame([{"branch_or_wp": "A v1.1 increment", "status": "READY_IMPORT_VERIFIED", "evidence": f"release {REL} / manifest {MAN}; parent v1.0 23149a3/6fde87c3; 15 files verified; B IMPORT_RECEIPT_1_1 READY_IMPORT_VERIFIED", "note": "4 p24 features/6 molecules; no primary change; H801 unaffected"}])], ignore_index=True)
        d.to_csv(path, index=False)
    # 1.1 gate/hypothesis
    gate = pd.read_csv(DOC / "GATE_STATUS.csv")
    gate.loc[gate.gate.astype(str).str.contains("v1.1_increment"), "status"] = "READY_IMPORT_VERIFIED"
    gate.loc[gate.gate.astype(str).str.contains("v1.1_increment"), "evidence"] = f"release {REL}/manifest {MAN}; 15 files; parent v1.0; 0 errors"
    gate.loc[gate.gate == "H804", ["status", "evidence"]] = ["PARTIAL_IMPORTED", "4 p24 features/6 molecules; B P0 5/6, P4 2/6; exploratory n=5 only"]
    if "A_1_1_import" not in set(gate.gate):
        gate = pd.concat([gate, pd.DataFrame([{"gate": "A_1_1_import", "status": "READY_IMPORT_VERIFIED", "evidence": f"release {REL}/manifest {MAN}; parent v1.0 23149a3/6fde87c3; 15 files byte/row/SHA; 0 errors"}])], ignore_index=True)
    gate.to_csv(DOC / "GATE_STATUS.csv", index=False)
    hyp = pd.read_csv(DOC / "HYPOTHESIS_REGISTER.csv")
    m = hyp.hypothesis.astype(str).str.contains("v1.1")
    hyp.loc[m, "status"] = "READY_IMPORT_VERIFIED"
    hyp.loc[m, "evidence"] = f"release {REL}/manifest {MAN}; parent v1.0; 4 p24 features/24 values/6 molecules; selection 11597 unique KEEP=0 dup; forbidden 2.4 excluded"
    hyp = hyp[hyp.hypothesis.astype(str) != "N-track p24"]
    hyp = pd.concat([hyp, pd.DataFrame([{"hypothesis": "N-track p24", "status": "DESCRIPTIVE_ONLY", "evidence": "B P0 overlap 5/6, P4 2/6; exploratory n=5: eps MAE B0 13.095/core 35.130/core+p24 34.054; eta 0.513/1.328/1.260; no CI; p24 alpha_iso_gas vs core r=0.99993 n=3; water r=0.99940 diff 17.13", "note": "not primary; no H804 claim; CR-H1 NOT_ESTIMABLE unchanged; H801 FAIL unchanged"}])], ignore_index=True)
    hyp.to_csv(DOC / "HYPOTHESIS_REGISTER.csv", index=False)
    # design08 docs addendum
    for f in ["docs/design08/NEGATIVE_RESULTS.md", "docs/design08/DESIGN08_COMPLETION_REPORT.md"]:
        p = ROOT / f; s = p.read_text(encoding="utf-8")
        s = rep(s, "A v1.1 increment absent", "A v1.1 increment imported after initial DESIGN-08 run (4 p24 features/6 molecules; H801 unaffected)")
        if "## A v1.1 addendum" not in s:
            s = s.rstrip() + f"""

## A v1.1 addendum

- After DESIGN-08 ran, A published v1.1 increment `{REL}` / manifest `{MAN}` (parent v1.0 23149a3/6fde87c3; A_RECEIPT a2d3498; A HEAD {A_HEAD}; 4 p24 features/24 values/6 neutral molecules; no new identities; 2.4 forbidden items excluded). B verified READY_IMPORT_VERIFIED.
- H801 is unchanged: it uses D06/D07 M09 inverse tasks, not A features; H801 remains FAIL (3/1104 released, 2 failures, diff 0.09pp CI [0,0.32pp]). H804 becomes PARTIAL_IMPORTED (B P0 overlap 5/6, P4 2/6; exploratory n=5 only). CR-H1 remains NOT_ESTIMABLE; no new blind/prospective.
"""
        p.write_text(s, encoding="utf-8")
    # repro append
    p = DOC / "REPRODUCIBILITY.md"; s = p.read_text(encoding="utf-8")
    if "integrate_a_1_1" not in s:
        s = s.rstrip() + "\n- A v1.1 import: `python scripts/cross_repo_v1_1/integrate_a_1_1.py`; `python scripts/cross_repo_v1_1/sentinel.py`; release eee35fc / manifest ae41cdcb; tests updated for READY_IMPORT_VERIFIED.\n"
        p.write_text(s, encoding="utf-8")
    # state append
    st = pd.read_csv(OUT / "state.csv")
    if "B3 A v1.1 import" not in set(st.stage):
        st = pd.concat([st, pd.DataFrame([{"stage": "B3 A v1.1 import", "status": "DONE", "artifacts": "IMPORT_RECEIPT_1_1 READY_IMPORT_VERIFIED; A_1_1_IMPORT_REPORT; N_TRACK_2_4; SENTINEL_TESTS; RETURN_TO_A; VERIFICATION.json", "next": "no primary change; broader 2.4/A23/L6/L8 remain open"}])], ignore_index=True)
        st.to_csv(OUT / "state.csv", index=False)
    # refresh SHA for both doc dirs
    for docdir in [DOC, D8]:
        lines = []
        for p in sorted(docdir.glob("*")):
            if p.is_file() and p.name != "SHA256SUMS.txt":
                lines.append(f"{sha(p)}  {str(p.relative_to(ROOT)).replace('\\', '/')}")
        (docdir / "SHA256SUMS.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("post updated; docs sha refreshed")


if __name__ == "__main__":
    main()
