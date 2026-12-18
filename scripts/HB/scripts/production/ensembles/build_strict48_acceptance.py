#!/usr/bin/env python3
"""WP2-STRICT-48 acceptance gate + report.

Reads the 48-state ledgers and emits ``strict48_acceptance_report.md``.

Design rule: this script FAILS (exit 1) unless every gate in the plan's §9
holds.  It is a gate, not a formatter -- a report that says "48/48" must be
unproducible while the ledgers say otherwise, and a partial result must be
reported as the real number (45, 46, 47) rather than rounded up.

No QC threshold is read, changed or relaxed here.  The script only *reads*
committed ledgers and coverage reviews.
"""
from __future__ import annotations

import csv
import json
import sys
from datetime import datetime, timezone
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import _paths  # noqa: F401,E402

REPO = _paths.REPO_ROOT
ENS = REPO / "outputs" / "physics_completion" / "ensembles"
RECOVERY = REPO / "outputs" / "physics_completion" / "recovery"
OUTDIR = RECOVERY / "strict48_v2"

LABELS = ENS / "production_ensemble_labels.csv"
WEIGHTS = ENS / "production_ensemble_weights.csv"
STRUCTURES = ENS / "production_ensemble_structures.csv"
REVIEWS = RECOVERY / "coverage_reviews.csv"

EXPECTED_ROWS = 48
EXPECTED_TEMP = 298.15
TEMP_TOL = 0.05
WEIGHT_SUM_TOL = 1e-6
#: The three states the plan exists for.
TARGETS = [("DMC", "M_plus"), ("DMC", "LiM_2plus"), ("EC", "LiM_2plus")]
#: Must stay accepted -- re-running DOL would be a protocol violation.
GUARD = ("DOL", "LiM_2plus")


def rows(p: Path) -> list[dict]:
    if not p.is_file():
        raise SystemExit(f"REFUSING: missing ledger {p}")
    with p.open(encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def main() -> int:
    labels = rows(LABELS)
    weights = rows(WEIGHTS)
    structures = rows(STRUCTURES)
    reviews = {(r.get("name"), r.get("state")): r for r in rows(REVIEWS)}

    gates = []

    def gate(name, ok, detail):
        gates.append({"gate": name, "ok": bool(ok), "detail": detail})
        return ok

    # ---- 1. row count -----------------------------------------------------
    gate("production_ensemble_rows_48", len(labels) == EXPECTED_ROWS,
         f"{len(labels)} rows (expected {EXPECTED_ROWS})")

    # ---- 2. acceptance statuses -------------------------------------------
    counts = {}
    for r in labels:
        counts[r["acceptance_status"]] = counts.get(r["acceptance_status"], 0) + 1
    accepted = counts.get("accepted", 0)
    gate("accepted_48", accepted == EXPECTED_ROWS,
         f"accepted={accepted}; status counts={counts}")
    for bad in ("provisional", "limited", "unresolved", "blocked"):
        gate(f"no_{bad}", counts.get(bad, 0) == 0,
             f"{bad}={counts.get(bad, 0)}")

    # ---- 3. ensemble free energy computable -------------------------------
    missing_g = [f'{r["name"]}|{r["state"]}' for r in labels
                 if not (r.get("g_ensemble_eh") or "").strip()]
    gate("ensemble_gibbs_present_for_all", not missing_g,
         f"{len(missing_g)} rows without g_ensemble_eh: {missing_g[:6]}")

    # ---- 4. temperature ---------------------------------------------------
    bad_t = [(f'{r["name"]}|{r["state"]}', r.get("temp_k")) for r in labels
             if abs(float(r.get("temp_k") or 0) - EXPECTED_TEMP) > TEMP_TOL]
    gate("temperature_298_15", not bad_t, f"{len(bad_t)} rows off: {bad_t[:6]}")

    # ---- 5. Boltzmann weights sum to 1 per state --------------------------
    per_state = {}
    for w in weights:
        key = (w["name"], w["slot"])
        per_state.setdefault(key, 0.0)
        per_state[key] += float(w.get("boltzmann_weight") or 0.0)
    bad_w = [(k, round(v, 12)) for k, v in per_state.items()
             if abs(v - 1.0) > WEIGHT_SUM_TOL]
    gate("boltzmann_weight_sums_to_1", not bad_w,
         f"{len(bad_w)} states off: {bad_w[:6]}")

    # ---- 6. protocol consistency -----------------------------------------
    protocols = {(r.get("protocol", ""), r.get("protocol_version", ""))
                 for r in labels}
    gate("protocol_single_valued", len(protocols) == 1, f"protocols={protocols}")

    # ---- 7. the three historical limitations have a REAL verdict ----------
    target_rows = []
    for t in TARGETS:
        lab = next((r for r in labels
                    if (r["name"], r["state"]) == t), None)
        rev = reviews.get(t)
        verdict = (rev or {}).get("verdict", "<none>")
        route = (rev or {}).get("route", "<none>")
        cov = (lab or {}).get("coverage_status", "<none>")
        ok = bool(lab) and lab.get("acceptance_status") == "accepted" \
            and cov == "resolved_by_review" and verdict == "resolved"
        gate(f"target_{t[0]}_{t[1]}_resolved", ok,
             f"acceptance={lab.get('acceptance_status') if lab else None} "
             f"coverage={cov} verdict={verdict} route={route}")
        target_rows.append({
            "state": f"{t[0]}|{t[1]}",
            "acceptance": lab.get("acceptance_status") if lab else None,
            "coverage": cov, "route": route, "verdict": verdict,
            "review_id": (lab or {}).get("coverage_review_id", ""),
            "n_members": (lab or {}).get("n_members"),
        })

    # ---- 8. DOL guard -----------------------------------------------------
    dol = next((r for r in labels if (r["name"], r["state"]) == GUARD), None)
    gate("dol_lim_2plus_still_accepted",
         bool(dol) and dol.get("acceptance_status") == "accepted",
         f"DOL|LiM_2plus acceptance={dol.get('acceptance_status') if dol else None}")

    # ---- 9. history preserved (nothing deleted) ---------------------------
    failed_or_limited = sum(1 for r in labels if int(r.get("n_qc_failed") or 0) > 0)
    gate("historical_failures_still_recorded", failed_or_limited > 0,
         f"{failed_or_limited} states still carry n_qc_failed>0 "
         f"(history must not be cleared to manufacture 48/48)")

    all_ok = all(g["ok"] for g in gates)
    achieved = accepted

    # ---- report -----------------------------------------------------------
    L = []
    L.append("# WP2-STRICT-48 验收报告\n")
    L.append(f"生成时间：{datetime.now(timezone.utc).isoformat()}")
    L.append(f"仓库提交：`{_git('rev-parse', '--short', 'HEAD')}`\n")
    L.append(f"## 结论\n")
    L.append(f"**{achieved}/{EXPECTED_ROWS}** "
             f"({'全部通过' if all_ok else '未达 48/48，如实记录'})"
             + ("" if all_ok else f"；未通过门：{sum(1 for g in gates if not g['ok'])} 项") + "\n")
    L.append("## 验收门\n")
    L.append("| 门 | 结果 | 详情 |")
    L.append("|---|---|---|")
    for g in gates:
        L.append(f"| {g['gate']} | {'✅' if g['ok'] else '❌'} | {g['detail']} |")
    L.append("")
    L.append("## 三个历史未通过状态\n")
    L.append("| 状态 | acceptance | coverage | route | verdict | review_id | n_members |")
    L.append("|---|---|---|---|---|---|---|")
    for t in target_rows:
        L.append(f"| {t['state']} | {t['acceptance']} | {t['coverage']} | "
                 f"{t['route']} | {t['verdict']} | {t['review_id']} | {t['n_members']} |")
    L.append("")
    L.append("## 状态分布\n")
    L.append("| acceptance_status | 数量 |")
    L.append("|---|---|")
    for k, v in sorted(counts.items(), key=lambda x: -x[1]):
        L.append(f"| {k} | {v} |")
    L.append("")
    L.append("## 如实的边界\n")
    L.append("- 本报告只读账本，不修改任何 QC 阈值、不删除历史失败、不重算 DOL。")
    L.append("- 若未达 48/48，上面的结论行即为实际数值；不会向上取整。")
    L.append("- `S_LiR_ens` 与 t43 的 `S_LiR_single` 不可混用。")

    OUTDIR.mkdir(parents=True, exist_ok=True)
    dest = OUTDIR / "strict48_acceptance_report.md"
    dest.write_text("\n".join(L) + "\n", encoding="utf-8")
    (OUTDIR / "strict48_acceptance_gates.json").write_text(
        json.dumps({"achieved": achieved, "expected": EXPECTED_ROWS,
                    "all_ok": all_ok, "gates": gates}, indent=2,
                   ensure_ascii=False) + "\n", encoding="utf-8")

    print(f"wrote {dest}")
    print(f"**{achieved}/{EXPECTED_ROWS}**  all_gates_ok={all_ok}")
    for g in gates:
        if not g["ok"]:
            print(f"  FAIL {g['gate']}: {g['detail']}")
    return 0 if all_ok else 1


def _git(*args) -> str:
    import subprocess
    try:
        return subprocess.run(["git", *args], cwd=REPO, capture_output=True,
                              text=True, check=True).stdout.strip()
    except Exception:
        return "<unknown>"


if __name__ == "__main__":
    sys.exit(main())
