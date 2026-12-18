#!/usr/bin/env python3
"""仓库分类迁移工具（PLAN: 从头排文件夹）

把现有 `outputs/physics_completion/<sub>/` 映射到 `computations/<wp>/<sub>/`，
把 `outputs/weekNN/` 映射到 `archive/historical_weeks/weekNN/`。

安全设计
--------
* **默认 dry-run**，只打印计划，不移动任何文件。
* `--apply` 才执行；执行前先检查目标不存在（绝不覆盖）。
* 只处理「物理移动」，**不**改任何脚本/测试/文档里的路径字面量 ——
  那一步必须配合 `git grep` 逐一替换 + 跑测试，是单独一个有验证的批次。
* 因此 `--apply` 之后仓库会「引用失效」；正确顺序是：
    dry-run 看计划 → 先做路径替换批次并跑绿 → 再 apply 移动。
  工具会在 apply 前后打印提醒。

用法
  python scripts/production/release/migrate_layout.py            # dry-run
  python scripts/production/release/migrate_layout.py --apply    # 真移动（需先完成路径替换）
  python scripts/production/release/migrate_layout.py --only wp2 # 只迁移某类
"""
from __future__ import annotations

import argparse
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "production"))
try:
    import _paths
    REPO = _paths.REPO_ROOT
except Exception:
    REPO = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")

COMP = REPO / "outputs" / "physics_completion"
DEST = REPO / "computations"

#: physics_completion 子目录 -> computations 类别
SUBDIR_MAP = {
    # wp0
    "definition": "wp0_definition",
    # wp1
    "method_audit": "wp1_method_audit",
    # wp2
    "ensembles": "wp2_ensemble",
    "candidates": "wp2_ensemble",
    "production": "wp2_ensemble",
    "free_states": "wp2_ensemble",
    "li_states": "wp2_ensemble",
    "sampling": "wp2_ensemble",
    "li_motif_sampling": "wp2_ensemble",
    # wp4
    "li_coordination": "wp4_li_coordination",
    "frontier": "wp4_li_coordination",
    "state_identity": "wp4_li_coordination",
    "anchor": "wp4_li_coordination",
    "pair_evidence": "wp4_li_coordination",
    # wp5
    "ml": "wp5_ml",
    "active_learning": "wp5_ml",
    # wp6
    "explicit_solvation": "wp6_explicit_solvation",
    "explicit_ligand": "wp6_explicit_solvation",
    # recovery
    "recovery": "recovery",
    # accounting
    "cost": "accounting",
    "compliance": "accounting",
    "closure": "accounting",
    "acl_change_ledger": "accounting",
    # evidence
    "provenance": "evidence",
}


def plan_physics():
    items = []
    if not COMP.is_dir():
        return items
    for sub in sorted(p for p in COMP.iterdir() if p.is_dir()):
        cat = SUBDIR_MAP.get(sub.name)
        if cat is None:
            items.append((sub, None, "UNMAPPED (需人工归类)"))
            continue
        items.append((sub, DEST / cat / sub.name, "ok"))
    return items


def plan_weeks():
    items = []
    out = REPO / "outputs"
    for p in sorted(out.glob("week*")):
        if p.is_dir():
            items.append((p, REPO / "archive" / "historical_weeks" / p.name, "ok"))
    return items


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--apply", action="store_true", help="真正移动（默认只打印）")
    ap.add_argument("--only", choices=["physics", "weeks", "all"], default="all")
    ap.add_argument("--category", default=None,
                    help="只迁移某类别（如 wp2_ensemble），用于分批")
    args = ap.parse_args(argv)

    groups = []
    if args.only in ("physics", "all"):
        groups.append(("physics_completion → computations", plan_physics()))
    if args.only in ("weeks", "all"):
        groups.append(("outputs/week* → archive/historical_weeks", plan_weeks()))

    total_ok = total_skip = 0
    for label, items in groups:
        print(f"\n=== {label} ({len(items)} 项)")
        for src, dst, status in items:
            if status != "ok":
                print(f"  SKIP  {src.relative_to(REPO)}  ← {status}")
                continue
            if args.category and args.category not in str(dst):
                continue
            exists = dst.exists()
            mark = "BLOCKED(exists)" if exists else ("MOVE" if args.apply else "would move")
            print(f"  {mark:<16} {src.relative_to(REPO)}  →  {dst.relative_to(REPO)}")
            if exists:
                continue
            total_ok += 1
            if args.apply:
                dst.parent.mkdir(parents=True, exist_ok=True)
                shutil.move(str(src), str(dst))

    print(f"\n{'已移动' if args.apply else '将移动'} {total_ok} 项；跳过 {total_skip}")
    if args.apply:
        print("\n提醒：文件已物理移动，但脚本/测试/文档里的旧路径字面量还没改。")
        print("      必须完成路径替换批次并跑绿测试，否则仓库会大面积失败。")
    else:
        print("\n这是 dry-run。确认无误且已完成路径替换后，加 --apply 执行。")
    return 0


if __name__ == "__main__":
    sys.exit(main())
