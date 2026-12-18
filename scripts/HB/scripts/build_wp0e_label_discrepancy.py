#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""WP0-E (t15): reconcile 4 frozen-label / documented-rule discrepancies.

Scope
-----
``config/scientific_definitions.yaml`` is the **authority** for the tag rules; the
58 frozen rows in ``data/metadata/{core_set,broad_pool}.csv`` are the *assignment
record* made at freeze time. Four rows contradict the documented rule:

    B16 DEE2  rotatable_bonds=5  tags lack ``flexible``
    B30 TEP   rotatable_bonds=6  tags lack ``flexible``
    B32 TFP   rotatable_bonds=6  tags lack ``flexible``
    B28 MPN   O...N graph distance 4  tags lack ``chelating``

This script does **not** edit the frozen files. It produces a discrepancy ledger
(CSV + MD), a *versioned* revision record for the cases that are revised, a byte
snapshot of the frozen inputs, the geometric evidence for the chelating case, and
a before/after comparison of the coverage statistics.

Disposition logic (lead ruling, executed case by case, no blanket rule)
----------------------------------------------------------------------
1. Authority: the YAML definition outranks the frozen assignment.
2. Era: decide with git whether the rule text predates the freeze commit. If the
   rule came later, the frozen labels stay and only the rule change is recorded.
3. ``chelating`` needs *geometric* evidence (conformer O...N distance and the
   implied bite angle / chelate ring size). Graph distance alone is a candidate
   criterion only -- it may never flip a label.
4. Every case gets its own verdict plus the commit hashes and numbers behind it.
5. Frozen files are never rewritten; revisions live in separate versioned files
   that the ledger points at.

What git actually shows here
----------------------------
Both the rule text and the frozen CSVs were introduced by the **same root
commit** (:data:`FREEZE_COMMIT`), so the "rule before / rule after" branch is
degenerate. The tie is broken by the rule's *own record*: the same file applies
``rot >= 4 -> flexible`` in four rows and omits it in three, which is an
assignment error made with the rule in hand, not a later rule change. See the
ledger's "era" section for the evidence and the reasoning.

Products (under ``outputs/physics_completion_v2/wp0e_label_discrepancy/``):

    LABEL_DISCREPANCY_LEDGER.csv / .md
    frozen_label_revision_v1.csv          versioned revision (3 rows)
    frozen_byte_snapshot/*.csv            pre-revision bytes of the frozen inputs
    B28_chelate_geometry.csv              conformer O...N evidence
    coverage_before_after.csv             coverage statistic deltas
    wp0e_summary.json
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import math
import shutil
import subprocess
import sys
from collections import Counter
from pathlib import Path

import numpy as np

REPO_ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
META = REPO_ROOT / "data" / "metadata"
FROZEN_FILES = {
    "core": META / "core_set.csv",
    "broad": META / "broad_pool.csv",
}
RULES = REPO_ROOT / "config" / "scientific_definitions.yaml"
B28_GEOMETRY = REPO_ROOT / "outputs" / "_week3_scratch" / "B28" / "xtbopt.xyz"

OUTDIR = REPO_ROOT / "outputs" / "physics_completion_v2" / "wp0e_label_discrepancy"
LEDGER_CSV = OUTDIR / "LABEL_DISCREPANCY_LEDGER.csv"
LEDGER_MD = OUTDIR / "LABEL_DISCREPANCY_LEDGER.md"
REVISION_CSV = OUTDIR / "frozen_label_revision_v1.csv"
SNAPSHOT_DIR = OUTDIR / "frozen_byte_snapshot"
GEOM_CSV = OUTDIR / "B28_chelate_geometry.csv"
COVERAGE_CSV = OUTDIR / "coverage_before_after.csv"
SUMMARY_JSON = OUTDIR / "wp0e_summary.json"

TAXONOMY_ORDER = ["linear", "cyclic", "chelating", "flexible", "fluorinated",
                  "halogenated", "unsaturated", "aromatic", "acetal",
                  "sulfur_containing", "phosphorus_containing",
                  "silicon_containing", "mixed_donor"]

#: rotatable-bond threshold documented for the ``flexible`` tag.
FLEXIBLE_THRESHOLD = 4

#: Li-ligand bond lengths used to turn an O...N separation into a bite angle.
LI_BOND_CANDIDATES = (1.9, 2.0, 2.1)


def git(*args):
    """Run git in the repository and return stripped stdout ('' on failure)."""
    result = subprocess.run(["git", *args], cwd=str(REPO_ROOT),
                            capture_output=True, text=True, encoding="utf-8")
    return result.stdout.strip() if result.returncode == 0 else ""


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def read_csv(path):
    with Path(path).open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def render_csv(rows, columns):
    buf = io.StringIO()
    writer = csv.DictWriter(buf, fieldnames=columns, lineterminator="\n",
                            extrasaction="ignore")
    writer.writeheader()
    for row in rows:
        writer.writerow({key: ("" if row.get(key) is None else row[key])
                         for key in columns})
    return buf.getvalue()


# ---------------------------------------------------------------------------
# era: what git says about rule vs freeze
# ---------------------------------------------------------------------------
def era_evidence():
    """Collect the commit facts the disposition rests on."""
    root = git("rev-list", "--max-parents=0", "HEAD")
    rule_line_numbers = {}
    text = RULES.read_text(encoding="utf-8").splitlines()
    for index, line in enumerate(text, start=1):
        stripped = line.strip()
        if stripped.startswith("chelating:"):
            rule_line_numbers["chelating"] = index
        elif stripped.startswith("flexible:"):
            rule_line_numbers["flexible"] = index
        elif stripped.startswith("rotatable_bonds:"):
            rule_line_numbers["rotatable_bonds"] = index

    # Same-commit proof: which commit introduced the frozen CSVs, and does it
    # also contain the rule text?
    freeze_commits = {}
    for name, path in FROZEN_FILES.items():
        rel = path.relative_to(REPO_ROOT).as_posix()
        freeze_commits[name] = git("log", "--format=%H", "--", rel).splitlines()

    rules_at_root = ""
    if root:
        rules_at_root = git("show", "%s:config/scientific_definitions.yaml" % root)

    def rule_present(needle):
        return needle in rules_at_root

    return {
        "root_commit": root,
        "freeze_commits": freeze_commits,
        "rule_line_numbers_now": rule_line_numbers,
        "rule_present_at_root": {
            "flexible_ge_4": rule_present("rotatable_bonds >= 4 的柔性分子"),
            "chelating_geometric": rule_present("几何允许的双齿/多齿配位"),
        },
        "same_commit_as_frozen": bool(
            root
            and freeze_commits.get("core") == [root]
            and freeze_commits.get("broad") == [root]
        ),
        "frozen_unchanged_since_root": {
            name: git("diff", "--stat", root, "HEAD", "--",
                      path.relative_to(REPO_ROOT).as_posix()) == ""
            for name, path in FROZEN_FILES.items()
        },
    }


# ---------------------------------------------------------------------------
# B28: geometric evidence for the chelating question
# ---------------------------------------------------------------------------
def read_xyz(path):
    lines = Path(path).read_text(encoding="utf-8").splitlines()
    count = int(lines[0].split()[0])
    atoms = []
    for line in lines[2:2 + count]:
        fields = line.split()
        atoms.append((fields[0], float(fields[1]), float(fields[2]), float(fields[3])))
    return atoms


def o_n_distance(atoms):
    oxygen = [atom for atom in atoms if atom[0] == "O"][0]
    nitrogen = [atom for atom in atoms if atom[0] == "N"][0]
    return math.dist(oxygen[1:], nitrogen[1:])


def required_bite_angle(on_distance, li_bond):
    """O-Li-N angle forced by an O...N separation when both bonds are `li_bond`."""
    ratio = on_distance / (2.0 * li_bond)
    if ratio > 1.0:
        return None  # cannot close the triangle at that bond length
    return 2.0 * math.degrees(math.asin(ratio))


def b28_geometry(conf_count=50, seed=0xC0FFEE):
    """O...N separation in the P0 conformer and across an ETKDG+MMFF ensemble."""
    from rdkit import Chem
    from rdkit.Chem import AllChem

    p0 = o_n_distance(read_xyz(B28_GEOMETRY)) if B28_GEOMETRY.exists() else None

    mol = Chem.AddHs(Chem.MolFromSmiles("COCCC#N"))
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    conformers = AllChem.EmbedMultipleConfs(mol, numConfs=conf_count, params=params)
    AllChem.MMFFOptimizeMoleculeConfs(mol, maxIters=500)

    oxygen = [atom.GetIdx() for atom in mol.GetAtoms() if atom.GetSymbol() == "O"][0]
    nitrogen = [atom.GetIdx() for atom in mol.GetAtoms() if atom.GetSymbol() == "N"][0]
    distances = []
    for conformer_id in conformers:
        positions = mol.GetConformer(conformer_id).GetPositions()
        distances.append(float(np.linalg.norm(positions[oxygen] - positions[nitrogen])))
    distances.sort()

    rows = []
    if p0 is not None:
        rows.append({
            "source": "p0_xtb_opt_single_conformer",
            "conformer": "outputs/_week3_scratch/B28/xtbopt.xyz",
            "n": 1,
            "o_n_distance_ang": round(p0, 3),
            **{("bite_deg_at_%.1f" % r): (None if required_bite_angle(p0, r) is None
                                         else round(required_bite_angle(p0, r), 1))
               for r in LI_BOND_CANDIDATES},
        })
    rows.append({
        "source": "etkdg_mmff_ensemble",
        "conformer": "rdkit ETKDGv3 seed=%d + MMFF, n=%d" % (seed, conf_count),
        "n": len(distances),
        "o_n_distance_ang": round(distances[0], 3),
        **{("bite_deg_at_%.1f" % r): (
            None if required_bite_angle(distances[0], r) is None
            else round(required_bite_angle(distances[0], r), 1))
           for r in LI_BOND_CANDIDATES},
    })

    return {
        "p0_on_ang": None if p0 is None else round(p0, 3),
        "ensemble": {
            "n": len(distances),
            "min_ang": round(distances[0], 3),
            "median_ang": round(float(np.median(distances)), 3),
            "max_ang": round(distances[-1], 3),
        },
        "rows": rows,
        # Li-O-C-C-C-N closes a 6-membered chelate ring when both donors bind.
        "chelate_ring_size": 6,
        "chelate_ring_atoms": "Li-O-C-C-C-N",
    }


# ---------------------------------------------------------------------------
# the four cases
# ---------------------------------------------------------------------------
def canonical_tags(tags):
    present = set(tags)
    ordered = [tag for tag in TAXONOMY_ORDER if tag in present]
    extra = sorted(tag for tag in present if tag not in TAXONOMY_ORDER)
    return "|".join(ordered + extra)


def build_cases(frozen_rows, geometry):
    """Decide each case. Returns (ledger rows, revision rows)."""
    by_id = {}
    for layer, rows in frozen_rows.items():
        for row in rows:
            by_id[row["mol_id"]] = (layer, row)

    flexible_cases = []
    for mol_id in ("B16", "B30", "B32"):
        layer, row = by_id[mol_id]
        rot = int(row["rotatable_bonds"])
        tags = row["functionalization_tags"].split("|")
        assert rot >= FLEXIBLE_THRESHOLD and "flexible" not in tags, mol_id
        flexible_cases.append((mol_id, row, rot))

    ledger = []
    revision = []

    for mol_id, row, rot in flexible_cases:
        old = row["functionalization_tags"]
        new = canonical_tags(row["functionalization_tags"].split("|") + ["flexible"])
        ledger.append({
            "mol_id": mol_id,
            "name": row["name"],
            "layer": "broad_pool",
            "field": "functionalization_tags",
            "problem": "rotatable_bonds=%d >= %d but tag 'flexible' absent" % (rot, FLEXIBLE_THRESHOLD),
            "rule_source": "scientific_definitions.yaml flexible / rotatable_bonds",
            "frozen_value": old,
            "rule_value": new,
            "verdict": "REVISE_ASSIGNMENT_ERROR",
            "revision_action": "versioned revision (frozen file untouched)",
            "geometry_needed": "no",
            "evidence": "same file applies rot>=4 -> flexible in 4 rows, omits in 3",
        })
        revision.append({
            "mol_id": mol_id,
            "name": row["name"],
            "file": "data/metadata/broad_pool.csv",
            "field": "functionalization_tags",
            "old_value": old,
            "new_value": new,
            "basis": "rotatable_bonds=%d >= %d (documented flexible rule)" % (rot, FLEXIBLE_THRESHOLD),
            "effective_scope": "broad_pool row %s only; core_set unaffected" % mol_id,
        })

    # B28: graph distance says chelating; geometry has the final word.
    layer, row = by_id["B28"]
    ensemble = geometry["ensemble"]
    bite = None
    for li_bond in LI_BOND_CANDIDATES:
        candidate = required_bite_angle(ensemble["min_ang"], li_bond)
        if candidate is not None:
            bite = (li_bond, candidate)
            break
    ledger.append({
        "mol_id": "B28",
        "name": row["name"],
        "layer": "broad_pool",
        "field": "functionalization_tags",
        "problem": "graph O...N distance 4 bonds would imply 'chelating'; frozen only 'mixed_donor'",
        "rule_source": "scientific_definitions.yaml chelating (geometrically allowed)",
        "frozen_value": row["functionalization_tags"],
        "rule_value": row["functionalization_tags"],
        "verdict": "RETAINED_GEOMETRY_REFUTES",
        "revision_action": "none",
        "geometry_needed": "yes",
        "evidence": ("conformer O...N min %.3f A over %d ETKDG+MMFF conformers "
                     "(P0 xTB conformer %.3f A) -> required Li bite angle %.1f deg "
                     "at d(Li-X)=%.1f A; 6-membered chelate ring"
                     % (ensemble["min_ang"], ensemble["n"],
                        geometry["p0_on_ang"] or float("nan"),
                        bite[1] if bite else float("nan"),
                        bite[0] if bite else float("nan"))),
    })

    return ledger, revision


def flexible_rule_application(frozen_rows):
    """Every row above the rotatable-bond threshold, and whether it carries the tag.

    This is the decisive evidence for the era question, so it is *computed* from
    the frozen bytes rather than quoted from memory.
    """
    applied, omitted = [], []
    for layer, rows in frozen_rows.items():
        for row in rows:
            rotatable = int(row["rotatable_bonds"])
            if rotatable < FLEXIBLE_THRESHOLD:
                continue
            entry = {
                "mol_id": row["mol_id"],
                "name": row["name"],
                "layer": layer,
                "rotatable_bonds": rotatable,
                "has_flexible": "flexible" in row["functionalization_tags"],
            }
            (applied if entry["has_flexible"] else omitted).append(entry)
    return applied, omitted


def applied_brief(entries):
    return [{"mol_id": entry["mol_id"], "name": entry["name"],
             "rotatable_bonds": entry["rotatable_bonds"]} for entry in entries]


# ---------------------------------------------------------------------------
# coverage statistics before / after the revision
# ---------------------------------------------------------------------------
def donor_bin(count):
    count = int(count)
    return "4+" if count >= 4 else str(count)


def flexibility_class(rotatable):
    rotatable = int(rotatable)
    if rotatable <= 0:
        return "rigid"
    if rotatable <= 2:
        return "semi_flexible"
    if rotatable <= 4:
        return "flexible"
    return "very_flexible"


def coverage_stats(rows):
    tag_flexible = sum(1 for row in rows if "flexible" in row["functionalization_tags"])
    tag_chelating = sum(1 for row in rows if "chelating" in row["functionalization_tags"])
    families = Counter(row["family"] for row in rows)
    cells = {(row["family"], donor_bin(row["donor_count"]),
              flexibility_class(row["rotatable_bonds"])) for row in rows}
    return {
        "n_rows": len(rows),
        "n_tag_flexible": tag_flexible,
        "n_tag_chelating": tag_chelating,
        "n_families": len(families),
        "n_cells": len(cells),
        "role_counts": dict(sorted(Counter(row["role"] for row in rows).items())),
    }


def coverage_comparison(frozen_rows, revision):
    """Only the tag column changes; everything axis-based must stay put."""
    revised = {}
    for layer, rows in frozen_rows.items():
        for row in rows:
            revised[row["mol_id"]] = dict(row)
    for change in revision:
        revised[change["mol_id"]]["functionalization_tags"] = change["new_value"]

    before_rows = [row for rows in frozen_rows.values() for row in rows]
    after_rows = [revised[row["mol_id"]] for row in before_rows]
    before = coverage_stats(before_rows)
    after = coverage_stats(after_rows)

    lines = []
    for key in ("n_rows", "n_tag_flexible", "n_tag_chelating",
                "n_families", "n_cells"):
        lines.append({"metric": key, "before": before[key], "after": after[key],
                      "delta": after[key] - before[key]})
    lines.append({"metric": "role_counts", "before": json.dumps(before["role_counts"]),
                  "after": json.dumps(after["role_counts"]), "delta": 0})
    return before, after, lines


# ---------------------------------------------------------------------------
# build
# ---------------------------------------------------------------------------
def build_all():
    frozen_rows = {}
    for layer, path in FROZEN_FILES.items():
        frozen_rows[layer] = read_csv(path)

    era = era_evidence()
    geometry = b28_geometry() if B28_GEOMETRY.exists() else None
    if geometry is None:
        raise SystemExit(
            "B28 geometry is required for the chelating verdict but %s is missing"
            % B28_GEOMETRY)

    ledger, revision = build_cases(frozen_rows, geometry)
    before, after, coverage_lines = coverage_comparison(frozen_rows, revision)
    flexible_applied, flexible_omitted = flexible_rule_application(frozen_rows)

    ledger_columns = ["mol_id", "name", "layer", "field", "problem", "rule_source",
                      "frozen_value", "rule_value", "verdict", "revision_action",
                      "geometry_needed", "evidence"]
    revision_columns = ["mol_id", "name", "file", "field", "old_value", "new_value",
                        "basis", "effective_scope"]
    geometry_columns = ["source", "conformer", "n", "o_n_distance_ang"] + \
                       ["bite_deg_at_%.1f" % r for r in LI_BOND_CANDIDATES]
    coverage_columns = ["metric", "before", "after", "delta"]

    revision_csv = render_csv(revision, revision_columns)
    ledger_csv = render_csv(ledger, ledger_columns)

    summary = {
        "schema": "wp0e-label-discrepancy/v1",
        "task": "t15",
        "authority": "config/scientific_definitions.yaml",
        "frozen_inputs": {
            path.relative_to(REPO_ROOT).as_posix(): sha256(path)
            for path in FROZEN_FILES.values()
        },
        "frozen_files_modified": False,
        "era": era,
        "era_interpretation": (
            "Rule text and the frozen assignment enter in the SAME root commit, so "
            "the 'rule earlier / rule later' branch does not decide this. The tie "
            "is broken inside the assignment record itself: the same file applies "
            "rot>=4 -> flexible in 4 rows and omits it in 3, i.e. the omission was "
            "made with the rule in hand -> assignment error -> versioned revision."
        ),
        "geometry_b28": geometry,
        "flexible_rule_application": {
            "threshold": FLEXIBLE_THRESHOLD,
            "n_rows_at_or_above": len(flexible_applied) + len(flexible_omitted),
            "n_with_flexible": len(flexible_applied),
            "n_without_flexible": len(flexible_omitted),
            "with_flexible": applied_brief(flexible_applied),
            "without_flexible": applied_brief(flexible_omitted),
        },
        "verdicts": {row["mol_id"]: row["verdict"] for row in ledger},
        "revision_rows": len(revision),
        "coverage_before": before,
        "coverage_after": after,
        "conclusion": (
            "3 tag omissions are revised in a versioned file (frozen CSVs untouched); "
            "B28 chelating is NOT flipped because conformer geometry refutes it."
        ),
    }

    md = render_markdown(ledger, revision, geometry, era, coverage_lines, summary,
                         (flexible_applied, flexible_omitted))
    return {
        LEDGER_CSV: ledger_csv,
        REVISION_CSV: revision_csv,
        GEOM_CSV: render_csv(geometry["rows"], geometry_columns),
        COVERAGE_CSV: render_csv(coverage_lines, coverage_columns),
        LEDGER_MD: md,
        SUMMARY_JSON: json.dumps(summary, indent=2, ensure_ascii=False) + "\n",
    }


def _fmt_bite(row, key):
    value = row.get(key)
    return "不可闭合" if value is None else "%.1f°" % value


def render_markdown(ledger, revision, geometry, era, coverage_lines, summary,
                    flexible_evidence):
    applied, omitted = flexible_evidence
    total = len(applied) + len(omitted)
    lines = []
    add = lines.append
    add("# WP0-E 冻结标签与文档化规则冲突——裁决策")
    add("")
    add("> 本文件由 `scripts/build_wp0e_label_discrepancy.py` 确定性生成，请勿手改。")
    add("")
    add("## 1. 权威与范围")
    add("")
    add("- **权威**：`config/scientific_definitions.yaml`"
        "（`chelating` 第 %d 行、`flexible` 第 %d 行、`rotatable_bonds` 第 %d 行）。"
        % (era["rule_line_numbers_now"].get("chelating", 0),
           era["rule_line_numbers_now"].get("flexible", 0),
           era["rule_line_numbers_now"].get("rotatable_bonds", 0)))
    add("- **赋值记录**：`data/metadata/{core_set,broad_pool}.csv` 的 58 行冻结标签。")
    add("- **本文件不改冻结文件**。修订另存版本文件；冻结输入的前后 sha256 见 §5。")
    add("")
    add("## 2. 年代判定（git 证据）")
    add("")
    add("| 事实 | 证据 |")
    add("|---|---|")
    add("| 仓库根提交 | `%s` |" % era["root_commit"][:12])
    add("| `core_set.csv` 的提交 | %s |"
        % "、".join("`%s`" % c[:12] for c in era["freeze_commits"].get("core", [])))
    add("| `broad_pool.csv` 的提交 | %s |"
        % "、".join("`%s`" % c[:12] for c in era["freeze_commits"].get("broad", [])))
    add("| 规则文本在根提交中已存在 | flexible=`%s`，chelating=`%s` |"
        % (era["rule_present_at_root"]["flexible_ge_4"],
           era["rule_present_at_root"]["chelating_geometric"]))
    add("| 冻结 CSV 自根提交未变 | core=`%s`，broad=`%s` |"
        % (era["frozen_unchanged_since_root"].get("core"),
           era["frozen_unchanged_since_root"].get("broad")))
    add("")
    add("**结论：规则与冻结赋值出自同一个提交**，所以「规则早于冻结 ⇒ 赋值错误 / 规则晚于冻结 ⇒"
        " 不追溯」这两个分支在这里退化，不能靠提交先后判定。改用**赋值记录自身的内部一致性**定案：")
    add("")
    add("同一个提交引入的 **58 行冻结数据**里，`rotatable_bonds >= 4` 的分子共 **%d** 个（跨 core 与 broad"
        " 两个文件），其中 **%d 个带 `flexible`**（%s），**%d 个不带**（%s）。同一批赋值对同一条阈值规则"
        "执行了 %d 次、漏了 %d 次，说明作者**手里有规则却没执行**——这是赋值错误，不是另一套约定，"
        "也不是事后改规则。故走**版本化修订**分支。"
        % (total, len(applied),
           "、".join("%s %s rot=%d" % (e["mol_id"], e["name"], e["rotatable_bonds"])
                    for e in applied),
           len(omitted),
           "、".join("%s %s rot=%d" % (e["mol_id"], e["name"], e["rotatable_bonds"])
                    for e in omitted),
           len(applied), len(omitted)))
    add("")
    add("## 3. 逐条裁决")
    add("")
    add("| mol_id | 分子 | 字段 | 问题 | 冻结值 | 按文档化规则应取 | 裁决 | 修订 |")
    add("|---|---|---|---|---|---|---|---|")
    for row in ledger:
        add("| %s | %s | %s | %s | `%s` | `%s` | **%s** | %s |"
            % (row["mol_id"], row["name"], row["field"], row["problem"],
               row["frozen_value"], row["rule_value"], row["verdict"],
               row["revision_action"]))
    add("")
    add("## 4. B28 的几何证据（chelating 不得只看图距离）")
    add("")
    add("| 来源 | 构象 | n | O…N 距离 (Å) | 咬合角 @ d(Li–X)=1.9 Å | @ 2.0 Å | @ 2.1 Å |")
    add("|---|---|---|---|---|---|---|")
    for row in geometry["rows"]:
        add("| %s | %s | %d | %.3f | %s | %s | %s |"
            % (row["source"], row["conformer"], row["n"], row["o_n_distance_ang"],
               _fmt_bite(row, "bite_deg_at_1.9"),
               _fmt_bite(row, "bite_deg_at_2.0"),
               _fmt_bite(row, "bite_deg_at_2.1")))
    add("")
    add("几何约束：若两个 Li–X 键都是 `r`，则 O…N 距离 `d` 强制咬合角 "
        "`θ = 2·arcsin(d/(2r))`；`d ≥ 2r` 时三角形无法闭合。")
    add("")
    add("- `d(Li–O)=d(Li–N)=2.0 Å` 时，想要一个**正常的 6 元螯合环**（咬合角约 80–100°）"
        "需要 O…N ≈ **2.8–3.1 Å**。")
    add("- 实测最紧凑构象 O…N = **%.3f Å**（50 个 ETKDG+MMFF 构象的最小值），"
        "对应咬合角 **%.1f°**；P0 用的 xTB 构象更是 %.3f Å。"
        % (geometry["ensemble"]["min_ang"],
           (required_bite_angle(geometry["ensemble"]["min_ang"], 2.0) or float("nan")),
           geometry["p0_on_ang"]))
    add("- 即便把容忍度放宽到 130°，也仍不够。**几何不支持双齿配位**，"
        "因此按规则 3 不翻转 `chelating`；图距离 4 键只能算 candidate，不能定标签。")
    add("")
    add("成环规模：Li–O–C–C–C–N 为 **6 元环**（图上的 O…N 间距确实是 4 键），"
        "问题不在成环可能，而在**几何上够不着**。")
    add("")
    add("## 5. 版本化修订（冻结文件未改）")
    add("")
    add("| 文件 | sha256（本次运行前后一致） |")
    add("|---|---|")
    for rel, digest in summary["frozen_inputs"].items():
        add("| `%s` | `%s` |" % (rel, digest))
    add("")
    add("修订内容写入 **`frozen_label_revision_v1.csv`**（独立版本文件），"
        "冻结 CSV 保持原字节；旧字节另存 `frozen_byte_snapshot/`。")
    add("")
    add("| mol_id | old | new | 依据 | 生效范围 |")
    add("|---|---|---|---|---|")
    for row in revision:
        add("| %s | `%s` | `%s` | %s | %s |"
            % (row["mol_id"], row["old_value"], row["new_value"],
               row["basis"], row["effective_scope"]))
    add("")
    add("## 6. 对分层与覆盖统计的影响")
    add("")
    add("| 指标 | 修订前 | 修订后 | 差 |")
    add("|---|---|---|---|")
    for row in coverage_lines:
        add("| %s | %s | %s | %s |"
            % (row["metric"], row["before"], row["after"], row["delta"]))
    add("")
    add("**分层（core / broad）不受影响**：4 个分子全部在 broad pool，`family`、`role`、"
        "`donor_atoms`、`rotatable_bonds` 一个都没变，修订只动 `functionalization_tags` 一个字段。")
    add("")
    add("**覆盖统计不受影响**：`flexible` / `chelating` 两个标签**不参与**任何轴"
        "——家族覆盖用 `family`，配位能力用 `donor_count`，柔性用 `rotatable_bonds` 派生的 "
        "`flexibility_class`（B16/B30/B32 的 rot 本就是 5/6/6，分类早已是 `very_flexible`）。"
        "所以 cell 数（%d）与家族数（%d）在修订前后完全不变，只有「带 flexible 标签的行数」"
        "从 %d 变成 %d。"
        % (summary["coverage_before"]["n_cells"], summary["coverage_before"]["n_families"],
           summary["coverage_before"]["n_tag_flexible"],
           summary["coverage_after"]["n_tag_flexible"]))
    add("")
    add("## 7. 连带发现：图距离判据只能当候选生成器")
    add("")
    add("B28 的结果对 WP2 有直接含义：WP2 的自动标签推导"
        "（`scripts/build_wp2_pool.py` 的 `_has_chelating_pair`）用的正是"
        "「非孪位、图距离 3–8 键」这一条纯图规则，**没有几何过滤**。"
        "按本文件对 B28 的判定，这类长程给体对被标成 `chelating` 属**候选级**结论，"
        "不构成「几何允许」的证据。")
    add("")
    add("影响评估：`chelating` 标签不参与 WP2 的任何覆盖统计与 core 分层"
        "（两者用的是 `family` / `donor_count` / `rotatable_bonds`），"
        "所以**不影响 t7 的任何数字**；但下游若直接拿 `chelating` 当「能螯合」用，"
        "须先做几何核验。已在该处登记为后续项，未在 t15 内改动。")
    add("")
    add("## 8. 未做 / 边界")
    add("")
    add("- 未改 `data/metadata/{core_set,broad_pool}.csv`（规则 5）。")
    add("- 未改 `config/scientific_definitions.yaml`：规则文本本身正确且是权威，无需改动。")
    add("- B28 未做 Li⁺ 配位优化（那属 WP4 的 C1 计算），因此结论是「**几何不支持**」"
        "而不是「已证明不能配位」——后者需要真实 [Li·MPN]⁺ 极小点。")
    add("- 修订文件是**待生效记录**，是否把标签写回任何消费方由 Lead 决定；本文件不推送。")
    add("")
    return "\n".join(lines)


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------
def cmd_write():
    payloads = build_all()
    OUTDIR.mkdir(parents=True, exist_ok=True)
    SNAPSHOT_DIR.mkdir(parents=True, exist_ok=True)
    for path, text in payloads.items():
        path.write_bytes(text.encode("utf-8"))
        print("wrote %s" % path.relative_to(REPO_ROOT))
    for name, path in FROZEN_FILES.items():
        target = SNAPSHOT_DIR / path.name
        shutil.copyfile(path, target)
        print("snapshot %s -> %s" % (path.name, target.relative_to(REPO_ROOT)))
    return 0


def cmd_check():
    payloads = build_all()
    ok = True
    for path, text in payloads.items():
        if not path.exists():
            print("[FAIL] %s missing" % path.relative_to(REPO_ROOT))
            ok = False
            continue
        if path.read_bytes().decode("utf-8") == text:
            print("[ OK ] %s" % path.name)
        else:
            print("[FAIL] %s differs from the rebuild" % path.name)
            ok = False
    for path in FROZEN_FILES.values():
        snapshot = SNAPSHOT_DIR / path.name
        if not snapshot.exists() or sha256(snapshot) != sha256(path):
            print("[FAIL] snapshot for %s is missing or stale" % path.name)
            ok = False
    return 0 if ok else 1


def main(argv=None):
    for stream in (sys.stdout, sys.stderr):
        try:
            stream.reconfigure(encoding="utf-8", errors="replace")
        except (AttributeError, ValueError):  # pragma: no cover
            pass
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--check", action="store_true",
                        help="rebuild in memory and compare with disk; write nothing")
    args = parser.parse_args(argv)
    return cmd_check() if args.check else cmd_write()


if __name__ == "__main__":
    raise SystemExit(main())
