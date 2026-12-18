#!/usr/bin/env python
"""Read-only WP2 runtime/scientific progress snapshot.

Runtime progress counts only payloads whose explicit ``status`` is ``computed``.
Scientific acceptance is deliberately stricter and is limited to the four main
states: normal termination, converged optimization, and zero imaginary modes.
"""
from __future__ import annotations

from pathlib import Path as _ReorgPath
import sys as _reorg_sys

_reorg_sys.path.insert(0, str(_ReorgPath(__file__).resolve().parents[1]))
import _paths  # noqa: F401,E402  (仓库根 + scripts/production/* 注册到 sys.path)

import csv
import hashlib
import json
from pathlib import Path

try:                       # 与 scripts/production/* 的 _paths 约定一致：可在包内直接 import
    import opt_converged_qc
except ImportError:        # pragma: no cover - 仅在模块搜索路径异常时触发
    from . import opt_converged_qc  # type: ignore


def _opt_pass(value):
    """WP0-B：Opt 收敛的读路径判定（fail-closed）。

    - 新三态 ``"PASS"`` / 历史 marker 派生值 ``"true"`` ⇒ 通过（见
      ``opt_converged_qc.is_pass_compatible`` 的解释）；
    - ``"UNKNOWN"`` / ``"FAIL"`` / ``"false"`` / **缺键** ⇒ 不通过。

    旧代码在这里写的是 ``row.get("opt_converged", "true")`` —— **缺键默认成真**，
    正是 R3-C08 讲的"空值转真值"在读端的同一形态。本函数把默认值改成"不通过"。
    """
    return opt_converged_qc.is_pass_compatible(value)


def _row_opt_pass(row):
    """显式判决优先；只有没有新字段的历史记录才走 legacy 兼容读路径。"""
    if "opt_converged_status" in row:
        return opt_converged_qc.is_pass(row["opt_converged_status"])
    return _opt_pass(row.get("opt_converged"))


STATES = ("M", "M_plus", "LiM_plus", "LiM_2plus", "M_tzvpd")
MAIN_STATES = STATES[:4]
METADATA = Path("data/metadata/physics_completion_set.csv")
FROZEN_LEDGER = Path("outputs/physics_completion/free_states/production_ledger.csv")


def _read_csv(path: Path):
    if not path.is_file():
        return []
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def main_molecules(repo: Path):
    rows = _read_csv(repo / METADATA)
    return [(row["mol_id"], row["name"]) for row in rows
            if row.get("cohort") == "main" and row.get("mol_id") and row.get("name")]


def _strict(row):
    return (row.get("status") == "computed"
            and str(row.get("terminated", "")).lower() == "true"
            and _row_opt_pass(row)
            and str(row.get("imaginary_modes", "")) == "0")


def _frozen_accepted(row):
    """The generated production ledger contains only already-QC-filtered rows.

    Older ledger schemas do not repeat ``terminated``/``opt_converged``; require
    their explicit values when present, while always requiring computed/zero-imag.
    """
    if row.get("status") != "computed" or str(row.get("imaginary_modes", "")) != "0":
        return False
    # WP0-B：原来这里是（对同名字段）row.get("opt_converged", "true")，
    # 缺键即"真"——fail-open。现在缺键 ⇒ 不通过；显式判决优先于 legacy。
    # t30/F3：terminated 也不许缺键默认成真；必须显式 "true" 才算正常结束。
    terminated = row.get("terminated")
    if terminated is None or str(terminated).strip() == "":
        return False
    return (str(terminated).lower() == "true"
            and _row_opt_pass(row))


def _aggregate_hash(items):
    digest = hashlib.sha256()
    for label, data in items:
        digest.update(label.encode("utf-8"))
        digest.update(b"\0")
        digest.update(data)
        digest.update(b"\0")
    return digest.hexdigest()


def build_snapshot(repo: Path):
    repo = Path(repo)
    molecules = main_molecules(repo)
    if len(molecules) != 12:
        raise ValueError("WP2 main cohort must contain exactly 12 molecules, got %d" % len(molecules))

    runtime_legs = []
    main_runtime_legs = []
    scientific_legs = []
    hash_items = []
    metadata_path = repo / METADATA
    hash_items.append((METADATA.as_posix(), metadata_path.read_bytes()))
    for mol_id, name in molecules:
        for state in STATES:
            rel = Path("work/wp2prod") / name / state / ("%s_%s.json" % (name, state))
            path = repo / rel
            data = path.read_bytes() if path.is_file() else b"<missing>"
            hash_items.append((rel.as_posix(), data))
            if not path.is_file():
                continue
            try:
                row = json.loads(data.decode("utf-8"))
            except (UnicodeDecodeError, json.JSONDecodeError):
                continue
            leg_id = "%s|%s" % (mol_id, state)
            if row.get("status") == "computed":
                runtime_legs.append(leg_id)
                if state in MAIN_STATES:
                    main_runtime_legs.append(leg_id)
            if state in MAIN_STATES and _strict(row):
                scientific_legs.append(leg_id)

    ledger_path = repo / FROZEN_LEDGER
    ledger_data = ledger_path.read_bytes() if ledger_path.is_file() else b"<missing>"
    frozen_legs = []
    for row in _read_csv(ledger_path):
        if row.get("state") in MAIN_STATES and _frozen_accepted(row):
            frozen_legs.append(row.get("record_id") or "%s|%s" % (row.get("mol_id", ""), row["state"]))

    scientific_set = sorted(set(scientific_legs))
    frozen_set = sorted(set(frozen_legs))
    return {
        "runtime": {"computed": len(set(runtime_legs)), "total": len(molecules) * len(STATES),
                    "computed_legs": sorted(set(runtime_legs))},
        "main_runtime": {"computed": len(set(main_runtime_legs)),
                         "total": len(molecules) * len(MAIN_STATES),
                         "computed_legs": sorted(set(main_runtime_legs))},
        "scientific": {"accepted": len(scientific_set),
                       "total": len(molecules) * len(MAIN_STATES),
                       "accepted_legs": scientific_set},
        "frozen": {"accepted": len(frozen_set), "total": len(molecules) * len(MAIN_STATES),
                   "accepted_legs": frozen_set},
        "runtime_input_sha256": _aggregate_hash(hash_items),
        "scientific_ledger_sha256": hashlib.sha256(ledger_data).hexdigest(),
        "stale": scientific_set != frozen_set,
        "input_paths": [METADATA.as_posix(), "work/wp2prod/**/<name>_<state>.json",
                        FROZEN_LEDGER.as_posix()],
    }
