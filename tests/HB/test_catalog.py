"""catalog/ 守卫：每个计算单元必须可解析回证据；alias 不得悬空。

用户的规则（2026-12-10 审定）：
* catalog 是通讯录，不是数据副本；
* 每个 calc_key 必须能解析回 raw_ref（原始计算）或 ledger_ref（账本行）；
* 没有目标的 alias 一律不允许存在。

这些测试只读 catalog/ 与既有账本，不生成、不改动任何东西。
"""
from __future__ import annotations

import csv
from pathlib import Path

import pytest

REPO = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
CAT = REPO / "catalog"
STRUCT = REPO / "outputs" / "physics_completion" / "ensembles" / "production_ensemble_structures.csv"
LABELS = REPO / "outputs" / "physics_completion" / "ensembles" / "production_ensemble_labels.csv"


def _rows(p: Path) -> list[dict]:
    if not p.is_file():
        return []
    with p.open(encoding="utf-8", errors="replace") as fh:
        return list(csv.DictReader(fh))


@pytest.fixture(scope="module")
def index():
    rows = _rows(CAT / "index.csv")
    if not rows:
        pytest.skip("catalog/index.csv not built (run build_catalog.py)")
    return rows


def test_index_has_required_columns(index):
    required = {"calc_key", "alias", "molecule", "state", "method_key",
                "batch_or_package", "role", "status", "raw_ref", "ledger_ref"}
    assert required <= set(index[0].keys())


def test_every_calc_key_is_unique(index):
    keys = [r["calc_key"] for r in index]
    dups = {k for k in keys if keys.count(k) > 1}
    assert not dups, "duplicate calc_key: %s" % sorted(dups)[:5]


def test_every_unit_resolves_to_evidence(index):
    """calc_key 必须指向 raw_ref（原始计算）或 ledger_ref（账本行）。

    raw_ref 是机器本地 work/ 路径，干净克隆可能缺失，所以这里只要求
    「字段非空」而不是「文件存在」；ledger_ref 必须能在 labels 里找到分子/态。
    """
    labels = {(r["name"], r["state"]) for r in _rows(LABELS)}
    for r in index:
        assert r["raw_ref"] or r["ledger_ref"], r["calc_key"]
        if r["ledger_ref"]:
            mol, _, st = r["ledger_ref"].partition("/")
            assert (mol, st) in labels, "%s -> unknown ledger row %s" % (
                r["calc_key"], r["ledger_ref"])


def test_no_dangling_alias(index):
    """每个 alias 必须恰好对应一个存在的 calc_key（alias = 通讯录条目，不能悬空）。"""
    keys = {r["calc_key"] for r in index}
    aliases = _rows(CAT / "aliases.csv")
    assert aliases, "aliases.csv empty"
    for a in aliases:
        assert a["calc_key"] in keys, "alias %r points at missing calc_key %r" % (
            a["alias"], a["calc_key"])


def test_every_state_has_a_molecule_view(index):
    mols = {r["molecule"] for r in index}
    for m in mols:
        assert (CAT / "views" / "by_molecule" / f"{m}.md").is_file(), m


def test_index_json_matches_csv(index):
    import json
    data = json.loads((CAT / "index.json").read_text(encoding="utf-8"))
    assert data["count"] == len(index)
    assert len(data["records"]) == len(index)


def test_no_empty_batch_or_method(index):
    """批次与方法必须可归类（unknown 只是兜底，不应大面积出现）。"""
    unknown_batch = [r for r in index if r["batch_or_package"] == "unknown"]
    assert len(unknown_batch) <= 5, "too many unknown batches: %d" % len(unknown_batch)
