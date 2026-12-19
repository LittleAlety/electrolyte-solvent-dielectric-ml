"""UER v1.1: 64-WP register integrity and parallel dependency design."""
from __future__ import annotations

import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
REG = ROOT / "docs" / "WORK_PACKAGE_REGISTER_v1.1.csv"
DEP = ROOT / "docs" / "WP_DEPENDENCIES_v1.1.csv"


def _rows():
    with REG.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def _deps():
    return {r["wp_id"]: [d for d in r["depends_on"].split(";") if d] for r in csv.DictReader(DEP.open(encoding="utf-8"))}


class TestV11Register:
    def test_64_wps_23_columns(self):
        with REG.open(encoding="utf-8", newline="") as f:
            rows = list(csv.reader(f))
        assert len(rows[0]) == 23
        assert all(len(r) == 23 for r in rows[1:]), "v1.1 register rows must have 23 columns"
        assert len(rows) - 1 == 64
        assert len({r[0] for r in rows[1:]}) == 64

    def test_status_values_are_known(self):
        allowed = {"pending", "in_progress", "partial", "done", "blocked_resource"}
        rows = _rows()
        assert {r["status"] for r in rows} <= allowed

    def test_dependency_table_matches_register(self):
        reg = {r["wp_id"]: [d for d in r["dependencies"].split(";") if d] for r in _rows()}
        dep = _deps()
        assert reg == dep
        ids = set(reg)
        for w, ds in reg.items():
            assert set(ds) <= ids, f"{w}: unknown deps {set(ds) - ids}"

    def test_dependency_graph_acyclic(self):
        reg = {r["wp_id"]: [d for d in r["dependencies"].split(";") if d] for r in _rows()}
        indeg = {w: 0 for w in reg}
        for w, ds in reg.items():
            for d in ds:
                indeg[w] += 1
        stack = [w for w in reg if indeg[w] == 0]
        seen = 0
        while stack:
            w = stack.pop()
            seen += 1
            for c, ds in reg.items():
                if w in ds:
                    indeg[c] -= 1
                    if indeg[c] == 0:
                        stack.append(c)
        assert seen == len(reg)

    def test_cd_def_parallel_after_base(self):
        reg = {r["wp_id"]: [d for d in r["dependencies"].split(";") if d] for r in _rows()}

        def ancestors(w):
            out = set()
            todo = list(reg[w])
            while todo:
                x = todo.pop()
                if x not in out:
                    out.add(x)
                    todo.extend(reg.get(x, []))
            return out

        for w in ("U11-C01", "U11-D01", "U11-E01", "U11-F01"):
            anc = ancestors(w)
            assert all(a.startswith(("U11-A", "U11-B")) for a in anc), (w, anc)
        # synthesis nodes may also inherit the shared A/B base, but nothing else
        for w, own in (("U11-C10", "U11-C"), ("U11-D12", "U11-D")):
            non_base = [a for a in ancestors(w) if not a.startswith(("U11-A", "U11-B"))]
            assert all(a.startswith(own) for a in non_base), (w, non_base)
        # G is the cross-scale join of C/D/E/F
        ganc = ancestors("U11-G01")
        assert {"U11-C10", "U11-D12", "U11-E10", "U11-F08"} <= ganc
