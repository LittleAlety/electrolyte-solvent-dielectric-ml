"""UER030: lineage graph, invalidation propagation and no-cycle invariants."""
from __future__ import annotations

import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

from uer.lineage import LineageGraph  # noqa: E402


def _graph():
    rows = [
        {"asset_id": "A11-01", "parent_asset_id": "A10-MANIFEST"},
        {"asset_id": "A11-02", "parent_asset_id": "A10-MANIFEST"},
        {"asset_id": "PANEL", "parent_asset_id": "A11-01"},
    ]
    return LineageGraph(rows, {"A10-MANIFEST", "A11-01", "A11-02", "PANEL"})


class TestLineageGraph:
    def test_topo_order(self):
        g = _graph()
        order = g.topo_order()
        assert order.index("A10-MANIFEST") < order.index("A11-01") < order.index("PANEL")

    def test_descendants_transitive(self):
        g = _graph()
        assert g.descendants("A10-MANIFEST") == {"A11-01", "A11-02", "PANEL"}
        assert g.descendants("PANEL") == set()

    def test_ancestors(self):
        g = _graph()
        assert g.ancestors("PANEL") == {"A11-01", "A10-MANIFEST"}

    def test_stale_propagation(self):
        g = _graph()
        assert g.stale({"A10-MANIFEST"}) == {"A10-MANIFEST", "A11-01", "A11-02", "PANEL"}
        assert g.stale({"A11-01"}) == {"A11-01", "PANEL"}

    def test_cycle_detected(self):
        rows = [
            {"asset_id": "X", "parent_asset_id": "Y"},
            {"asset_id": "Y", "parent_asset_id": "X"},
        ]
        g = LineageGraph(rows, {"X", "Y"})
        with pytest.raises(ValueError):
            g.topo_order()

    def test_orphans(self):
        g = LineageGraph([], {"A", "B"})
        assert g.orphans() == ["A", "B"]

    def test_registry_lineage_is_acyclic(self):
        import csv
        from uer.paths import workspace
        ws = workspace()
        reg = ROOT / "registry"
        rows = list(csv.DictReader((reg / "DATA_LINEAGE.csv").open(encoding="utf-8")))
        g = LineageGraph(rows)
        order = g.topo_order()
        assert order
        # real registry: A v1.1 increment derived from A v1.0 manifest
        assert "ASSET-A11-MANIFEST" in g.descendants("ASSET-A10-MANIFEST")
