"""UER050: global integration smoke — unified interfaces + registries + datasets
can be imported and cross-referenced in one clean process."""
from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

from uer.interfaces import capability_report  # noqa: E402
from uer.paths import workspace  # noqa: E402
from uer.registry import AssetRegistry, check_canonical_paths  # noqa: E402
from uer.lineage import LineageGraph  # noqa: E402


class TestUerIntegrationSmoke:
    def test_capabilities_available(self):
        rep = capability_report()
        assert rep["quantum.orca"]["available"] is True
        assert rep["uncertainty"]["available"] is True
        assert rep["thermoml"]["available"] is True

    def test_registry_and_lineage_consistent(self):
        ws = workspace()
        reg = AssetRegistry(ROOT / "registry")
        errs = check_canonical_paths(reg.assets, ws)
        assert not errs, errs[:5]
        import csv
        rows = list(csv.DictReader((ROOT / "registry/DATA_LINEAGE.csv").open(encoding="utf-8")))
        g = LineageGraph(rows, set(reg.assets))
        order = g.topo_order()
        assert len(order) >= len(reg.assets)
        bad = [a for a in reg.assets if not reg.verify_content(a, ws)["ok"]]
        assert not bad, bad[:5]

    def test_wp_register_present(self):
        rows = json.loads((ROOT / "registry/status/RESEARCH_STATE.json").read_text(encoding="utf-8"))
        assert rows["wp_register"]["total"] == 130

    def test_new_data_layers_present(self):
        ws = workspace()
        for rel in ("06_data/02_标准化数据/thermoml/dielectric_observations_normalized_v1.csv",
                    "06_data/02_标准化数据/molecular_identity/molecule_identity_normalized_v1.csv",
                    "06_data/04_冻结研究面板/panel_dielectric_static_293_303K_v1.csv"):
            assert (ws / rel).exists(), rel
