"""UER044-UER048: unified interface adapters expose their capability honestly."""
from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

from uer.interfaces import (  # noqa: E402
    Capability, MdWorkflow, QuantumAdapter, MLInterface,
    UncertaintyInterface, FeaturePanel, capability_report,
)


class TestCapabilityReport:
    def test_all_expected_modules_probed(self):
        rep = capability_report()
        for name in ("quantum.orca", "quantum.xtb", "quantum.qc", "quantum.provenance",
                     "features.xtb", "features.kpi", "ml.applicability", "ml.numerics",
                     "uncertainty", "robustness", "thermoml"):
            assert name in rep
            assert "available" in rep[name]

    def test_core_quantum_available(self):
        rep = capability_report()
        assert rep["quantum.orca"]["available"] is True
        assert rep["quantum.xtb"]["available"] is True


class TestQuantumAdapter:
    def test_parse_orca_minimal(self):
        text = ("ORCA TERMINATED NORMALLY\n"
                "SCF CONVERGED AFTER 12 CYCLES\n"
                "FINAL SINGLE POINT ENERGY       -343.552362373181\n")
        q = QuantumAdapter()
        out = q.parse_orca(text, required=("final_energy_eh",))
        assert abs(out["final_energy_eh"] - (-343.552362373181)) < 1e-12

    def test_version_read(self):
        q = QuantumAdapter()
        assert q.version("Program Version 6.1.1") == "6.1.1"


class TestMdWorkflow:
    def test_capability_flags_incomplete(self):
        md = MdWorkflow(force_field="openff-2.2.0", ensemble="NVT")
        cap = md.capability()
        assert cap["status"] == "BLOCKED_ENVIRONMENT_INCOMPLETE"
        assert any("BF4" in g for g in cap["gaps"])


class TestFeaturePanel:
    def test_eligible_mask(self):
        fp = FeaturePanel()
        rows = [
            {"qc_grade": "QC-A", "eligible": "true", "identity_status": "resolved"},
            {"qc_grade": "QC-B", "eligible": "true", "identity_status": "resolved"},
            {"qc_grade": "QC-A", "eligible": "false", "identity_status": "resolved"},
            {"qc_grade": "QC-A", "eligible": "true", "identity_status": "tautomer_conflict_unresolved"},
        ]
        assert fp.eligible_mask(rows) == [True, False, False, False]

    def test_panel_assets_listed(self):
        fp = FeaturePanel()
        ids = [a["asset_id"] for a in fp.panel_assets()]
        assert "ASSET-PANEL-DIELECTRIC-V1" in ids


class TestMLInterface:
    def test_models(self):
        m = MLInterface()
        assert type(m.make_model("Ridge", 1.0)).__name__ == "Ridge"
        assert type(m.make_model("elasticnet", 0.1)).__name__ == "ElasticNet"

    def test_unknown_model(self):
        import pytest
        with pytest.raises(ValueError):
            MLInterface().make_model("bogus", 1.0)


class TestUncertaintyInterface:
    def test_abstain(self):
        u = UncertaintyInterface()
        assert u.abstain(0.2, 0.1) is True
        assert u.abstain(0.05, 0.1) is False

    def test_bootstrap_ci(self):
        u = UncertaintyInterface()
        ci = u.bootstrap_ci(lambda rng: float(rng.normal()), n_boot=200, seed=1)
        assert len(ci) == 2 or isinstance(ci, tuple)
