"""UER057-UER065: environment response bundle invariants from frozen 2.4 outputs."""
from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

from uer.paths import workspace  # noqa: E402


def _f():
    ws = workspace()
    return json.loads((ws / "08_evidence/06_独立审计与历史复验/UER_v1/UER057_065_ENVIRONMENT_BUNDLE.json")
                      .read_text(encoding="utf-8"))


class TestEnvironmentBundle:
    def test_explicit_cluster_dHOMO(self):
        d = {r["molecule"]: r for r in _f()["explicit_cluster"]}
        assert abs(d["DMC"]["dHOMO_explicit_cluster"] - 3.3859) < 1e-3
        assert abs(d["DME"]["dHOMO_explicit_cluster"] - 3.7570) < 1e-3

    def test_ion_K_summary(self):
        k = {r["molecule"]: r for r in _f()["ion_K_summary"]}
        assert abs(k["DMC"]["dHOMO"] - 3.7235) < 1e-3

    def test_capability_matrix(self):
        caps = _f()["capability_matrix"]
        assert len(caps) >= 10
        assert all("available" in c for c in caps)

    def test_scientific_status_not_overclaimed(self):
        s = _f()["scientific_status"]
        assert "NOT_IDENTIFIABLE" in s["Li_specificity"]
        assert "NOT_IDENTIFIABLE" in s["many_body"]
        assert "NOT_ESTABLISHED" in s["reduction_axis"]

    def test_dec_minimum_has_imaginary_mode(self):
        dec = _f()["dec_minimum"]
        assert dec["saddle"]["imaginary_frequencies_cm-1"][0] < 0

    def test_finite_field_present(self):
        ff = _f()["finite_field"]
        assert abs(ff["relative_difference"]) < 0.01
