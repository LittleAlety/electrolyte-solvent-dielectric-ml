"""UER032-UER042: independent re-acceptance of historical repairs (frozen artifacts)."""
from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

from uer.paths import workspace  # noqa: E402


class TestHistoricalFixAudit:
    def _facts(self):
        ws = workspace()
        return json.loads((ws / "08_evidence/06_独立审计与历史复验/UER_v1/UER_HISTORICAL_FIX_AUDIT.json")
                          .read_text(encoding="utf-8"))

    def test_all_checks_pass(self):
        f = self._facts()
        assert f["n_checks"] == 11
        assert f["n_pass"] == 11
        assert all(c["pass"] for c in f["checks"])

    def test_each_wp_covered(self):
        wps = {c["wp"] for c in self._facts()["checks"]}
        assert wps == {f"UER0{n}" for n in range(32, 43)}

    def test_litigation_checks(self):
        f = self._facts()
        by_wp = {c["wp"]: c for c in f["checks"]}
        assert by_wp["UER033"]["evidence"]["overlap"] == 0
        assert by_wp["UER034"]["evidence"]["nma_eligible_rows"] == 0
        assert by_wp["UER040"]["evidence"]["max_folds_per_group"] == 1
