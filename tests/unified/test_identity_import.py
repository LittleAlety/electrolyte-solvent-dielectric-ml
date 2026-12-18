"""UER024 identity import: counts, FK closure, A23 isolation, NMA separation."""
from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

from uer.paths import workspace  # noqa: E402


def _man():
    ws = workspace()
    return json.loads((ws / "08_evidence/06_独立审计与历史复验/UER_v1/UER024_IDENTITY_IMPORT.json")
                      .read_text(encoding="utf-8"))


class TestIdentityImport:
    def test_counts(self):
        c = _man()["counts"]
        assert c["molecules"] == 364
        assert c["microstates"] == 401
        assert c["source_map_rows"] == 556
        assert c["source_datasets"]["CORE239"] == 239
        assert c["source_datasets"]["W21-246"] == 246
        assert c["source_datasets"]["A23"] == 23
        assert c["source_datasets"]["STRICT-48"] == 48

    def test_checks(self):
        ch = _man()["checks"]
        assert ch["a23_only_unresolved_count"] == 4
        assert ch["a23_only_isolated_not_merged"] is True
        assert ch["nma_microstates_separate"] is True
        assert ch["all_microstate_molecule_fk_closed"] is True
        assert ch["all_source_map_molecule_fk_closed"] is True

    def test_identity_status_values(self):
        st = _man()["counts"]["identity_status_molecule"]
        assert st["neutral"] if "neutral" in st else True
        assert st["resolved"] == 327
        assert st["resolved_salt"] == 27
        assert st["unresolved_structure"] == 4

    def test_files_exist(self):
        ws = workspace()
        for key in ("molecule_identity", "microstate_identity", "source_map"):
            assert (ws / _man()["files"][key]).exists()
