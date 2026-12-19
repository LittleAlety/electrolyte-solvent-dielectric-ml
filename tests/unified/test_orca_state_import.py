"""UER027: unified ORCA calculation-state import invariants."""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

from uer.paths import workspace  # noqa: E402


def _facts():
    ws = workspace()
    return json.loads((ws / "08_evidence/06_独立审计与历史复验/UER_v1/UER027_ORCA_STATE_IMPORT.json")
                      .read_text(encoding="utf-8"))


class TestOrcaStateImport:
    def test_counts(self):
        f = _facts()
        assert f["ledger_rows"] == 178
        assert f["imported"] == 178
        assert f["normal_termination_true"] == 174
        assert f["scf_converged_true"] == 176
        assert f["qc_pass"] == 174
        assert f["qc_fail"] == 4

    def test_state_table_fields(self):
        ws = workspace()
        p = ws / _facts()["output_file"]
        rows = list(csv.DictReader(p.open(encoding="utf-8")))
        assert len(rows) == 178
        for col in ("calculation_id", "job_dir", "engine", "method", "nprocs",
                    "core_hours", "normal_termination", "scf_converged",
                    "scientific_qc_status", "output_sha256", "input_sha256",
                    "source_path"):
            assert col in rows[0], col
        assert len({r["calculation_id"] for r in rows}) == 178

    def test_qc_status_consistent(self):
        ws = workspace()
        rows = list(csv.DictReader((ws / _facts()["output_file"]).open(encoding="utf-8")))
        for r in rows:
            if r["scientific_qc_status"] == "qc_pass":
                assert r["normal_termination"] == "true"
                assert r["scf_converged"] == "true"
            assert r["output_sha256"] or r["scientific_qc_status"] == "qc_fail"

    def test_stability_counts(self):
        f = _facts()
        assert f["stability"]["stable"] == 6
        assert f["stability"]["unstable"] == 2
        assert f["stability"]["not_assessed"] == 170
