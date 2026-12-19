"""UER049: HPC job dedupe, restart lineage and ledger field completeness."""
from __future__ import annotations

import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

from uer.hpc import HpcJob, HpcLedger, input_sha256, REQUIRED_FIELDS  # noqa: E402


def _job(**kw):
    base = dict(calculation_id="CALC-1", input_sha256="a" * 64,
                software_version="ORCA 6.1.1", method_id="r2SCAN-3c",
                geometry_id="G1", job_id="J1",
                requested_resources={"nprocs": 4}, actual_core_hours=0.01,
                exit_status="ok", scientific_qc_status="qc_pass",
                output_sha256="b" * 64, restart_parent="")
    base.update(kw)
    return HpcJob(**base)


class TestHpcLedger:
    def test_required_fields_present(self):
        assert set(REQUIRED_FIELDS) == {
            "calculation_id", "input_sha256", "software_version", "method_id",
            "geometry_id", "job_id", "requested_resources", "actual_core_hours",
            "exit_status", "scientific_qc_status", "output_sha256", "restart_parent"}

    def test_dedupe_blocks_identical_resubmission(self):
        led = HpcLedger()
        j = _job()
        led.record(j)
        assert led.already_submitted(j.input_sha256) is True
        assert led.can_submit(j.input_sha256) is False
        assert led.can_submit(j.input_sha256, allow_restart=True,
                              restart_parent="J1") is True

    def test_new_input_can_submit(self):
        led = HpcLedger()
        led.record(_job())
        assert led.can_submit(input_sha256("different input")) is True

    def test_restart_chain(self):
        led = HpcLedger()
        led.record(_job(job_id="J1", input_sha256="a" * 64))
        led.record(_job(job_id="J2", input_sha256="c" * 64, restart_parent="J1"))
        led.record(_job(job_id="J3", input_sha256="d" * 64, restart_parent="J2"))
        chain = led.resume_chain("J3")
        assert [c["job_id"] for c in chain] == ["J1", "J2", "J3"]

    def test_missing_field_rejected(self):
        led = HpcLedger()
        with pytest.raises(ValueError):
            led.record({"calculation_id": "X"})

    def test_save_roundtrip(self, tmp_path):
        led = HpcLedger()
        led.record(_job())
        p = tmp_path / "ledger.json"
        led.save(p)
        import json
        rows = json.loads(p.read_text(encoding="utf-8"))
        assert rows[0]["job_id"] == "J1"
        assert set(rows[0]) == set(REQUIRED_FIELDS)
