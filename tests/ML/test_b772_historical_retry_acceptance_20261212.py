"""Retry attempts are distinct evidence, while scientific starts stay unique."""
import sys
from pathlib import Path

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
sys.path.insert(0, str(ROOT / "scripts/b772_multiconformer_orca"))
import audit_historical_retry_acceptance_20261212 as audit


def test_retry_snapshot_retains_actual_forty_six_attempts(tmp_path):
    result = audit.build(ROOT, tmp_path / "candidate")
    assert result["attempt_denominator"] == 46
    assert result["unique_start_denominator"] == 35
    assert result["observation_denominator"] == 58
