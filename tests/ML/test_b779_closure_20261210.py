"""Fail-closed evidence and raw-arithmetic checks for the versioned closure ledger."""
import hashlib
import importlib.util
from pathlib import Path

import pytest

SCRIPT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML") / "scripts/b779_multiscale_evaluation/build_closure_20261210.py"
SPEC = importlib.util.spec_from_file_location("closure_20261210", SCRIPT)
module = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(module)


def test_source_hash_drift_rejected_and_raw_bytes_preserved(tmp_path):
    source = tmp_path / "a.txt"
    source.write_bytes(b"line\r\n")
    ledger = module.Evidence(tmp_path)
    normalized_hash = hashlib.sha256(b"line\n").hexdigest()
    ledger.read("a.txt", normalized_hash, normalized=True)
    assert ledger.files["a.txt"] == hashlib.sha256(b"line\r\n").hexdigest()
    source.write_bytes(b"changed\r\n")
    with pytest.raises(ValueError, match="Source hash drift"):
        ledger.read("a.txt", normalized_hash, normalized=True)


def test_predictions_use_every_measurement_in_original_order():
    order = [{"value": "10"}, {"value": "2"}, {"value": "7"}]
    assert module.recompute_mae(order, {"A0": [8, 3, 10]}) == {"A0": 2.0}


@pytest.mark.parametrize("values", [[1], [1, None], [1, float("nan")]])
def test_incomplete_or_nonfinite_predictions_rejected(values):
    with pytest.raises(ValueError, match="Prediction length|Missing prediction"):
        module.recompute_mae([{"value": "2"}, {"value": "4"}], {"A0": values})


def test_historical_package_cannot_be_overwritten(tmp_path):
    marker = tmp_path / "snapshot.json"
    marker.write_bytes(b"keep")
    with pytest.raises(ValueError, match="Output already exists"):
        module.build(tmp_path, tmp_path)
    assert marker.read_bytes() == b"keep"
