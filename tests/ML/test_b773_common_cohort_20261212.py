"""New admission changes scope, never the frozen common-cohort mathematics."""
import json
import sys
from pathlib import Path

import pytest

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
sys.path.insert(0, str(ROOT / "scripts/b773_corrected_transfer"))
import run_common_cohort_20261212 as runner


@pytest.fixture(scope="module")
def prepared(tmp_path_factory):
    output = tmp_path_factory.mktemp("common-dec12") / "prepared"
    protocol = runner.prepare(ROOT, output)
    return output, protocol, json.loads((output / "prepared.json").read_bytes())


def test_all_new_formal_rows_and_old_eleven_unchanged(prepared):
    output, protocol, data = prepared
    assert len(data["rows"]) == 12 and len({r["inchikey"] for r in data["rows"]}) == 7
    old_data = json.loads((ROOT / "outputs/b773_corrected_transfer/common_cohort_20261211/prepared_v1/prepared.json").read_bytes())
    lookup = {r["measurement_id"]: r for r in data["rows"]}
    assert all(lookup[r["measurement_id"]] == r for r in old_data["rows"])
    assert data["reviewed_gas_salts"] == 10
    assert [len(data["columns"][f"A{i}"]) for i in range(7)] == [11, 13, 12, 15, 13, 14, 17]
    assert data["input_measurements"] == len(data["rows"]) + len(data["exclusions"])
    assert data["historical_eligible_rows"] == 26 and data["historical_eligible_salts"] == 21
    assert all(not r["inchikey"].startswith(("JWFP", "GRYU", "OOK")) for r in data["rows"])
    for row in data["rows"]:
        for seed in runner.old.NOISE_SEEDS:
            assert [row["numeric"][f"noise_{seed}_{i}"] for i in range(6)] == runner.old.noise(row["inchikey"], seed)
    assert protocol["status"] == "LOCKED_BEFORE_PREDICTIONS"
    assert not (output / "predictions.json").exists()


@pytest.mark.parametrize("kind", ["review", "package", "source", "helper"])
def test_source_and_review_drift_reject_before_prepare(tmp_path, monkeypatch, kind):
    target = (ROOT / {"review": "outputs/b772_multiconformer_orca/historical_acceptance_20261212/independent_review.json",
                      "package": "outputs/b772_multiconformer_orca/historical_acceptance_20261212/candidate_v1/labels.csv",
                      "source": "data/ionic_database/normalized/measurements.csv",
                      "helper": "scripts/b773_corrected_transfer/run_expanded_common_cohort.py"}[kind]).resolve()
    original = Path.read_bytes

    def changed(path):
        raw = original(path)
        return raw + b"changed" if path.resolve() == target else raw

    monkeypatch.setattr(Path, "read_bytes", changed)
    with pytest.raises(ValueError, match="Source hash mismatch"):
        runner.prepare(ROOT, tmp_path / "bad")
    assert not (tmp_path / "bad").exists()


@pytest.mark.parametrize("kind", ["protocol", "prepared"])
def test_external_protocol_hash_and_input_hash_stop_before_fit(prepared, tmp_path, kind):
    source, _, _ = prepared
    for name in ("protocol.json", "prepared.json"):
        (tmp_path / name).write_bytes((source / name).read_bytes())
    pin = runner.digest((tmp_path / "protocol.json").read_bytes())
    path = tmp_path / (kind + ".json")
    path.write_bytes(path.read_bytes() + b"changed")
    with pytest.raises(ValueError, match="hash mismatch"):
        runner.evaluate(ROOT, tmp_path, tmp_path / "bad", pin)
    assert not (tmp_path / "bad").exists()
