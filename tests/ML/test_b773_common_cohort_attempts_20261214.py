"""Refreshed reviewed data must preserve labels and frozen evaluation mathematics."""
import json
import sys
from pathlib import Path

import pytest

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
sys.path.insert(0, str(ROOT / "scripts/b773_corrected_transfer"))
import run_common_cohort_20261214_attempts as runner

KLT = "KLTUZFZUYLXTFF-UHFFFAOYSA-N"


@pytest.fixture(scope="module")
def prepared(tmp_path_factory):
    output = tmp_path_factory.mktemp("common-refresh") / "prepared"
    protocol = runner.prepare(ROOT, output)
    return output, protocol, json.loads((output / "prepared.json").read_bytes())


def test_expanded_rows_preserve_all_eighteen_reviewed_metadata(prepared):
    output, protocol, data = prepared
    assert len(data["rows"]) == 19 and len({r["inchikey"] for r in data["rows"]}) == 14
    old = json.loads((ROOT / "outputs/b773_corrected_transfer/common_cohort_20261213_attempts/prepared_v1/prepared.json").read_bytes())
    lookup = {r["measurement_id"]: r for r in data["rows"]}
    for row in old["rows"]:
        current = lookup[row["measurement_id"]]
        assert {k: v for k, v in current.items() if k != "numeric"} == {k: v for k, v in row.items() if k != "numeric"}
        if row["inchikey"].startswith("VCAIYE"):
            changed = {k for k in row["numeric"] if current["numeric"][k] != row["numeric"][k]}
            assert changed and changed <= set(runner.old.ADDED["A3"])
        else:
            assert current == row
        for name, value in row["numeric"].items():
            if name.startswith(("X0_", "historical_", "noise_")):
                assert current["numeric"][name] == value
    assert lookup["huang2011-t1-22"]["inchikey"] == "GRYUVYIMDGRRLN-UHFFFAOYSA-N"
    assert Path(data["unrounded_corrected"][KLT]["log"]).parent.name == KLT + "_3"
    assert data["corrected_features"][KLT]["A2_selected_run"] == KLT + "_3"
    assert data["reviewed_gas_starts"] == 44 and data["reviewed_gas_minima"] == 38
    assert data["reviewed_gas_salts"] == 15
    assert [len(data["columns"][f"A{i}"]) for i in range(7)] == [11, 13, 12, 15, 13, 14, 17]
    assert data["input_measurements"] == len(data["rows"]) + len(data["exclusions"]) == 48
    assert (data["historical_eligible_rows"], data["historical_eligible_salts"]) == (26, 21)
    assert all(not r["inchikey"].startswith(("JWFP", "HQWO")) for r in data["rows"])
    for row in data["rows"]:
        for seed in runner.old.NOISE_SEEDS:
            assert [row["numeric"][f"noise_{seed}_{i}"] for i in range(6)] == runner.old.noise(row["inchikey"], seed)
    key = "OOKUTCYPKPJYFV-UHFFFAOYSA-N"
    assert data["corrected_features"][key]["A2_selected_run"] == key + "_2"
    assert Path(data["unrounded_corrected"][key]["log"]).parent.name == key + "_2"
    assert lookup["huang2011-t1-2"]["inchikey"] == key
    ucc = "UCCKRVYTJPMHRO-UHFFFAOYSA-N"
    vca = "VCAIYEJBOWHUGP-UHFFFAOYSA-N"
    assert data["corrected_features"][ucc]["n_unique_minima"] == 3
    assert data["corrected_features"][ucc]["A2_selected_run"] == ucc + "_2"
    assert Path(data["unrounded_corrected"][ucc]["log"]).parent.name == ucc + "_2"
    assert data["corrected_features"][vca]["n_unique_minima"] == 3
    assert data["corrected_features"][vca]["A2_selected_run"] == vca + "_1"
    assert lookup["huang2011-t1-20"]["inchikey"] == ucc
    assert protocol["status"] == "LOCKED_BEFORE_PREDICTIONS"
    assert not (output / "predictions.json").exists()


def test_frozen_algorithms_and_hyperparameters_are_exact_aliases(prepared):
    _, protocol, _ = prepared
    assert runner.evaluate is runner.reviewed_helpers.evaluate
    assert runner.validated is runner.reviewed_helpers.validated
    assert runner.frozen_correction is runner.reviewed_helpers.frozen_correction
    assert protocol["alpha_grid"] == list(runner.old.ALPHAS)
    assert protocol["noise_seeds"] == list(runner.old.NOISE_SEEDS)


@pytest.mark.parametrize("kind", ["review", "package", "source", "helper"])
def test_bound_review_package_source_or_helper_drift_rejects(tmp_path, monkeypatch, kind):
    target = (ROOT / {
        "review": "outputs/b772_multiconformer_orca/historical_attempt_acceptance_20261214_v1/independent_review.json",
        "package": "outputs/b772_multiconformer_orca/historical_attempt_acceptance_20261214_v1/candidate_v2/labels.csv",
        "source": "data/ionic_database/normalized/measurements.csv",
        "helper": "scripts/b773_corrected_transfer/run_expanded_common_cohort.py",
    }[kind]).resolve()
    original = Path.read_bytes

    def changed(path):
        raw = original(path)
        return raw + b"changed" if path.resolve() == target else raw

    monkeypatch.setattr(Path, "read_bytes", changed)
    with pytest.raises(ValueError, match="Source hash mismatch"):
        runner.prepare(ROOT, tmp_path / "bad")
    assert not (tmp_path / "bad").exists()


@pytest.mark.parametrize("kind", ["protocol", "prepared"])
def test_protocol_and_prepared_hashes_stop_before_fit(prepared, tmp_path, kind):
    source, _, _ = prepared
    for name in ("protocol.json", "prepared.json"):
        (tmp_path / name).write_bytes((source / name).read_bytes())
    pin = runner.digest((tmp_path / "protocol.json").read_bytes())
    path = tmp_path / (kind + ".json")
    path.write_bytes(path.read_bytes() + b"changed")
    with pytest.raises(ValueError, match="hash mismatch"):
        runner.evaluate(ROOT, tmp_path, tmp_path / "bad", pin)
    assert not (tmp_path / "bad").exists()
