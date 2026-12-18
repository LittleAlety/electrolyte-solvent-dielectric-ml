"""Evidence integration regressions for the second December 14 snapshot."""
import json
from pathlib import Path

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
BASE = ROOT / "outputs/b772_multiconformer_orca"
OLD = BASE / "historical_attempt_acceptance_20261214_v1/candidate_v2"
NEW = BASE / "historical_attempt_acceptance_20261214_refresh_v1/candidate_v1"


def read(folder):
    return json.loads((folder / "acceptance.json").read_bytes())


def test_observation_history_and_cancellations_remain_complete():
    before, after = read(OLD), read(NEW)
    assert after["observations"][:73] == before["observations"]
    assert len(after["observations"]) == 80
    assert after["original_attempt_rows"] == before["original_attempt_rows"]
    assert after["retry_links"] == before["retry_links"]
    assert len(after["attempt_ledger"]) == 53
    assert len({x["unique_run"] for x in after["attempt_ledger"]}) == 42
    cancelled = [x for x in after["attempt_ledger"]
                 if x["latest_result"]["scheduler_state"].startswith("CANCELLED")]
    assert len(cancelled) == 11


def test_existing_values_and_sources_are_not_replaced_by_repeat_observation():
    before, after = read(OLD), read(NEW)
    values = {x["run"]: x for x in after["local_gate_pass_values"]}
    for row in before["local_gate_pass_values"]:
        assert values[row["run"]] == row
    assert set(before["cumulative_accepted_runs"]) <= set(after["cumulative_accepted_runs"])
    assert set(after["cumulative_accepted_runs"]) - set(before["cumulative_accepted_runs"]) == {
        "ZPTRYWVRCNOTAS-UHFFFAOYSA-M_1"
    }


def test_new_frequency_failures_are_preserved_without_chemical_relabelling():
    runs = {x["run"]: x for x in read(NEW)["runs"]}
    for suffix, frequency in (("1", "REQUIRES_SOFT_MODE_REVIEW"),
                              ("2", "REJECTED_IMAGINARY_MODE")):
        row = runs["XDJYSDBSJWNTQT-UHFFFAOYSA-N_" + suffix]
        assert row["frequency"]["status"] == frequency
        assert row["reasons"] == ["frequency"]
        assert row["all_gates_pass"] is False


def test_formal_cohort_and_all_previous_descriptors_are_unchanged():
    before, after = read(OLD), read(NEW)
    assert after["formal_labels"] == before["formal_labels"]
    assert (NEW / "labels.csv").read_bytes() == (OLD / "labels.csv").read_bytes()
    features = {x["inchikey"]: x for x in after["feature_rows"]}
    for row in before["feature_rows"]:
        assert features[row["inchikey"]] == row
    assert features["ZPTRYWVRCNOTAS-UHFFFAOYSA-M"]["n_unique_minima"] == 1
    assert not any(x["inchikey"] == "ZPTRYWVRCNOTAS-UHFFFAOYSA-M"
                   for x in after["formal_labels"])
