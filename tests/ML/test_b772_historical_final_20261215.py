"""Final fixed historical batch keeps its full scientific denominator."""

import json
from pathlib import Path

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
BASE = ROOT / "outputs/b772_multiconformer_orca"
OLD = BASE / "historical_attempt_acceptance_20261214_refresh_v1/candidate_v1"
NEW = BASE / "historical_attempt_acceptance_20261215_v1/candidate_v1"


def read(folder):
    return json.loads((folder / "acceptance.json").read_bytes())


def test_all_fixed_starts_have_terminal_observations_without_erasing_history():
    before, after = read(OLD), read(NEW)
    assert after["observations"][:80] == before["observations"]
    assert len(after["observations"]) == 87
    assert after["original_attempt_rows"] == before["original_attempt_rows"]
    assert after["retry_links"] == before["retry_links"]
    assert len(after["attempt_ledger"]) == 53
    assert len(after["runs"]) == 42
    assert len({x["unique_run"] for x in after["attempt_ledger"]}) == 42
    assert sum(x["latest_result"]["scheduler_state"].startswith("CANCELLED")
               for x in after["attempt_ledger"]) == 11
    assert not any(x["status"] == "AWAITING_TERMINAL_JOB" for x in after["runs"])


def test_repeat_success_keeps_reviewed_values_and_native_provenance():
    before, after = read(OLD), read(NEW)
    values = {x["run"]: x for x in after["local_gate_pass_values"]}
    for row in before["local_gate_pass_values"]:
        assert values[row["run"]] == row
    assert set(before["cumulative_accepted_runs"]) <= set(after["cumulative_accepted_runs"])


def test_frequency_failures_do_not_become_identity_failures_or_successes():
    runs = {x["run"]: x for x in read(NEW)["runs"]}
    for suffix, frequency in (("1", "REQUIRES_SOFT_MODE_REVIEW"),
                              ("2", "REJECTED_IMAGINARY_MODE")):
        row = runs["XDJYSDBSJWNTQT-UHFFFAOYSA-N_" + suffix]
        assert row["frequency"]["status"] == frequency
        assert row["reasons"] == ["frequency"]
        assert row["all_gates_pass"] is False


def test_formal_labels_remain_a_superset_of_reviewed_labels_without_duplicates():
    before, after = read(OLD), read(NEW)
    labels = {x["measurement_id"]: x for x in after["formal_labels"]}
    assert len(labels) == len(after["formal_labels"])
    for row in before["formal_labels"]:
        assert labels[row["measurement_id"]] == row
    assert (NEW / "baseline_labels.csv").read_bytes() == (OLD / "baseline_labels.csv").read_bytes()


def test_unaffected_salt_features_remain_byte_for_value_identical():
    before, after = read(OLD), read(NEW)
    affected = set(after["affected_salts"])
    features = {x["inchikey"]: x for x in after["feature_rows"]}
    for row in before["feature_rows"]:
        if row["inchikey"] not in affected:
            assert features[row["inchikey"]] == row


def test_last_three_terminal_failures_are_not_counted_as_admitted_minima():
    after = read(NEW)
    runs = {x["run"]: x for x in after["runs"]}
    expected = {
        "XDJYSDBSJWNTQT-UHFFFAOYSA-N_3",
        "ZPTRYWVRCNOTAS-UHFFFAOYSA-M_2",
        "ZPTRYWVRCNOTAS-UHFFFAOYSA-M_3",
    }
    assert set(after["newly_terminal_runs"]) == expected
    assert not expected.intersection(after["cumulative_accepted_runs"])
    assert all(runs[name]["status"] == "EXCLUDED" for name in expected)
    assert runs["XDJYSDBSJWNTQT-UHFFFAOYSA-N_3"]["frequency"]["minimum_vibrational_cm_inverse"] == -30.14
    assert runs["ZPTRYWVRCNOTAS-UHFFFAOYSA-M_3"]["frequency"]["minimum_vibrational_cm_inverse"] == -27.56
    assert runs["ZPTRYWVRCNOTAS-UHFFFAOYSA-M_2"]["reasons"] == ["MISSING_TERMINAL_RAW:job.hess"]


def test_unchanged_formal_inputs_do_not_require_invented_new_model_results():
    before, after = read(OLD), read(NEW)
    assert (after["candidate_accepted_starts"], after["candidate_unique_minima"],
            after["salt_count"]) == (45, 39, 16)
    assert after["formal_labels"] == before["formal_labels"]
    assert after["feature_rows"] == before["feature_rows"]
    for name in ("labels.csv", "features.csv", "baseline_labels.csv", "gas_admitted_labels.csv"):
        assert (NEW / name).read_bytes() == (OLD / name).read_bytes()
