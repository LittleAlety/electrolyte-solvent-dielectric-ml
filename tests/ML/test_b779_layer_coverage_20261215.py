"""Current coverage must not confuse ablation arms, layers or missing MD."""

import importlib.util
import json
from pathlib import Path

import pytest

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
BASE = ROOT / "outputs/b779_multiscale_evaluation/layer_coverage_20261215_v1/candidate_v2"


def report():
    return json.loads((BASE / "LAYER_COVERAGE.json").read_bytes())


def test_structural_and_electronic_layers_use_current_exact_identity_cohort():
    data = report()
    assert (data["formal_salts"], data["formal_rows"], data["gas_salts"]) == (14, 19, 16)
    for key in ("L0", "L1", "L2"):
        assert data["layers"][key]["formal_salts_with_data"] == 14
    assert data["layers"]["L3"]["conformer_statistics_salts"] == 14
    assert data["layers"]["L3"]["matched_monomer_terms_salts"] == 0


def test_l4_overlap_uses_verified_graph_identities_not_name_prefixes():
    data = report()["layers"]["L4"]
    assert data["identity_temperature_overlap_salts"] == [
        "IXQYBUDWDLYNMA-UHFFFAOYSA-N", "LSBXQLQATZTAPE-UHFFFAOYSA-N",
    ]
    assert len(data["overlap_formal_measurement_ids"]) == 6
    assert data["feature_source_dois"] == ["10.1002/cphc.200900642"]
    assert all(x["outer_train_salts"] == 1 and x["frozen_minimum_train_salts"] == 2
               for x in data["prospective_leave_salt_out"])
    assert data["predictive_fit_performed"] is False
    assert data["full_water_pressure_sample_condition_match_proven"] is False


def test_zero_registered_l5_prevents_six_layer_ablation_without_universal_claims():
    data = report()
    certificate = json.loads((BASE / "SIX_LAYER_CERTIFICATE.json").read_bytes())
    assert data["layers"]["L5"]["qualified_records_in_registered_corpus"] == 0
    assert data["full_six_layer_joint_salts"] == []
    assert certificate["status"] == "NOT_TESTABLE_NO_QUALIFIED_MATCHED_L5_RECORDS"
    assert certificate["scope"] == "Current registered repository corpus only"
    assert certificate["current_live_software_installation_audited"] is False
    assert certificate["does_not_waive_remaining_review"] is True


def test_a0_a6_are_not_the_six_physical_layers_and_old_l1_model_is_separate():
    data = report()
    assert data["A0_A6_equal_L0_L5"] is False
    assert data["legacy_L0_L1"]["n_salts"] == 21
    assert data["legacy_L0_L1"]["current_fourteen_salt_refit"] is False
    assert data["arms"]["A1"]["role"] == "HISTORICAL_ELECTRONICS_CONTROL"
    assert data["arms"]["A6"]["does_not_include"] == ["L1_role_increment", "L4", "L5", "matched_monomer_terms"]


def test_unregistered_md_results_cannot_be_silently_ignored(tmp_path):
    path = ROOT / "scripts/b779_multiscale_evaluation/map_layer_coverage_20261215.py"
    spec = importlib.util.spec_from_file_location("layer_coverage_1215", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    original = ROOT / "outputs/b778_md_preflight"
    for name in ("md_status.json", "md_capability_audit.json"):
        (tmp_path / name).write_bytes((original / name).read_bytes())
    (tmp_path / "new_md_results.json").write_text('{"status":"PASS"}', encoding="utf8")
    with pytest.raises(ValueError, match="Unregistered"):
        module.registered_l5_inventory(tmp_path)


def test_frozen_protocol_drift_stops_before_layer_map_output(tmp_path, monkeypatch):
    path = ROOT / "scripts/b779_multiscale_evaluation/map_layer_coverage_20261215.py"
    spec = importlib.util.spec_from_file_location("layer_protocol_guard", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    target = (ROOT / "outputs/b773_corrected_transfer/common_cohort_20261214_attempts/prepared_v1/protocol.json").resolve()
    original = Path.read_bytes

    def changed(path):
        raw = original(path)
        return raw + b"drift" if path.resolve() == target else raw

    monkeypatch.setattr(Path, "read_bytes", changed)
    with pytest.raises(ValueError, match="Protocol hash"):
        module.build(ROOT, tmp_path / "bad")
    assert not (tmp_path / "bad").exists()
