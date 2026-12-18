"""Fresh original-attempt snapshots preserve cancellations and refresh representatives."""
import json
import sys
from pathlib import Path

import pytest

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
sys.path.insert(0, str(ROOT / "scripts/b772_multiconformer_orca"))
import audit_historical_recovery_20261212_refresh as audit


def test_compressed_cancelled_keeps_every_original_attempt():
    text = "".join(f"5062035_{i}|COMPLETED|0:0\n" for i in range(1, 7))
    text += "5062035_[7-12%2]|CANCELLED by 59540|0:0\n"
    result = audit.array_states(text, "5062035", 12)
    assert len(result) == 12
    assert all(result[str(i)] == ["CANCELLED by 59540", "0:0"] for i in range(7, 13))


@pytest.fixture(scope="module")
def verified(tmp_path_factory):
    output = tmp_path_factory.mktemp("historical-refresh") / "candidate"
    return audit.build(ROOT, output), output


def test_original_attempt_denominator_and_operational_cancellations(verified):
    result, _ = verified
    assert result["status"] == "PENDING_INDEPENDENT_REVIEW"
    assert result["denominator"] == len({r["run"] for r in result["runs"]}) == 27
    assert result["raw_files_verified"] == 99
    assert result["statuses"]["CANCELLED_OPERATIONAL"] == 11
    assert result["statuses"]["AWAITING_TERMINAL_JOB"] == 1
    assert sum(r["scheduler_state"] == "COMPLETED" for r in result["runs"]) == 15
    assert sum(b["local_input_files_verified"] for b in result["snapshot_batches"]) == 54
    assert result["retry_attempts_are_not_new_unique_starts"]
    cancelled = [r for r in result["runs"] if r["status"] == "CANCELLED_OPERATIONAL"]
    assert all(not r["all_gates_pass"] and r["scientific_admission"] == "NOT_EVALUATED"
               and r["operational_disposition"] == "CANCELLED_NOT_A_CHEMICAL_OUTCOME" for r in cancelled)
    assert all(set(r["raw_hashes"]) <= {"geom.xyz", "job.inp", "job.out", "job.xyz"} for r in cancelled)


def test_all_prior_twenty_five_starts_and_twelve_labels_preserved(verified):
    result, _ = verified
    previous = json.loads((ROOT / audit.PREVIOUS_ROUND / "acceptance.json").read_bytes())
    assert len(previous["cumulative_accepted_runs"]) == 25
    assert set(previous["cumulative_accepted_runs"]) <= set(result["cumulative_accepted_runs"])
    assert result["retained_previous_accepted_all_runs"] == previous["cumulative_accepted_runs"]
    lookup = {r["measurement_id"]: r for r in result["formal_labels"]}
    assert all(lookup[row["measurement_id"]] == row for row in previous["formal_labels"])
    baseline = json.loads((ROOT / audit.PREVIOUS / "acceptance.json").read_bytes())
    assert result["feature_rows"][:4] == baseline["feature_rows"]
    assert result["independent_representatives"][:12] == baseline["independent_representatives"]


def test_sensitive_jwfp_withheld_and_single_minimum_a3_stays_missing(verified):
    result, _ = verified
    previous = json.loads((ROOT / audit.PREVIOUS_ROUND / "acceptance.json").read_bytes())
    key = "JWFPQAXAGSAKRF-UHFFFAOYSA-N"
    feature = next(r for r in result["feature_rows"] if r["inchikey"] == key)
    assert feature == next(r for r in previous["feature_rows"] if r["inchikey"] == key)
    assert result["representative_sources"][key] == previous["representative_sources"][key]
    rows = [r for r in result["runs"] if r["status"] == "WITHHELD_THRESHOLD_SENSITIVE"]
    assert {r["run"] for r in rows} == {key + "_2", key + "_3"}
    assert all(r["local_all_gates_pass"] and not r["all_gates_pass"] and not r["gates"]["clustering"] for r in rows)
    assert result["clustering_sensitivity_A"][key]["0.1"] != result["clustering_sensitivity_A"][key]["0.2"]
    for row in result["feature_rows"]:
        if row["n_unique_minima"] == 1:
            assert row["A3_dipole_sigma"] == row["A3_S_mu"] == row["A3_alpha_sigma"] == ""
            assert not row["formal_common7arm_eligible"]
    assert all(r["inchikey"] != key for r in result["formal_labels"])


def test_lower_energy_near_duplicate_replaces_klt_representative(verified):
    result, _ = verified
    key = "KLTUZFZUYLXTFF-UHFFFAOYSA-N"
    group = [v for v in result["new_accepted_values"] if v["inchikey"] == key]
    selected = [v for v in result["independent_representatives"] if v["inchikey"] == key]
    assert len(group) == 3 and len(selected) == 2
    assert {v["run"] for v in selected} == {key + "_1", key + "_3"}
    assert next(v for v in group if v["run"].endswith("_3"))["energy_hartree"] < next(v for v in group if v["run"].endswith("_2"))["energy_hartree"]
    feature = next(r for r in result["feature_rows"] if r["inchikey"] == key)
    assert feature["A2_selected_run"] == key + "_3"
    assert result["representative_sources"][key]["log"].endswith(key + "_3/job.out") or result["representative_sources"][key]["log"].endswith(key + "_3\\job.out")
    assert all(feature[k] == v for k, v in audit.descriptors(selected).items())
    lowest = min(selected, key=lambda v: (v["energy_hartree"], v["run"]))
    assert all(feature[k] == v for k, v in lowest["tensor"].items())
    a5 = next(r for r in result["a5_geometry"]["new_rows"] if r["inchikey"] == key)
    assert a5["selected_run"] == key + "_3"
    previous = json.loads((ROOT / audit.PREVIOUS_ROUND / "acceptance.json").read_bytes())
    old_feature = next(r for r in previous["feature_rows"] if r["inchikey"] == key)
    assert old_feature["A2_selected_run"] == key + "_2" and feature != old_feature
    assert all(groups == [[key + "_1"], [key + "_2", key + "_3"]]
               for groups in result["clustering_sensitivity_A"][key].values())


def test_gry_second_distinct_minimum_unblocks_formal_label(verified):
    result, _ = verified
    key = "GRYUVYIMDGRRLN-UHFFFAOYSA-N"
    feature = next(r for r in result["feature_rows"] if r["inchikey"] == key)
    assert feature["n_unique_minima"] == 2 and feature["formal_common7arm_eligible"]
    assert any(row["inchikey"] == key for row in result["formal_labels"])
    assert result["candidate_accepted_starts"] == 27
    assert result["candidate_unique_minima"] == 23 and result["salt_count"] == 10
    assert len(result["formal_labels"]) == 13 and len({r["inchikey"] for r in result["formal_labels"]}) == 8


@pytest.mark.parametrize("kind", ["raw", "native", "missing_raw", "report", "receipt", "parser", "helper", "prior"])
def test_integrity_drift_fails_before_output(tmp_path, monkeypatch, kind):
    base = ROOT / audit.BASE
    recovery = base / "historical_cancellation_recovery_20261212/snapshot_after_retry_v1/chunk2"
    target = {"raw": recovery / "raw/KLTUZFZUYLXTFF-UHFFFAOYSA-N_3/job.hess",
              "native": recovery / "raw/KLTUZFZUYLXTFF-UHFFFAOYSA-N_3/job.xyz",
              "missing_raw": recovery / "raw/KLTUZFZUYLXTFF-UHFFFAOYSA-N_3/job.hess",
              "report": recovery / "report.json",
              "receipt": base / "historical_expansion_20261211_chunk2_submission.json",
              "parser": ROOT / "scripts/b772_multiconformer_orca/slurm_array_states_20261212.py",
              "helper": ROOT / "scripts/b772_multiconformer_orca/audit_historical_recovery.py",
              "prior": ROOT / audit.PREVIOUS_ROUND / "acceptance.json"}[kind].resolve()
    original = Path.read_bytes

    def changed(path):
        if path.resolve() == target and kind == "missing_raw":
            raise FileNotFoundError(str(path))
        raw = original(path)
        return raw + b"tamper" if path.resolve() == target else raw

    monkeypatch.setattr(Path, "read_bytes", changed)
    output = tmp_path / "bad"
    with pytest.raises(FileNotFoundError if kind == "missing_raw" else ValueError):
        audit.build(ROOT, output)
    assert not output.exists()


def test_losing_prior_accepted_start_fails_closed(tmp_path, monkeypatch):
    original = audit.terminal_result

    def excluded(folder, *args):
        if folder.name == "FRZPYEHDSAQGAS-UHFFFAOYSA-M_1":
            return {"status": "EXCLUDED", "all_gates_pass": False, "reasons": ["TEST"]}, None
        return original(folder, *args)

    monkeypatch.setattr(audit, "terminal_result", excluded)
    output = tmp_path / "bad"
    with pytest.raises(ValueError, match="Previously accepted start lost"):
        audit.build(ROOT, output)
    assert not output.exists()
