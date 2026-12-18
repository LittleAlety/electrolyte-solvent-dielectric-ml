"""Cumulative27-start snapshot preserves prior acceptance and merges salt batches."""
import json
import sys
from pathlib import Path

import pytest

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
sys.path.insert(0, str(ROOT / "scripts/b772_multiconformer_orca"))
import audit_historical_recovery_20261212 as audit


def test_cumulative_snapshot_declares_all_twenty_seven_starts():
    assert sum(row[1] for row in audit.SNAPSHOTS) == 27


@pytest.fixture(scope="module")
def verified(tmp_path_factory):
    output = tmp_path_factory.mktemp("historical-dec12") / "candidate"
    return audit.build(ROOT, output), output


def test_cumulative_denominator_and_cross_batch_salt_merge(verified):
    result, output = verified
    assert result["status"] == "PENDING_INDEPENDENT_REVIEW"
    assert result["denominator"] == len(result["runs"]) == 27
    assert result["raw_files_verified"] == 65
    assert result["statuses"]["AWAITING_TERMINAL_JOB"] == 14
    assert result["unsubmitted_stageB_starts"] == 15
    assert sum(b["local_input_files_verified"] for b in result["snapshot_batches"]) == 54
    jwfp = [r for r in result["feature_rows"] if r["inchikey"].startswith("JWFP")]
    prior = json.loads((ROOT / audit.PREVIOUS_ROUND / "acceptance.json").read_bytes())
    old_jwfp = next(r for r in prior["feature_rows"] if r["inchikey"].startswith("JWFP"))
    assert jwfp == [old_jwfp]
    assert len([v for v in result["new_accepted_values"] if v["inchikey"].startswith("JWFP")]) == 1
    withheld = [r for r in result["runs"] if r["status"] == "WITHHELD_THRESHOLD_SENSITIVE"]
    assert {r["run"] for r in withheld} == {old_jwfp["inchikey"] + "_2", old_jwfp["inchikey"] + "_3"}
    assert all(r["local_all_gates_pass"] and all(r["local_gates"].values())
               and not r["all_gates_pass"] and not r["gates"]["clustering"] for r in withheld)
    assert result["clustering_sensitivity_A"][old_jwfp["inchikey"]]["0.1"] != result["clustering_sensitivity_A"][old_jwfp["inchikey"]]["0.2"]
    assert all(r["A3_dipole_sigma"] == "" and not r["formal_common7arm_eligible"]
               for r in result["feature_rows"] if r["n_unique_minima"] == 1)
    baseline = json.loads((ROOT / audit.PREVIOUS / "acceptance.json").read_bytes())
    assert result["feature_rows"][:4] == baseline["feature_rows"]
    assert result["independent_representatives"][:12] == baseline["independent_representatives"]
    assert (output / "baseline_labels.csv").read_bytes() == (ROOT / audit.PREVIOUS / "labels.csv").read_bytes()
    old_passed = {r["run"] for r in prior["runs"] if r["all_gates_pass"]}
    new_passed = {r["run"] for r in result["runs"] if r["all_gates_pass"]}
    assert old_passed <= new_passed
    assert result["retained_previous_accepted_runs"] == sorted(old_passed)
    assert len(result["retained_previous_accepted_all_runs"]) == prior["candidate_accepted_starts"]
    assert set(result["retained_previous_accepted_all_runs"]) <= set(result["cumulative_accepted_runs"])
    soft = next(r for r in result["runs"] if r["run"].startswith("HZK") and r["run"].endswith("_1"))
    assert soft["status"] == "EXCLUDED" and soft["frequency"]["minimum_vibrational_cm_inverse"] == -17.43


@pytest.mark.parametrize("kind", ["raw", "report", "receipt", "missing_raw", "helper"])
def test_new_integrity_and_helper_drift_fail_before_publication(tmp_path, monkeypatch, kind):
    b = ROOT / audit.BASE
    target = {"raw": b / "historical_expansion_20261212_recovery_0103/chunk2/raw/JWFPQAXAGSAKRF-UHFFFAOYSA-N_2/job.hess",
              "missing_raw": b / "historical_expansion_20261212_recovery_0103/chunk2/raw/JWFPQAXAGSAKRF-UHFFFAOYSA-N_2/job.hess",
              "report": b / "historical_expansion_20261212_recovery_0103/chunk2/report.json",
              "receipt": b / "historical_expansion_20261211_chunk2_submission.json",
              "helper": ROOT / "scripts/b772_multiconformer_orca/audit_historical_recovery.py"}[kind].resolve()
    original = Path.read_bytes

    def changed(path):
        if path.resolve() == target and kind == "missing_raw":
            raise FileNotFoundError(str(path))
        raw = original(path)
        return raw + b"changed" if path.resolve() == target else raw

    monkeypatch.setattr(Path, "read_bytes", changed)
    with pytest.raises(FileNotFoundError if kind == "missing_raw" else ValueError):
        audit.build(ROOT, tmp_path / "bad")
    assert not (tmp_path / "bad").exists()


def test_single_minimum_and_cluster_sensitivity_keep_original_gates(monkeypatch):
    feature = audit.descriptors([{"run": "one", "energy_hartree": -1, "dipole_D": 2,
                                  "isotropic_polarizability_au": 10}])
    assert not feature["formal_common7arm_eligible"] and feature["A3_dipole_sigma"] == ""
    monkeypatch.setattr(audit.science.old, "symmetry_rmsd", lambda *args: .075)
    with pytest.raises(ValueError, match="Threshold-sensitive"):
        audit.distinct([{"run": "a", "energy_hartree": -1}, {"run": "b", "energy_hartree": -1}],
                       None, {"a": [], "b": []})
