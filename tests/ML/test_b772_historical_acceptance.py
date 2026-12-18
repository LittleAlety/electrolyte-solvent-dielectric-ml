"""Partial-snapshot acceptance is hash-bound and never invents A3 information."""
import json
import sys
from pathlib import Path

import pytest

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
sys.path.insert(0, str(ROOT / "scripts/b772_multiconformer_orca"))
import audit_historical_recovery as audit


def test_single_minimum_cannot_be_formal_common7arm_eligible():
    row = audit.descriptors([{"run": "one", "energy_hartree": -1, "dipole_D": 2,
                              "isotropic_polarizability_au": 10}])
    assert row["formal_common7arm_eligible"] is False
    assert row["A3_dipole_sigma"] == row["A3_S_mu"] == row["A3_alpha_sigma"] == ""


@pytest.fixture(scope="module")
def verified(tmp_path_factory):
    output = tmp_path_factory.mktemp("historical-acceptance") / "candidate"
    return audit.build(ROOT, output), output


def test_complete_partial_denominator_and_baseline_preservation(verified):
    result, output = verified
    assert result["status"] == "PENDING_INDEPENDENT_REVIEW"
    assert result["denominator"] == len(result["runs"]) == 16
    assert result["raw_files_verified"] == 35
    assert result["statuses"]["AWAITING_TERMINAL_JOB"] == 9
    soft = next(r for r in result["runs"] if r["run"].startswith("HZK") and r["run"].endswith("_1"))
    assert soft["status"] == "EXCLUDED" and not soft["gates"]["frequency"]
    assert soft["frequency"]["minimum_vibrational_cm_inverse"] == -17.43
    previous = json.loads((ROOT / audit.PREVIOUS / "acceptance.json").read_bytes())
    assert result["feature_rows"][:4] == previous["feature_rows"]
    assert result["independent_representatives"][:12] == previous["independent_representatives"]
    assert (output / "baseline_labels.csv").read_bytes() == (ROOT / audit.PREVIOUS / "labels.csv").read_bytes()
    assert result["old_labels_preserved"] == 9 and result["historical_eligible_labels"] == 26
    single = [r for r in result["feature_rows"] if r["n_unique_minima"] == 1]
    assert single and all(r["A3_dipole_sigma"] == "" and not r["formal_common7arm_eligible"] for r in single)
    assert all(result["clustering_sensitivity_A"][k]["0.05"] ==
               result["clustering_sensitivity_A"][k]["0.2"] for k in result["clustering_sensitivity_A"])


@pytest.mark.parametrize("kind", ["raw", "report", "input", "reference", "receipt", "map", "baseline", "label"])
def test_integrity_tampering_rejected_before_output(tmp_path, monkeypatch, kind):
    b = ROOT / audit.BASE
    inputs = b / "historical_expansion_20261210_batch1_inputs"
    target = {
        "raw": ROOT / audit.RECOVERY / "batch1/raw/FRZPYEHDSAQGAS-UHFFFAOYSA-M_1/job.hess",
        "report": ROOT / audit.RECOVERY / "batch1/report.json",
        "input": inputs / "FRZPYEHDSAQGAS-UHFFFAOYSA-M_1/job.inp",
        "reference": inputs / "original_reference/FRZPYEHDSAQGAS-UHFFFAOYSA-M/geom.xyz",
        "receipt": b / "historical_expansion_20261210_batch1_submission.json",
        "map": b / "historical_expansion_20261210_batch1_submission.json",
        "baseline": ROOT / audit.PREVIOUS / "acceptance.json",
        "label": ROOT / "data/ionic_database/normalized/measurements.csv",
    }[kind].resolve()
    original = Path.read_bytes

    def changed(path):
        raw = original(path)
        if path.resolve() != target:
            return raw
        if kind == "map":
            data = json.loads(raw)
            data["array_index"]["1"] = "wrong"
            return json.dumps(data).encode()
        return raw + b"\nchanged"

    monkeypatch.setattr(Path, "read_bytes", changed)
    with pytest.raises(ValueError, match="Source hash mismatch"):
        audit.build(ROOT, tmp_path / "bad")
    assert not (tmp_path / "bad").exists()


def test_soft_mode_raw_overrules_falsified_collector_pass():
    folder = ROOT / audit.RECOVERY / "batch2_chunk1"
    record = json.loads((folder / "report.json").read_bytes())["runs"][0]
    text = (folder / "raw" / record["run"] / "job.out").read_text()
    record["numerical_status"] = record["status"] = "NUMERICAL_MINIMUM_SCREEN_PASS"
    atoms = len(audit.old.geometry.read_xyz((folder / "raw" / record["run"] / "job.xyz").read_text()).symbols)
    with pytest.raises(ValueError, match="Reparsed frequency status differs"):
        audit.verified_frequency(text, atoms, record)


def test_copying_a_start_does_not_increase_unique_minima(monkeypatch):
    values = [{"run": "a", "energy_hartree": -1}, {"run": "copy", "energy_hartree": -1}]
    monkeypatch.setattr(audit.old, "symmetry_rmsd", lambda *args: 0.0)
    selected, _, grouped = audit.distinct(values, None, {"a": [], "copy": []})
    assert len(selected) == 1 and grouped["0.1"] == [["a", "copy"]]


def test_declared_terminal_raw_missing_fails_closed(tmp_path, monkeypatch):
    target = (ROOT / audit.RECOVERY / "batch1/raw/FRZPYEHDSAQGAS-UHFFFAOYSA-M_1/job.hess").resolve()
    original = Path.read_bytes

    def missing(path):
        if path.resolve() == target:
            raise FileNotFoundError(str(path))
        return original(path)

    monkeypatch.setattr(Path, "read_bytes", missing)
    with pytest.raises(FileNotFoundError):
        audit.build(ROOT, tmp_path / "candidate")
    assert not (tmp_path / "candidate").exists()


def test_report_never_declared_missing_terminal_raw_retains_exclusion():
    result, value = audit.terminal_result(
        None, None, None, {"output_sha256": {"job.out": "unused"}}, None)
    assert result["status"] == "EXCLUDED" and value is None
    assert "job.hess" in result["reasons"][0] and "job.xyz" in result["reasons"][0]
