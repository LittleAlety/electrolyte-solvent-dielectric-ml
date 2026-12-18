"""Regression checks for hash binding, false success and conformer independence."""
import hashlib
import json
import sys
from pathlib import Path

import pytest

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
sys.path.insert(0, str(ROOT / "scripts/b772_multiconformer_orca"))
import audit_torsion_recovery as audit

INPUTS = ROOT / "outputs/b772_multiconformer_orca/torsion_diversity_20261207_retry1_inputs"
RECOVERY = ROOT / "outputs/b772_multiconformer_orca/torsion_diversity_20261208_recovery_1105"
BASE = ROOT / "outputs/b773_corrected_transfer/admitted_minima_20261207_four_salts"


@pytest.fixture(scope="module")
def verified(tmp_path_factory):
    output = tmp_path_factory.mktemp("torsion-audit") / "candidate"
    return audit.build(ROOT, INPUTS, RECOVERY, BASE, output), output


def test_actual_batch_admits_six_distinct_candidates_and_keeps_both_failures(verified):
    result, output = verified
    assert result["statuses"] == {"LOCAL_GATES_PASS": 6, "EXCLUDED": 2}
    assert result["denominator"] == 8 and result["raw_files_verified"] == 39
    assert result["candidate_accepted_starts"] == 13
    assert result["candidate_unique_minima"] == 10 and result["salt_count"] == 4
    assert result["status"] == "PENDING_INDEPENDENT_REVIEW"
    for row in result["runs"]:
        if row["all_gates_pass"]:
            assert all(row["gates"].values()) and not row["proton_ownership_candidates"]
        elif row["run"].endswith("torsion_1"):
            assert row["frequency"]["minimum_vibrational_cm_inverse"] == -50.61
            assert "frequency" in row["reasons"]
        else:
            assert "OPTIMIZATION_MAX_CYCLES_NO_FREQUENCY" in row["reasons"]
            assert row["properties"]["terminated_normally"] is True
            assert row["gates"]["electronic_protocol"] is False
    assert (output / "labels.csv").read_bytes() == (BASE / "labels.csv").read_bytes()
    assert len(result["symmetry_aware_comparisons"]) == 9
    assert all(r["heavy_atom_rmsd_A"] > .2 for r in result["symmetry_aware_comparisons"])


def test_a3_uses_three_distinct_minima_for_three_salts_and_stays_blank_for_etSO4(verified):
    result, _ = verified
    for row in result["feature_rows"]:
        if row["inchikey"].startswith("VRFO"):
            assert row["n_unique_minima"] == 1 and row["A3_dipole_sigma"] == ""
        else:
            assert row["n_unique_minima"] == row["n_corrected_conformers"] == 3
            assert isinstance(row["A3_dipole_sigma"], float)
    assert all(hashlib.sha256(Path(p).read_bytes()).hexdigest() == sha
               for p, sha in result["source_hashes"].items())


def replace_read(monkeypatch, target, transform):
    original = Path.read_bytes

    def replacement(path):
        raw = original(path)
        return transform(raw) if path.resolve() == target.resolve() else raw

    monkeypatch.setattr(Path, "read_bytes", replacement)


def test_raw_byte_tampering_fails_closed(tmp_path, monkeypatch):
    target = RECOVERY / "raw/IXQYBUDWDLYNMA-UHFFFAOYSA-N_torsion_1/job.hess"
    replace_read(monkeypatch, target, lambda raw: raw + b"\nchanged")
    with pytest.raises(ValueError, match="Source hash mismatch"):
        audit.build(ROOT, INPUTS, RECOVERY, BASE, tmp_path / "bad")
    assert not (tmp_path / "bad").exists()


def test_reviewed_label_value_tampering_fails_closed(tmp_path, monkeypatch):
    def alter(raw):
        changed = raw.replace(b",35.0,298.15,", b",36.0,298.15,", 1)
        assert changed != raw
        return changed

    replace_read(monkeypatch, BASE / "labels.csv", alter)
    with pytest.raises(ValueError, match="Source hash mismatch"):
        audit.build(ROOT, INPUTS, RECOVERY, BASE, tmp_path / "bad")
    assert not (tmp_path / "bad").exists()


def test_falsified_frequency_pass_does_not_override_raw_log(tmp_path, monkeypatch):
    def alter(raw):
        data = json.loads(raw)
        data["runs"][-2]["numerical_status"] = "NUMERICAL_MINIMUM_SCREEN_PASS"
        return json.dumps(data).encode()

    replace_read(monkeypatch, RECOVERY / "report.json", alter)
    with pytest.raises(ValueError, match="Frequency status differs"):
        audit.build(ROOT, INPUTS, RECOVERY, BASE, tmp_path / "bad")


def test_missing_run_rejects_even_with_plausible_summary(tmp_path, monkeypatch):
    def alter(raw):
        data = json.loads(raw)
        data["runs"].pop()
        return json.dumps(data).encode()

    replace_read(monkeypatch, RECOVERY / "report.json", alter)
    with pytest.raises(ValueError, match="Recovery rows differ"):
        audit.build(ROOT, INPUTS, RECOVERY, BASE, tmp_path / "bad")


def test_stationary_energy_excludes_later_frequency_energies_and_uses_corrected_value():
    text = """FINAL ENERGY EVALUATION AT THE STATIONARY POINT
SCF CONVERGED AFTER 3 CYCLES
Total Energy : -9.0 Eh
FINAL SINGLE POINT ENERGY -10.1
ORCA NUMERICAL FREQUENCIES
FINAL SINGLE POINT ENERGY -10.0
"""
    assert audit.stationary_section(text)[1] == -10.1
    with pytest.raises(ValueError, match="Ambiguous"):
        audit.stationary_section(text.replace("ORCA NUMERICAL FREQUENCIES", ""))


def test_clustering_does_not_count_a_transitive_bridge_as_one_minimum():
    distances = {frozenset(("a", "b")): .06, frozenset(("b", "c")): .06,
                 frozenset(("a", "c")): .12}
    assert audit.clusters(["a", "b", "c"], distances, .1) == [["a", "b"], ["c"]]
