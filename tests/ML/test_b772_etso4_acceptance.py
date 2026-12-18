"""Check EtSO4 admission, excluded saddle retention and coupled feature updates."""
import hashlib
import json
import sys
from pathlib import Path

import pytest

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
sys.path.insert(0, str(ROOT / "scripts/b772_multiconformer_orca"))
import audit_etso4_recovery as audit


@pytest.fixture(scope="module")
def verified(tmp_path_factory):
    output = tmp_path_factory.mktemp("etso4-acceptance") / "candidate"
    return audit.build(ROOT, output), output


def test_full_three_run_denominator_and_distinct_minima(verified):
    data, _ = verified
    assert data["statuses"] == {"EXCLUDED": 1, "LOCAL_GATES_PASS": 2}
    assert data["denominator"] == 3 and data["raw_files_verified"] == 15
    assert (data["candidate_accepted_starts"], data["candidate_unique_minima"], data["salt_count"]) == (15, 12, 4)
    assert data["status"] == "PENDING_INDEPENDENT_REVIEW"
    rejected = data["runs"][0]
    assert rejected["reasons"] == ["frequency"]
    assert rejected["frequency"]["minimum_vibrational_cm_inverse"] == -49.23
    assert rejected["run"] not in {r["run"] for r in data["independent_representatives"]}
    assert all(r["n_unique_minima"] == 3 for r in data["feature_rows"])
    assert all(isinstance(r["A3_dipole_sigma"], float) for r in data["feature_rows"])
    for groups in data["clustering_sensitivity_A"].values():
        assert groups["0.05"] == groups["0.1"] == groups["0.2"]


def test_lower_energy_representative_updates_a2_a4_a5_together(verified):
    data, output = verified
    row = next(r for r in data["feature_rows"] if r["inchikey"] == audit.KEY)
    assert row["A2_selected_run"] == "EMIM_EtSO4_torsion2_continue"
    assert row["A2_dipole_D"] == 12.086 and row["A2_alpha_au"] == 138.70
    assert row["A3_dipole_sigma"] == .179 and row["A4_trace_check"] is True
    from audit_live_recovery import Chem, read_xyz
    from prepare_a5_geometry import describe
    original = json.loads((ROOT / audit.INPUTS / "manifest.json").read_bytes())["jobs"][0]["original_chemistry_reference"]
    mol = Chem.AddHs(Chem.MolFromSmiles(original["smiles"]))
    path = Path(data["representative_sources"][audit.KEY]["native_xyz"])
    a5 = describe(mol, read_xyz(path.read_text()).points,
                  ROOT / "outputs/b773_corrected_transfer/a5_definition_20261207")
    for k in ("A5_COM_A", "A5_nearest_contact_A", "A5_hbond_proxy_count"):
        assert row[k] == a5[k]
    assert (output / "labels.csv").read_bytes() == (ROOT / audit.PREVIOUS / "labels.csv").read_bytes()
    assert all(hashlib.sha256(Path(p).read_bytes()).hexdigest() == sha
               for p, sha in data["source_hashes"].items())


def replace_read(monkeypatch, target, change):
    read = Path.read_bytes

    def changed(path):
        raw = read(path)
        return change(raw) if path.resolve() == target.resolve() else raw

    monkeypatch.setattr(Path, "read_bytes", changed)


def test_raw_hessian_tamper_fails_before_any_output(tmp_path, monkeypatch):
    target = ROOT / audit.RECOVERY / "raw/EMIM_EtSO4_torsion1_mode6_2/job.hess"
    replace_read(monkeypatch, target, lambda raw: raw + b"changed")
    with pytest.raises(ValueError, match="Source hash mismatch"):
        audit.build(ROOT, tmp_path / "bad")
    assert not (tmp_path / "bad").exists()


def test_forged_recovery_pass_cannot_admit_negative_mode(tmp_path, monkeypatch):
    def change(raw):
        data = json.loads(raw)
        data["runs"][0]["numerical_status"] = "NUMERICAL_MINIMUM_SCREEN_PASS"
        data["runs"][0]["status"] = "NUMERICAL_MINIMUM_SCREEN_PASS"
        return json.dumps(data).encode()

    replace_read(monkeypatch, ROOT / audit.RECOVERY / "report.json", change)
    with pytest.raises(ValueError, match="Reparsed frequency status differs"):
        audit.build(ROOT, tmp_path / "bad")


def test_reviewed_labels_cannot_change_during_extension(tmp_path, monkeypatch):
    replace_read(monkeypatch, ROOT / audit.PREVIOUS / "labels.csv", lambda raw: raw.replace(b"35.0", b"36.0", 1))
    with pytest.raises(ValueError, match="Source hash mismatch"):
        audit.build(ROOT, tmp_path / "bad")


def test_original_chemistry_reference_is_not_displaced_input(verified):
    data, _ = verified
    manifest = json.loads((ROOT / audit.INPUTS / "manifest.json").read_bytes())
    for job in manifest["jobs"]:
        ref = job["original_chemistry_reference"]
        assert job["geometry_sha256"] != ref["geometry_sha256"]
    for row in data["runs"]:
        assert row["gates"]["original_proton_ownership"] is True
        assert not row["proton_ownership_candidates"]
