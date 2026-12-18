import importlib.util
from pathlib import Path

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")


def module(name):
    spec = importlib.util.spec_from_file_location(name, ROOT / f"scripts/b779_multiscale_evaluation/{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_current_cohort_cannot_close():
    result = module("verify_closure_v77").evaluate(ROOT)
    assert result["scientific_closure"] is False
    assert result["status"] == "IN_PROGRESS"
    assert result["all_pass"] is False
    assert any(g["id"] == "H1_COMMON_COHORT" and not g["pass"] for g in result["mandatory_gates"])


def test_manifest_tamper_detected(tmp_path):
    mod = module("verify_closure_v77")
    (tmp_path / "evidence.txt").write_text("changed")
    result = mod.verify_evidence(tmp_path, [{"path": "evidence.txt", "sha256": "0" * 64}])
    assert not result[0]["pass"]


def test_summary_checks_are_honestly_labelled():
    text = (ROOT / "scripts/b779_multiscale_evaluation/verify_v77.py").read_text()
    assert '"basis": "summary_backed"' in text
    assert "sys.exit(main())" in text


def test_a5_is_preregistered_geometry():
    text = (ROOT / "scripts/b773_corrected_transfer/prepare_accepted_minima.py").read_text()
    assert "COM_CONTACT_HBOND_GEOMETRY" in text
    assert "BLOCKED_INCOMPLETE_CONFORMER_AND_INTERACTION_COVERAGE" not in text


def test_qa_failure_returns_nonzero_and_manifest_is_recursive(tmp_path, monkeypatch):
    mod = module("verify_v77")
    original = mod.load_csv

    def drift(path):
        rows = original(path)
        if path.name == "chemical_integrity_audit.csv":
            rows[0] = dict(rows[0], intra_fragment_breaks="999")
        return rows

    monkeypatch.setattr(mod, "FINAL", tmp_path)
    monkeypatch.setattr(mod, "load_csv", drift)
    assert mod.main() == 1
    import json
    manifest = json.loads((tmp_path / "SHA256_MANIFEST.json").read_text())
    paths = {r["path"] for r in manifest["files"]}
    assert "docs/plan_b_v7/V77_GOAL_STATUS.json" in paths
    assert "outputs/b772_multiconformer_orca/live_acceptance_20261206/acceptance.json" in paths
    assert "outputs/b773_corrected_transfer/admitted_minima_20261206/admission.json" in paths
    checks = json.loads((tmp_path / "VERIFICATION.json").read_text())["checks"]
    assert all(c["basis"] == "summary_backed" for c in checks if c["check"].startswith(("B776_", "B779_")))


def test_closure_inventory_preserves_nested_readiness_and_native_evidence():
    paths = {p.relative_to(ROOT).as_posix() for p in module("verify_closure_v77").evidence_paths(ROOT)}
    assert "outputs/b773_corrected_transfer/preparation/readiness.json" in paths
    raw = [p for p in paths if p.startswith("outputs/b779_multiscale_evaluation/final/live_check_20261206/raw/")]
    assert len(raw) == 41
    assert "data/ionic_database/normalized/measurements.csv" in paths
    assert "outputs/b740_expansion/dft_expansion/package_opt/manifest.json" in paths
    assert not any(p.endswith("/closure_20261206/readiness.json") for p in paths)
