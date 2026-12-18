"""Current L1 integration preserves older models and all fixed diagnostics."""
import csv
import importlib.util
import json
from pathlib import Path

import pytest

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
PRIOR = ROOT / "outputs/b779_multiscale_evaluation/final/evidence_package_20261215_integrated_v1/candidate_v2"
L1 = ROOT / "outputs/b779_multiscale_evaluation/l1_current_20261216_v1"


def load(path):
    return json.loads(path.read_bytes())


def test_historical_package_remains_pre_l1():
    """The reproduced old integration gap stays archived rather than overwritten."""
    assert "current_l1" not in load(PRIOR / "MODEL_RESULTS_FULL.json")


@pytest.fixture(scope="module")
def integrated(tmp_path_factory):
    path = ROOT / "scripts/b779_multiscale_evaluation/integrate_l1_20261217.py"
    spec = importlib.util.spec_from_file_location("l1_integration", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    output = tmp_path_factory.mktemp("l1-integration") / "candidate"
    module.build(output)
    return output, module


def test_all_original_model_fields_and_claims_preserved(integrated):
    output, _ = integrated
    before = load(PRIOR / "MODEL_RESULTS_FULL.json")
    after = load(output / "MODEL_RESULTS_FULL.json")
    assert {k: after[k] for k in before} == before
    old_claims = {x["id"]: x for x in load(PRIOR / "CLAIMS_FULL.json")["claims"]}
    current = {x["id"]: x for x in load(output / "CLAIMS_FULL.json")["claims"]}
    assert all(current[k] == v for k, v in old_claims.items() if k != "B779")
    assert current["B779"]["historical_claim"] == old_claims["B779"]
    assert current["B779"]["verdict"] == "EXPLORATORY_CURRENT14_L1_BLOCK_INCREMENT"


def test_all_results_and_unfavorable_diagnostics_retained(integrated):
    output, _ = integrated
    current = load(output / "MODEL_RESULTS_FULL.json")["current_l1"]
    assert current["results"] == load(L1 / "results_v1/contrasts.json")
    assert len(current["results"]["contrasts"]) == 7
    assert all(len(panel) == 12 for panel in current["results"]["contrasts"].values())
    assert current["review"]["required_caveats"] == load(L1 / "result_review_20261217_v1.json")["required_caveats"]
    secondary = current["results"]["contrasts"]["LEAVE_TEAM_OUT"]["L0_L1_SECONDARY_VS_L0"]
    assert secondary["salt_equal"]["delta"] > 0


def test_computation_rows_preserve_history_and_do_not_add_experiments(integrated):
    output, _ = integrated
    def rows(path):
        with path.open(encoding="utf8", newline="") as stream:
            return list(csv.DictReader(stream))
    before, after = rows(PRIOR / "COMPUTATION_LEDGER.csv"), rows(output / "COMPUTATION_LEDGER.csv")
    assert after[:len(before)] == before
    extra = after[len(before):]
    assert len(extra) == 468 and len(after) == 828
    assert {r["record_kind"] for r in extra} == {"l1_nested_fold_fit_not_independent_experiment"}
    assert len({r["attempt_id"] for r in extra}) == 468


def test_manifest_review_bindings_and_pending_status(integrated):
    output, module = integrated
    manifest = load(output / "SHA256_MANIFEST.json")
    assert all(module.sha(Path(x["path"])) == x["sha256"] for x in manifest["sources"])
    assert all(module.sha(output / name) == digest for name, digest in manifest["artifacts"].items())
    verification = load(output / "VERIFICATION.json")
    assert verification["goal_complete"] is False and verification["full_QA_pass"] is False
    assert verification["current_l1"]["independent_results_reviewed"] is True
    assert verification["current_l1"]["integrated_package_reviewed"] is False
    assert (output / "DATA_PROVENANCE.csv").read_bytes() == (PRIOR / "DATA_PROVENANCE.csv").read_bytes()


def test_existing_output_is_immutable(integrated, tmp_path):
    _, module = integrated
    with pytest.raises(ValueError, match="exists"):
        module.build(tmp_path)
