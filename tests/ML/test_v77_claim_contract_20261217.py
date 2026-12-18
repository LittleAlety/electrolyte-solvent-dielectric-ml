"""Mutation checks for the scientific restrictions of the current consumer."""
import copy
import importlib.util
import json
from pathlib import Path

import pytest

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
spec = importlib.util.spec_from_file_location("current_claim_contract", ROOT / "scripts/b779_multiscale_evaluation/claim_contract_20261217.py")
contract = importlib.util.module_from_spec(spec)
spec.loader.exec_module(contract)
BASE = ROOT / "outputs/b779_multiscale_evaluation/final/evidence_package_20261217_v1/candidate_v1"


def inputs():
    return [json.loads((BASE / name).read_bytes()) for name in ("CLAIMS_FULL.json", "MODEL_RESULTS_FULL.json")]


def test_actual_structured_claim_restrictions():
    assert contract.validate(*inputs())["historical_observations"] == 87


@pytest.mark.parametrize("kind", ["denominator", "pending", "withheld", "H1_threshold", "H1_verdict",
                                 "singleton", "monomers", "ESP", "spectral", "CORE239", "L1_contrast", "L1_worsening"])
def test_fabricated_or_stale_scientific_claim_rejected(kind):
    claims, models = copy.deepcopy(inputs())
    q = {row["id"]: row for row in claims["claims"]}
    if kind == "denominator":
        q["B772"]["historical_observations"] = 80
    elif kind == "pending":
        q["B772"]["awaiting_terminal_starts"] = 3
    elif kind == "withheld":
        q["B772"]["terminal_statuses"]["WITHHELD_THRESHOLD_SENSITIVE"] = 0
    elif kind == "H1_threshold":
        q["H1"]["A6_minus_A0"]["delta"] = -1.0
    elif kind == "H1_verdict":
        q["H1"]["verdict"] = "CONFIRMED"
    elif kind == "singleton":
        key = next(k for k, count in q["H2"]["sampled_minima_per_salt"].items() if count == 1)
        q["H2"]["S_mu_population_sigma_over_mean"][key] = 0
    elif kind == "monomers":
        q["H3"]["verdict"] = "SUPPORTED"
    elif kind == "ESP":
        q["B774"]["esp_pilot"]["formal_feature_admission"] = True
    elif kind == "spectral":
        q["H4"]["standard_family_supplement"]["descriptive_only"] = False
    elif kind == "CORE239":
        q["H1"]["frozen_CORE239_replacement"]["MU"]["delta"] = -1
    elif kind == "L1_contrast":
        models["current_l1"]["results"]["contrasts"].pop("LEAVE_TEAM_OUT")
    else:
        models["current_l1"]["results"]["contrasts"]["LEAVE_TEAM_OUT"]["L0_L1_SECONDARY_VS_L0"]["salt_equal"]["delta"] = -1
        q["B779"]["current_l1_results"] = copy.deepcopy(models["current_l1"]["results"])
    with pytest.raises(ValueError):
        contract.validate(claims, models)
