"""Dated consumer trust anchors must reject substitution and source drift."""
import importlib.util
import json
from pathlib import Path

import pytest

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
SCRIPT = ROOT / "scripts/b779_multiscale_evaluation/read_reviewed_stage_20261217.py"
spec = importlib.util.spec_from_file_location("reviewed_stage_reader", SCRIPT)
reader = importlib.util.module_from_spec(spec)
spec.loader.exec_module(reader)


@pytest.fixture(scope="module")
def current():
    return reader.contract()


def test_actual_reviewed_stage_and_historical_evidence(current):
    assert current["source_pins_rehashed"] == 1996
    assert current["historical"]["damaged_geometry_18_106_retracted"] is True
    assert current["historical"]["historical_cross_team_r"] == .986
    assert current["historical"]["historical_dipole_ratio_median"] == 2.446
    assert current["semantic_check"]["historical_observations"] == 87
    assert current["scientific_closure"] is False and current["full_QA_pass"] is False


@pytest.mark.parametrize("relative", ["../x", "/x", "C:/x", "a\\b", "a//b", "a/./b", "a/../b"])
def test_noncanonical_reference_rejected(relative):
    with pytest.raises(ValueError):
        reader.path(ROOT, relative)


def test_duplicate_json_key_rejected():
    with pytest.raises(ValueError, match="Duplicate"):
        json.loads('{"goal_complete":false,"goal_complete":true}', object_pairs_hook=reader.pairs)


def test_dated_entrypoint_substitution_rejected(monkeypatch):
    original = reader.load
    def altered(path):
        value = original(path)
        if path == ROOT / reader.ENTRY:
            value["candidate"] = "outputs/unreviewed/candidate"
        return value
    monkeypatch.setattr(reader, "load", altered)
    with pytest.raises(ValueError, match="entrypoint"):
        reader.read()


@pytest.mark.parametrize("kind", ["review", "artifact", "generator", "historical", "source"])
def test_exact_binding_drift_rejected_before_claim_consumption(monkeypatch, kind):
    paths = {"review": reader.REVIEW, "artifact": f"{reader.CANDIDATE}/CLAIMS_FULL.json",
             "generator": "scripts/b779_multiscale_evaluation/integrate_l1_20261217.py",
             "historical": next(iter(reader.HISTORY)), "source": "docs/plan_b_v7/PLAN_B_v7.7.md"}
    target = (ROOT / paths[kind]).resolve()
    original = reader.sha
    monkeypatch.setattr(reader, "sha", lambda path: "0"*64 if path.resolve() == target else original(path))
    with pytest.raises(ValueError, match="drift"):
        reader.contract()


@pytest.mark.parametrize("field,value", [("verdict", "SELF_APPROVED"), ("scientific_closure", 0),
                                        ("full_QA_pass", 0), ("canonical_candidate", "candidate_v2")])
def test_review_semantics_reject_substitution(monkeypatch, field, value):
    original = reader.load
    def altered(path):
        result = original(path)
        if path == ROOT / reader.REVIEW:
            result[field] = value
        return result
    monkeypatch.setattr(reader, "load", altered)
    with pytest.raises(ValueError):
        reader.read(revalidate_sources=False)
