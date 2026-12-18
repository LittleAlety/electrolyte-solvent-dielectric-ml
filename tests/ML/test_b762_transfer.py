"""B762 checks for source isolation, same-row comparisons and conservative claims."""

import csv
import importlib.util
from pathlib import Path

import pytest

SCRIPT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML") / "scripts/b762_ionic_transfer/evaluate.py"
spec = importlib.util.spec_from_file_location("b762_evaluation", SCRIPT)
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)


def measurement(i, doi, event, salt, *, cat="imidazolium", an="triflate", value=10.0):
    return {
        "measurement_id": f"id-{i}",
        "doi": doi,
        "experiment_id": event,
        "team_id": "team-" + doi,
        "salt_id": salt,
        "cation_family": cat,
        "anion_family": an,
        "system_type": "pure_ionic_liquid",
        "endpoint_id": "EPS_RELAX_0",
        "temperature_K": "298.15",
        "value": str(value),
    }


def feature(salt, value):
    return {"salt_id": salt, "m0_mass": str(value), "m1_cat_mass": str(value)}


def cohort():
    rows = [
        measurement(1, "d1", "linked", "a", value=2),
        measurement(2, "d2", "linked", "a", value=2.2),
        measurement(3, "d2", "e2", "b", cat="pyridinium", an="chloride", value=4),
        measurement(4, "d3", "e3", "a", value=2),
        measurement(5, "d3", "e4", "c", cat="pyridinium", an="chloride", value=8),
        measurement(6, "d4", "e5", "d", cat="pyridinium", an="chloride", value=16),
        measurement(7, "d4", "e6", "e", value=32),
    ]
    features = [feature(salt, mass) for salt, mass in zip("abcde", (1, 2, 4, 8, 16), strict=True)]
    return rows, features


def test_source_union_transitive_and_cluster_assignment():
    rows, _ = cohort()
    rows[3]["experiment_id"] = "e2"
    groups = module.source_components(rows)
    assert groups[:5] == ["d1+d2+d3"] * 5
    assert groups[5:] == ["d4", "d4"]


def test_shared_experiment_not_crossing_and_novel_salt_purge():
    rows, features = cohort()
    columns = module.arm_columns(features[0])
    _, paired, _ = module.common_cohort(rows, features, columns, 298.15, 5)
    definitions = list(module.fold_definitions(paired))
    assert {
        "DOI_GROUPED_CV",
        "LEAVE_SOURCE_OUT",
        "LEAVE_CATION_FAMILY_OUT",
        "LEAVE_ANION_FAMILY_OUT",
        "LEAVE_ANION_FAMILY_OUT_AND_SOURCE_OUT",
    } <= {name for name, *_ in definitions}
    for split, _, train, test in definitions:
        assert not ({r["experiment_id"] for r in train} & {r["experiment_id"] for r in test})
        if "SOURCE_OUT" in split or split == "DOI_GROUPED_CV":
            assert not ({r["doi"] for r in train} & {r["doi"] for r in test})
        if "NOVEL_SALT" in split or "_FAMILY_OUT" in split:
            assert not ({r["salt_id"] for r in train} & {r["salt_id"] for r in test})
    folds, predictions = module.evaluate(paired, columns)
    assert folds and predictions
    ordinary = [r for r in predictions if r["split"] == "LEAVE_SOURCE_OUT"]
    assert any(r["known_salt"] for r in ordinary)
    assert any(not r["known_salt"] for r in ordinary)
    for row in predictions:
        assert row["M0_prediction"] == pytest.approx(row["M1_prediction"])
        assert row["M0_ad_distance"] == pytest.approx(row["M1_ad_distance"])
    summary = module.summarize(ordinary, replicates=100)
    assert summary["source_component_equal"]["delta_MAE_M0_minus_M1"] == 0
    assert summary["paired_source_cluster_CI95"] == [0, 0]


def test_endpoint_temperature_and_feature_complete_case_are_distinct():
    rows, features = cohort()
    rows[0]["endpoint_id"] = "EPS_REAL_F"
    rows[1]["temperature_K"] = "308"
    features[-1]["m1_cat_mass"] = ""
    columns = module.arm_columns(features[0])
    eligible, paired, rejects = module.common_cohort(rows, features, columns, 298.15, 5)
    assert len(eligible) == 5
    assert len(paired) == 4
    assert {r["reason"] for r in rejects} == {
        "NONPRIMARY_ENDPOINT",
        "OUTSIDE_TEMP_WINDOW",
        "INCOMPLETE_M0_M1",
    }


def test_input_columns_reject_obvious_leakage():
    with pytest.raises(ValueError, match="Leakage"):
        module.arm_columns(["m0_mass", "m1_epsilon_fit"])
    assert module.arm_columns(["m0_mass", "m1_status", "m1_charge"])["M1"] == ["m1_charge"]


def test_one_doi_cannot_evaluate_even_with_many_salts(tmp_path):
    rows, features = cohort()
    for row in rows:
        row["doi"] = "https://doi.org/10.1021/je101184s"
    measure_file = tmp_path / "measure.csv"
    feature_file = tmp_path / "features.csv"
    for selected, path in ((rows, measure_file), (features, feature_file)):
        with path.open("w", encoding="utf-8", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(selected[0]))
            writer.writeheader()
            writer.writerows(selected)
    report = module.collect_report(measure_file, feature_file, tmp_path / "out", 298.15, 5)
    assert report["status"] == "NOT_TESTABLE"
    assert report["admitted_primary_coverage"]["measurements"] == 7
    assert report["common_feature_coverage"]["dois"] == 1
    assert report["predictions"] == 0


def test_feature_excluded_row_still_preserves_event_bridge():
    rows, features = cohort()
    rows[1]["salt_id"] = "unrepresented"
    columns = module.arm_columns(features[0])
    _, paired, _ = module.common_cohort(rows, features, columns, 298.15, 5)
    assert paired[0]["source_cluster"] == paired[1]["source_cluster"] == "d1+d2"


def test_inchikey_bridge_does_not_accept_conflicting_salt_identity():
    rows, features = cohort()
    features[0]["inchikey"] = "IK"
    rows[0]["salt_id"] = "conflicting"
    rows[0]["inchikey"] = "IK"
    with pytest.raises(ValueError, match="Conflicting salt_id"):
        module.common_cohort(rows, features, module.arm_columns(features[0]), 298.15, 5)
