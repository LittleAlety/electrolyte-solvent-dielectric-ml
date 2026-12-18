"""Guard the common cohort, grouped preprocessing, noise and inference weights."""
import json
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
sys.path.insert(0, str(ROOT / "scripts/b773_corrected_transfer"))
import run_common_cohort as runner

PREPARED = ROOT / "outputs/b773_corrected_transfer/common_cohort_20261210/prepared_v1"


def test_locked_common_rows_and_exact_arm_budgets():
    protocol = json.loads((PREPARED / "protocol.json").read_bytes())
    raw = (PREPARED / "prepared.json").read_bytes()
    data = json.loads(raw)
    assert runner.digest(raw) == protocol["prepared_sha256"]
    assert protocol["status"] == "LOCKED_BEFORE_PREDICTIONS"
    assert len(data["rows"]) == 9 and len({r["inchikey"] for r in data["rows"]}) == 4
    assert [len(data["columns"][f"A{i}"]) for i in range(7)] == [11, 13, 12, 15, 13, 14, 17]
    assert all(len(data["columns"][f"A0_NOISE_{seed}"]) == 17 for seed in runner.NOISE_SEEDS)
    assert all(r["cation_family"] and r["anion_family"] for r in data["rows"])
    assert data["input_measurements"] == len(data["rows"]) + len(data["exclusions"])
    assert not any(k in " ".join(data["columns"]["A6"]).lower() for k in ["value", "doi", "team", "target"])


def test_noise_is_identity_keyed_and_seed_order_independent():
    a = runner.noise("canonical-salt-a", 7730)
    assert a == runner.noise("canonical-salt-a", 7730)
    assert a != runner.noise("canonical-salt-b", 7730)
    assert a != runner.noise("canonical-salt-a", 7731)
    assert len(a) == 6
    data = json.loads((PREPARED / "prepared.json").read_bytes())
    for salt in {r["inchikey"] for r in data["rows"]}:
        vectors = [[r["numeric"][f"noise_7730_{i}"] for i in range(6)]
                   for r in data["rows"] if r["inchikey"] == salt]
        assert all(v == vectors[0] for v in vectors)


def test_inner_scaler_never_sees_outer_test_and_inner_groups_are_disjoint(monkeypatch):
    sizes = []
    fit, split = runner.StandardScaler.fit, runner.GroupKFold.split

    def checked_fit(scaler, x, *args, **kwargs):
        assert np.max(x) < 1e6
        sizes.append(len(x))
        return fit(scaler, x, *args, **kwargs)

    def checked_split(cv, x, y=None, groups=None):
        assert groups is not None
        for train, valid in split(cv, x, y, groups):
            assert set(np.asarray(groups)[train]).isdisjoint(np.asarray(groups)[valid])
            yield train, valid

    monkeypatch.setattr(runner.StandardScaler, "fit", checked_fit)
    monkeypatch.setattr(runner.GroupKFold, "split", checked_split)
    pred, audit = runner.fit_nested(np.arange(12).reshape(6, 2), np.arange(6),
                                    np.array([[1e9, 1e9]]), ["a", "a", "b", "b", "c", "c"])
    assert len(pred) == 1 and 4 in sizes and 6 in sizes
    assert audit["alpha"] in runner.ALPHAS and len(audit["candidate_inner_mae"]) == 4


def test_novel_source_and_team_folds_purge_all_test_identities_and_events():
    data = json.loads((PREPARED / "prepared.json").read_bytes())
    rows = data["rows"]
    counts = {}
    for split, held, train, test in runner.fold_definitions(rows):
        assert not {rows[i]["experiment_id"] for i in train} & {rows[i]["experiment_id"] for i in test}
        if "NOVEL_SALT" in split or split == "LEAVE_SALT_OUT":
            assert not {rows[i]["inchikey"] for i in train} & {rows[i]["inchikey"] for i in test}
        counts[split] = counts.get(split, 0) + len(test)
    assert all(n == 9 for n in counts.values())
    with pytest.raises(ValueError, match="Insufficient"):
        runner.fit_nested(np.ones((2, 1)), np.ones(2), np.ones((1, 1)), ["a", "a"])


def test_weighted_estimates_and_intervals_do_not_mix_estimands():
    rows = [{"value": "1", "inchikey": s, "source_cluster": d}
            for s, d in [("a", "x"), ("a", "x"), ("a", "y"), ("b", "y"), ("c", "z")]]
    delta = np.array([1., 1., 4., 10., 20.])
    result = runner.contrast(rows, np.ones(5), np.ones(5) + delta)
    assert result["row_weighted"]["delta"] == pytest.approx(7.2)
    assert result["salt_equal"]["delta"] == pytest.approx((2 + 10 + 20) / 3)
    assert result["source_equal_within_salt_equal"]["delta"] == pytest.approx((1 + 7 + 20) / 3)
    assert result["row_weighted"]["salt_ci95"] == runner.bootstrap_ci(delta, rows, "inchikey")
    assert result["row_weighted"]["source_ci95"] == runner.bootstrap_ci(delta, rows, "source_cluster")
    assert "source_ci95" not in result["salt_equal"]
    assert "salt_ci95" not in result["source_equal_within_salt_equal"]
    assert result["verdict"] == "NO_CONFIRMATORY_INFERENCE_SMALL_PARTIAL_COHORT"


def test_insufficient_clusters_and_predictions_preserve_denominators():
    rows = [{"value": "1", "inchikey": s, "source_cluster": "one"} for s in ("a", "b")]
    result = runner.contrast(rows, np.ones(2), np.ones(2))
    assert result["row_weighted"]["salt_ci95"] is None
    assert result["row_weighted"]["source_ci95"] is None
    blocked = runner.contrast(rows, np.array([np.nan, np.nan]), np.ones(2))
    assert blocked["status"] == "NOT_TESTABLE" and blocked["requested_rows"] == 2


def test_modified_prepared_labels_fail_before_model_fitting(tmp_path):
    for name in ("prepared.json", "protocol.json"):
        (tmp_path / name).write_bytes((PREPARED / name).read_bytes())
    data = json.loads((tmp_path / "prepared.json").read_bytes())
    data["rows"][0]["value"] = "99"
    (tmp_path / "prepared.json").write_text(json.dumps(data), encoding="utf8")
    with pytest.raises(ValueError, match="Prepared input hash mismatch"):
        runner.evaluate(ROOT, tmp_path, tmp_path / "bad")
    assert not (tmp_path / "bad").exists()


def test_frozen_source_byte_drift_fails_before_predictions(tmp_path, monkeypatch):
    read = Path.read_bytes

    def changed(path):
        raw = read(path)
        return raw + b"changed" if path.resolve() == runner.LEDGER.resolve() else raw

    monkeypatch.setattr(Path, "read_bytes", changed)
    with pytest.raises(ValueError, match="Source hash mismatch"):
        runner.evaluate(ROOT, PREPARED, tmp_path / "bad")
    assert not (tmp_path / "bad").exists()
