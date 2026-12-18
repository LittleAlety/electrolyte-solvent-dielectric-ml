"""Expanded preparation preserves the independently reviewed baseline algorithms."""
import json
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
sys.path.insert(0, str(ROOT / "scripts/b773_corrected_transfer"))
import run_expanded_common_cohort as runner


def test_single_gas_minimum_is_not_complete_formal_feature():
    assert runner.complete_feature({"n_unique_minima": 1}) is False


@pytest.fixture(scope="module")
def prepared(tmp_path_factory):
    output = tmp_path_factory.mktemp("expanded-common") / "prepared"
    protocol = runner.prepare(ROOT, output)
    return output, protocol, json.loads((output / "prepared.json").read_bytes())


def test_expanded_preparation_coverage_noise_and_unrounded_logs(prepared):
    output, protocol, data = prepared
    rows = data["rows"]
    assert len(rows) == 11 and len({r["inchikey"] for r in rows}) == 6
    assert data["reviewed_gas_salts"] == 7
    assert data["historical_eligible_rows"] == 26 and data["historical_eligible_salts"] == 21
    assert data["input_measurements"] == len(rows) + len(data["exclusions"])
    assert len({r["doi"] for r in rows}) == 4 and len({r["team_id"] for r in rows}) == 3
    assert [len(data["columns"][f"A{i}"]) for i in range(7)] == [11, 13, 12, 15, 13, 14, 17]
    assert not any(r["inchikey"].startswith("JWFP") for r in rows)
    assert next(r for r in data["eligible_dispositions"] if r["inchikey"].startswith("JWFP"))["reason"] == "SINGLE_MINIMUM_A3_UNIDENTIFIABLE"
    old = json.loads((ROOT / runner.OLD_COMMON / "prepared_v1/prepared.json").read_bytes())
    by_id = {r["measurement_id"]: r for r in rows}
    assert all(by_id[r["measurement_id"]] == r for r in old["rows"])
    for row in rows:
        for seed in runner.old.NOISE_SEEDS:
            assert [row["numeric"][f"noise_{seed}_{i}"] for i in range(6)] == runner.old.noise(row["inchikey"], seed)
    assert all(np.isfinite(list(r["numeric"].values())).all() for r in rows)
    frz = next(v for k, v in data["unrounded_corrected"].items() if k.startswith("FRZ"))
    from postprocess_orca import parse_output
    assert frz["dipole_D"] == parse_output(Path(frz["log"]))["dipole_magnitude_D"]
    assert frz["dipole_D"] != round(frz["dipole_D"], 3)
    assert not (output / "predictions.json").exists() and protocol["status"] == "LOCKED_BEFORE_PREDICTIONS"


@pytest.mark.parametrize("kind", ["review", "package", "source", "unreviewed"])
def test_tampered_admission_fails_before_preparation(tmp_path, monkeypatch, kind):
    parent, _ = runner.PACKAGES["expanded"]
    target = (ROOT / {"review": parent / "independent_review.json",
                      "unreviewed": parent / "independent_review.json",
                      "package": parent / "candidate_v2/labels.csv",
                      "source": Path("data/ionic_database/normalized/measurements.csv")}[kind]).resolve()
    original = Path.read_bytes

    def changed(path):
        raw = original(path)
        if path.resolve() != target:
            return raw
        if kind == "unreviewed":
            data = json.loads(raw)
            data["verdict"] = "PENDING_INDEPENDENT_REVIEW"
            return json.dumps(data).encode()
        return raw + b"changed"

    monkeypatch.setattr(Path, "read_bytes", changed)
    with pytest.raises(ValueError, match="Source hash mismatch"):
        runner.prepare(ROOT, tmp_path / "bad")
    assert not (tmp_path / "bad").exists()


@pytest.mark.parametrize("kind", ["protocol", "preparedlabel", "source"])
def test_modified_frozen_inputs_fail_before_predictions(prepared, tmp_path, monkeypatch, kind):
    source, _, _ = prepared
    target = tmp_path / "prepared"
    target.mkdir()
    for name in ("prepared.json", "protocol.json"):
        (target / name).write_bytes((source / name).read_bytes())
    pin = runner.digest((target / "protocol.json").read_bytes())
    if kind == "source":
        original = Path.read_bytes

        def changed(path):
            raw = original(path)
            return raw + b"changed" if path.resolve() == runner.old.LEDGER.resolve() else raw

        monkeypatch.setattr(Path, "read_bytes", changed)
    else:
        path = target / ("protocol.json" if kind == "protocol" else "prepared.json")
        data = json.loads(path.read_bytes())
        if kind == "protocol":
            data["bootstrap_replicates"] = 2
        else:
            data["rows"][0]["value"] = "99"
        path.write_text(json.dumps(data))
    with pytest.raises(ValueError, match="hash mismatch"):
        runner.evaluate(ROOT, target, tmp_path / "bad", pin)
    assert not (tmp_path / "bad").exists()


def equivalent(a, b):
    if isinstance(a, dict):
        assert set(a) == set(b)
        for key in a:
            equivalent(a[key], b[key])
    elif isinstance(a, list):
        assert len(a) == len(b)
        for x, y in zip(a, b, strict=True):
            equivalent(x, y)
    elif isinstance(a, float):
        assert a == pytest.approx(b, rel=1e-12, abs=1e-12)
    else:
        assert a == b


def test_old_nine_row_replay_all_predictions_folds_contrasts_and_core239(tmp_path):
    prepared = tmp_path / "prepared"
    runner.prepare(ROOT, prepared, "baseline")
    data = json.loads((prepared / "prepared.json").read_bytes())
    old_data = json.loads((ROOT / runner.OLD_COMMON / "prepared_v1/prepared.json").read_bytes())
    assert data["rows"] == old_data["rows"] and data["columns"] == old_data["columns"]
    result = tmp_path / "replay"
    runner.evaluate(ROOT, prepared, result, runner.digest((prepared / "protocol.json").read_bytes()))
    original = ROOT / runner.OLD_COMMON / "results_v1"
    for name in ("predictions.json", "folds.json", "measurement_order.json"):
        equivalent(json.loads((result / name).read_bytes()), json.loads((original / name).read_bytes()))
    a, b = [json.loads((p / "summary.json").read_bytes()) for p in (result, original)]
    for key in ("comparisons", "coverage", "feature_counts", "constant_features", "fold_statuses", "exclusion_counts"):
        equivalent(a[key], b[key])
    for key in ("model_state", "predictions", "comparisons", "historical_prediction_max_abs_drift", "training_count"):
        equivalent(a["frozen_neutral"][key], b["frozen_neutral"][key])
    assert len(a["comparisons"]) == 7 and all(len(v) == 13 for v in a["comparisons"].values())
    assert len(json.loads((result / "folds.json").read_bytes())) == 24
