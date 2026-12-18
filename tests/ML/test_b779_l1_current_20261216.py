"""Only the new statically reviewed module is imported; all writes use TEMP."""
import copy
import importlib.util
import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
SCRIPT = ROOT / "scripts/b779_multiscale_evaluation/evaluate_l1_current_20261216.py"
spec = importlib.util.spec_from_file_location("l1_current", SCRIPT)
m = importlib.util.module_from_spec(spec)
spec.loader.exec_module(m)
BASE = ROOT / m.BASE


@pytest.fixture(scope="module")
def frozen(tmp_path_factory):
    output = tmp_path_factory.mktemp("l1-only") / "prepared"
    m.prepare(output)
    return output


@pytest.fixture
def joined_inputs():
    return (m.load(BASE / "prepared_v1/prepared.json")["rows"],
            m.read_csv(ROOT / "outputs/b774_ionic_descriptors/ionic_multiscale_descriptors_v77.csv"),
            m.read_csv(ROOT / "outputs/b761_ionic_representation/identity_audit.csv"))


def test_prepared_scope_arms_and_constants(frozen):
    data, protocol = m.validate(frozen, m.sha(frozen / "protocol.json"))
    assert (len(data["rows"]), len(data["graph_audit"]), len(data["columns"])) == (19, 14, 13)
    base = data["columns"]["L0"]
    assert data["columns"]["L0_L1_PRIMARY"] == base + m.PRIMARY
    assert data["columns"]["L0_L1_SECONDARY"] == base + m.SECONDARY
    assert len([a for a in data["columns"] if a.startswith("L0_NOISE_")]) == 10
    assert "X0_n_rings" in protocol["constant_columns"]["L0"]
    assert protocol["baseline_replay"]["atol"] == 1e-10
    assert protocol["baseline_replay"]["rtol"] == 1e-12


def test_noise_shared_by_salt_and_dimensions(frozen):
    rows = m.load(frozen / "prepared.json")["rows"]
    for dim in (3, 13):
        for seed in m.SEEDS:
            by_salt = {}
            for row in rows:
                vector = [row["numeric"][f"noise_{dim}_{seed}_{i}"] for i in range(dim)]
                assert vector == m.noise(row["inchikey"], seed, dim)
                assert row["inchikey"] not in by_salt or by_salt[row["inchikey"]] == vector
                by_salt[row["inchikey"]] = vector
            assert len({tuple(v) for v in by_salt.values()}) == 14
    assert m.noise("salt", 7730, 3) != m.noise("salt", 7731, 3)


@pytest.mark.parametrize("kind", ["descriptor_duplicate", "identity_duplicate", "measurement_duplicate",
                                 "missing", "nan", "infinity", "blank", "formula", "volume",
                                 "family", "graph", "multiplicity", "charge", "ionkey"])
def test_strict_join_rejections(joined_inputs, kind):
    rows, desc, identities = copy.deepcopy(joined_inputs)
    key = rows[0]["inchikey"]
    d = next(x for x in desc if x["inchikey"] == key)
    graph = next(x for x in identities if x["inchikey"] == key)
    if kind == "descriptor_duplicate":
        desc.append(copy.deepcopy(d))
    elif kind == "identity_duplicate":
        identities.append(copy.deepcopy(graph))
    elif kind == "measurement_duplicate":
        rows.append(copy.deepcopy(rows[0]))
    elif kind == "missing":
        desc.remove(d)
    elif kind in ("nan", "infinity", "blank"):
        d["cat_hbd"] = {"nan": "nan", "infinity": "inf", "blank": ""}[kind]
    elif kind == "formula":
        d["size_asymmetry_AV"] = "0.9999"
    elif kind == "volume":
        d["cat_vol_vdw_A3"] = "151.391"
    elif kind == "family":
        d["cation_family"] = "ALTERED"
    elif kind == "graph":
        graph["frozen_smiles"] = "[Na+].[Cl-]"
    else:
        ion = json.loads(graph["cations"])
        ion[0][{"multiplicity": "count", "charge": "charge", "ionkey": "key"}[kind]] = 2
        graph["cations"] = json.dumps(ion)
    with pytest.raises((ValueError, TypeError)):
        m.joined_rows(rows, desc, identities)


def test_folds_exact_and_purges(frozen):
    data = m.load(frozen / "prepared.json")
    assert len(data["folds"]) == 39
    assert sum(x["status"] == "EVALUATED" for x in data["folds"]) == 36
    assert len({x["split"] for x in data["folds"]}) == 7
    rows = data["rows"]
    for fold in data["folds"]:
        train = [rows[i] for i in fold["train_indices"]]
        test = [rows[i] for i in fold["test_indices"]]
        assert not ({x["experiment_id"] for x in train} & {x["experiment_id"] for x in test})
        if "NOVEL_SALT" in fold["split"] or fold["split"] == "LEAVE_SALT_OUT":
            assert not ({x["inchikey"] for x in train} & {x["inchikey"] for x in test})


def test_inner_pipeline_uses_group_kfold_without_fitting(monkeypatch):
    module = m.helpers()
    observed = {}

    class SearchSpy:
        def __init__(self, pipeline, grid, cv, scoring):
            observed.update(pipeline=pipeline, grid=grid, cv=cv, scoring=scoring)
            self.best_params_ = {"ridge__alpha": 1.0}
            self.cv_results_ = {"mean_test_score": np.array([-1., -2., -3., -4.])}

        def fit(self, x, y, groups):
            observed.update(groups=groups.tolist(), train=x.tolist())

        def predict(self, x):
            return np.zeros(len(x))

    monkeypatch.setattr(module, "GridSearchCV", SearchSpy)
    module.fit_nested(np.ones((4, 2)), np.zeros(4), np.ones((2, 2)), ["a", "a", "b", "c"])
    assert list(observed["pipeline"].named_steps) == ["standardscaler", "ridge"]
    assert type(observed["cv"]).__name__ == "GroupKFold"
    assert observed["cv"].n_splits == 3
    assert observed["groups"] == ["a", "a", "b", "c"]
    assert observed["grid"] == {"ridge__alpha": [.1, 1., 10., 100.]}


@pytest.mark.parametrize("kind", ["protocol", "prepared", "source", "runtime", "arms", "folds"])
def test_validation_rejects_drift(frozen, tmp_path, monkeypatch, kind):
    p = tmp_path / "prepared"
    p.mkdir()
    for name in ("protocol.json", "prepared.json"):
        (p / name).write_bytes((frozen / name).read_bytes())
    trusted = m.sha(p / "protocol.json")
    if kind == "protocol":
        (p / "protocol.json").write_text("{}")
    elif kind == "prepared":
        (p / "prepared.json").write_text("{}")
    elif kind == "runtime":
        monkeypatch.setattr(m, "runtime", lambda: {"python": "DRIFT"})
    else:
        data, protocol = m.load(p / "prepared.json"), m.load(p / "protocol.json")
        if kind == "source":
            fixture = tmp_path / "own_source"
            fixture.write_text("original")
            data["source_hashes"][str(fixture)] = m.sha(fixture)
            protocol["source_hashes_sha256"] = m.canonical(data["source_hashes"])
            fixture.write_text("TAMPER")
        elif kind == "arms":
            data["columns"]["L0"] = []
        else:
            data["folds"][0]["train_indices"] = []
        (p / "prepared.json").write_text(json.dumps(data))
        protocol["prepared_sha256"] = m.sha(p / "prepared.json")
        (p / "protocol.json").write_text(json.dumps(protocol))
        trusted = m.sha(p / "protocol.json")
    with pytest.raises(ValueError):
        m.validate(p, trusted)


def review_fixture(frozen, tmp_path):
    data, protocol = m.load(frozen / "prepared.json"), m.load(frozen / "protocol.json")
    review = {"verdict": "NO_CRITICAL_OR_IMPORTANT_FINDINGS", "authorize_evaluation": True,
              "generator_sha256": m.sha(SCRIPT), "protocol_sha256": m.sha(frozen / "protocol.json"),
              "prepared_sha256": protocol["prepared_sha256"], "runtime_sha256": m.canonical(m.runtime()),
              "source_hashes_sha256": m.canonical(data["source_hashes"])}
    path = tmp_path / "MOCK_EXTERNAL_REVIEW_NOT_REAL_APPROVAL.json"
    path.write_text(json.dumps(review))
    return path, review


@pytest.mark.parametrize("kind", ["absent", "hash", "verdict", "authorization", "generator", "runtime", "source", "protocol"])
def test_evaluation_review_gate_before_any_fit(frozen, tmp_path, monkeypatch, kind):
    monkeypatch.setattr(m, "helpers", lambda *a: pytest.fail("Must reject before helper/fit loading"))
    path, review = review_fixture(frozen, tmp_path)
    fields = {"verdict": "verdict", "authorization": "authorize_evaluation", "generator": "generator_sha256",
              "runtime": "runtime_sha256", "source": "source_hashes_sha256", "protocol": "protocol_sha256"}
    if kind in fields:
        review[fields[kind]] = "INVALID"
        path.write_text(json.dumps(review))
    # Some bindings are checked after source validation, whose pure fold helper is permitted.
    if kind in ("generator", "runtime", "source"):
        monkeypatch.undo()
        real = m.helpers()
        real.fit_nested = lambda *a: pytest.fail("No fit authorized")
        monkeypatch.setattr(m, "helpers", lambda *a: real)
    with pytest.raises(ValueError):
        m.evaluate(frozen, tmp_path / "no_results", None if kind == "absent" else path,
                   "0"*64 if kind == "hash" else m.sha(path))
    assert not (tmp_path / "no_results").exists()


def test_full_evaluation_flow_spy_only_no_production_fits(frozen, tmp_path, monkeypatch):
    """468 spy calls return frozen predictions; no numerical model fitting."""
    module = m.helpers()
    baseline = m.load(BASE / "results_v1/predictions.json")
    evaluated = [f for f in m.load(BASE / "results_v1/folds.json") if f["status"] == "EVALUATED"]
    count = []

    def fake_fit(x, y, test, salts):
        fold = evaluated[len(count) % 36]
        ids = [r["measurement_id"] for r in m.load(frozen / "prepared.json")["rows"]]
        indices = [ids.index(i) for i in fold["test_measurement_ids"]]
        pred = [baseline[fold["split"]]["A0"][i] for i in indices]
        count.append((len(x), len(test), len(set(salts))))
        return pred, copy.deepcopy(fold["fits"]["A0"])

    spy = SimpleNamespace(fold_definitions=module.fold_definitions, fit_nested=fake_fit, contrast=module.contrast)
    monkeypatch.setattr(m, "helpers", lambda *a: spy)
    review, _ = review_fixture(frozen, tmp_path)
    contrasts = m.evaluate(frozen, tmp_path / "mock_results", review, m.sha(review))
    assert len(count) == 36 * 13
    assert len(contrasts) == 7 and all(len(v) == 12 for v in contrasts.values())
    assert all(v["row_weighted"]["delta"] == 0 for v in contrasts["LEAVE_SALT_OUT"].values())


@pytest.mark.parametrize("kind", ["prediction", "mask", "alpha", "scores", "order"])
def test_baseline_replay_rejects_drift(frozen, kind):
    data = m.load(frozen / "prepared.json")
    predictions = {s: {"L0": arms["A0"]} for s, arms in m.load(BASE / "results_v1/predictions.json").items()}
    folds = m.load(BASE / "results_v1/folds.json")
    for fold in folds:
        if fold["status"] == "EVALUATED":
            fold["fits"]["L0"] = fold["fits"]["A0"]
    if kind in ("prediction", "mask"):
        predictions["LEAVE_SALT_OUT"]["L0"][0] = None if kind == "mask" else 9999
    elif kind == "alpha":
        folds[0]["fits"]["L0"]["alpha"] = 9999
    elif kind == "scores":
        folds[0]["fits"]["L0"]["candidate_inner_mae"][0] += .001
    else:
        folds[0]["test_measurement_ids"] = ["DRIFT"]
    with pytest.raises(ValueError):
        m.compare_baseline(predictions, folds, data)


def test_immutable_preparation(frozen):
    with pytest.raises(ValueError, match="already exists"):
        m.prepare(frozen)
