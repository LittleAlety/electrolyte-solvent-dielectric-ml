"""Protect target-independent selection and immutable historical provenance."""
import hashlib
import json
import sys
from collections import Counter
from pathlib import Path

import pytest

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
sys.path.insert(0, str(ROOT / "scripts/b772_multiconformer_orca"))
import stage_historical_expansion as stage


@pytest.fixture(scope="module")
def staged(tmp_path_factory):
    output = tmp_path_factory.mktemp("historical-expansion") / "one"
    read = Path.read_bytes

    def no_outcomes(path):
        assert "results_v1" not in path.parts, "Prediction outcomes must never enter selection"
        return read(path)

    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(Path, "read_bytes", no_outcomes)
        result = stage.stage(ROOT, output)
    return result, output


def test_all_dispositions_are_kept_and_first_four_canonical_keys_selected(staged):
    data, _ = staged
    assert len(data["jobs"]) == 12 and data["historical_starts"] == 54
    assert data["audited_stageB_starts"] == data["eligible_stageB_starts"] == 42
    assert Counter(r["disposition"] for r in data["dispositions"]) == {
        "SELECTED": 12, "DEFERRED_LATER_BATCH": 30, "ALREADY_PREFLIGHTED": 12}
    assert len(data["eligible_stageB_salts"]) == 14
    assert data["selected_salts"] == sorted(data["eligible_stageB_salts"])[:4]
    assert not set(data["selected_salts"]) & stage.PRIOR_KEYS
    assert all(r["geometry_screen"] == "PASS" for r in data["dispositions"]
               if r["disposition"] != "ALREADY_PREFLIGHTED")


def test_geometry_bytes_unchanged_and_original_references_preserved(staged):
    data, output = staged
    for job in data["jobs"]:
        folder = output / job["run"]
        assert (folder / "geom.xyz").read_bytes() == (ROOT / stage.HISTORICAL / job["run"] / "geom.xyz").read_bytes()
        assert hashlib.sha256((folder / "geom.xyz").read_bytes()).hexdigest() == job["geometry_sha256"]
        assert (folder / "job.inp").read_bytes() == stage.SPEC
        assert b"TightOpt NumFreq" in stage.SPEC and b"%geom MaxIter 300 end" in stage.SPEC
        assert b"%elprop Polar 1 end" in stage.SPEC
        ref = job["original_chemistry_reference"]
        assert (output / ref["local_copy"]).read_bytes() == Path(ref["source_path"]).read_bytes()
        assert hashlib.sha256((output / ref["local_copy"]).read_bytes()).hexdigest() == ref["geometry_sha256"]
        assert job["scientific_admission"] == "NOT_EVALUATED"
    assert json.loads((output / "manifest.json").read_bytes()) == data


def test_successive_batches_do_not_overlap(staged, tmp_path):
    first, _ = staged
    second = stage.stage(ROOT, tmp_path / "two", batch=2)
    assert second["selected_salts"] == first["eligible_stageB_salts"][4:8]
    assert not set(first["selected_salts"]) & set(second["selected_salts"])


def test_historical_geometry_tampering_rejects_before_output(tmp_path, monkeypatch):
    target = (ROOT / stage.HISTORICAL / "FRZPYEHDSAQGAS-UHFFFAOYSA-M_1/geom.xyz").resolve()
    original = Path.read_bytes

    def changed(path):
        raw = original(path)
        return raw + b"changed" if path.resolve() == target else raw

    monkeypatch.setattr(Path, "read_bytes", changed)
    with pytest.raises(ValueError, match="Source hash mismatch"):
        stage.stage(ROOT, tmp_path / "bad")
    assert not (tmp_path / "bad").exists()


def test_frozen_catalog_database_tampering_rejects_before_query(tmp_path, monkeypatch):
    target = (ROOT / stage.CATALOG / "files.sqlite").resolve()
    original = Path.read_bytes

    def changed(path):
        raw = original(path)
        return raw + b"changed" if path.resolve() == target else raw

    monkeypatch.setattr(Path, "read_bytes", changed)
    with pytest.raises(ValueError, match="Source hash mismatch"):
        stage.stage(ROOT, tmp_path / "bad")


def test_invalid_or_existing_stage_rejected_without_overwrite(tmp_path):
    with pytest.raises(ValueError, match="new immutable"):
        stage.stage(ROOT, tmp_path)
    with pytest.raises(ValueError, match="Batch must"):
        stage.stage(ROOT, tmp_path / "bad", batch=5)
