"""Verify EtSO4 restarts retain original chemistry and exact source provenance."""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
sys.path.insert(0, str(ROOT / "scripts/b772_multiconformer_orca"))
import stage_etso4_repair as stage


def test_two_native_saddle_displacements_and_one_exact_native_continuation(tmp_path):
    out = tmp_path / "inputs"
    result = stage.stage(ROOT, out)
    assert len(result["jobs"]) == 3 and result["parent_denominator"] == 8
    assert result["parent_raw_files_verified"] == 39
    assert result["scientific_admission"] == "NOT_EVALUATED"
    paths = [out / j["run"] / "geom.xyz" for j in result["jobs"]]
    first = ROOT / stage.RECOVERY / "raw" / f"{stage.KEY}_torsion_1"
    parent = stage.geometry.read_xyz((first / "job.xyz").read_text())
    displaced = [stage.geometry.read_xyz(p.read_text()) for p in paths[:2]]
    assert np.allclose((displaced[0].points + displaced[1].points) / 2, parent.points, rtol=0, atol=1e-9)
    for geometry in displaced:
        assert max(np.linalg.norm(geometry.points - parent.points, axis=1)) == pytest.approx(.15, abs=1e-9)
    assert paths[2].read_bytes() == (ROOT / stage.RECOVERY / "raw" /
                                    f"{stage.KEY}_torsion_2/job.xyz").read_bytes()
    for job, path in zip(result["jobs"], paths, strict=True):
        assert hashlib.sha256(path.read_bytes()).hexdigest() == job["geometry_sha256"]
        assert (path.parent / "job.inp").read_bytes() == stage.SPEC
        assert b"%geom MaxIter 300 end" in stage.SPEC and b"%elprop Polar 1 end" in stage.SPEC
        assert job["scientific_admission"] == "NOT_EVALUATED"
        ref = job["original_chemistry_reference"]
        assert hashlib.sha256((out / ref["local_copy"]).read_bytes()).hexdigest() == ref["geometry_sha256"]
    assert result["jobs"][2]["parent_geometry_status"] == "NONSTATIONARY_MAX_CYCLES"
    assert json.loads((out / "manifest.json").read_bytes()) == result


def test_hessian_source_tampering_rejected_before_output(tmp_path, monkeypatch):
    target = (ROOT / stage.RECOVERY / "raw" / f"{stage.KEY}_torsion_1/job.hess").resolve()
    read = Path.read_bytes

    def changed(path):
        raw = read(path)
        return raw + b"changed" if path.resolve() == target else raw

    monkeypatch.setattr(Path, "read_bytes", changed)
    with pytest.raises(ValueError, match="Source hash mismatch"):
        stage.stage(ROOT, tmp_path / "bad")
    assert not (tmp_path / "bad").exists()


def test_refuses_overwriting_existing_stage(tmp_path):
    with pytest.raises(ValueError, match="new immutable"):
        stage.stage(ROOT, tmp_path)
