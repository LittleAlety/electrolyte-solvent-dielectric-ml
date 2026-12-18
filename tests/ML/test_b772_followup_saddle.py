"""Two-sided LBHL saddle staging preserves the original chemistry reference."""
import hashlib
import importlib.util
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
RUN = "LBHLGZNUPKUZJC-UHFFFAOYSA-N_2"
RECOVERY = Path("outputs/b772_multiconformer_orca/followup_20261206_recovery_1243")


def module(name):
    spec = importlib.util.spec_from_file_location(name, ROOT / f"scripts/b772_multiconformer_orca/{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_real_staging_is_symmetric_point15_and_keeps_original_reference(tmp_path):
    output = tmp_path / "staged"
    result = module("stage_followup_saddle").stage(output=output)
    assert len(result["jobs"]) == 2
    xyz = (ROOT / RECOVERY / "raw" / RUN / "geom.xyz").read_text().splitlines()[2:]
    original = np.array([r.split()[1:] for r in xyz], dtype=float)
    symbols = [r.split()[0] for r in xyz]
    points = []
    for job in result["jobs"]:
        rows = (output / job["run"] / "geom.xyz").read_text().splitlines()[2:]
        assert [r.split()[0] for r in rows] == symbols
        points.append(np.array([r.split()[1:] for r in rows], dtype=float))
        assert job["mode_index"] == 6
        assert job["frequency_cm_inverse"] == pytest.approx(-117.48, abs=.01)
        assert job["original_chemistry_reference"]["run"] == RUN
        assert job["original_chemistry_reference"]["geometry_sha256"] == "4cc688afb14ec6cabf72ad099d4f816a8b0c13e45bf94dcb32b21e133f04544e"
        assert job["original_chemistry_reference"]["geometry_sha256"] != job["geometry_sha256"]
        assert np.max(np.linalg.norm(points[-1] - original, axis=1)) == pytest.approx(.15, abs=2e-9)
    assert np.allclose((points[0] + points[1]) / 2, original, atol=1e-9, rtol=0)
    assert (output / "joblist").read_bytes() == ("\n".join(j["run"] for j in result["jobs"]) + "\n").encode()


def test_bad_frequency_exit_is_rejected_before_staging(tmp_path):
    recovery = tmp_path / "recovery"
    shutil.copytree(ROOT / RECOVERY, recovery)
    report = json.loads((recovery / "report.json").read_bytes())
    next(r for r in report["runs"] if r["run"] == RUN)["exit_code"] = "1:0"
    (recovery / "report.json").write_text(json.dumps(report), encoding="utf8")
    with pytest.raises(ValueError, match="scheduler"):
        module("stage_followup_saddle").stage(output=tmp_path / "staged", recovery=recovery)


def test_changed_hessian_is_rejected(tmp_path):
    recovery = tmp_path / "recovery"
    shutil.copytree(ROOT / RECOVERY, recovery)
    with (recovery / "raw" / RUN / "job.hess").open("ab") as handle:
        handle.write(b"changed")
    with pytest.raises(ValueError, match="hash"):
        module("stage_followup_saddle").stage(output=tmp_path / "staged", recovery=recovery)


@pytest.mark.parametrize(("count", "expected", "passes"), [(12,12,True),(2,2,True),(2,12,False),(12,2,False),(2,0,False),(2,13,False)])
def test_explicit_expected_count_is_exact_and_bounded(count, expected, passes):
    jobs = [{"run": f"run_{i}"} for i in range(count)]
    submit = module("submit_live_followup_bridge")
    if passes:
        submit.validate_count(jobs, expected)
    else:
        with pytest.raises(ValueError):
            submit.validate_count(jobs, expected)


def test_two_count_bridge_dry_run_never_uploads_or_submits(tmp_path, monkeypatch):
    inputs = tmp_path / "inputs"
    inputs.mkdir()
    jobs = []
    for i in range(2):
        run = f"run_{i}"
        folder = inputs / run
        folder.mkdir()
        (folder / "geom.xyz").write_bytes(b"3\nfixture\nH 0 0 0\nH 1 0 0\nH 0 1 0\n")
        (folder / "job.inp").write_bytes(b"! r2SCAN-3c TightOpt NumFreq\n")
        jobs.append({"run": run,"geometry_sha256":hashlib.sha256((folder / "geom.xyz").read_bytes()).hexdigest(),
                     "input_sha256":hashlib.sha256((folder / "job.inp").read_bytes()).hexdigest()})
    (inputs / "manifest.json").write_text(json.dumps({"jobs":jobs}), encoding="utf8")
    (inputs / "joblist").write_bytes(b"run_0\nrun_1\n")
    calls = []
    submit = module("submit_live_followup_bridge")
    monkeypatch.setattr(submit, "invoke", lambda *args: calls.append(args) or "policy dry run")
    monkeypatch.setattr(sys, "argv", ["submit", "--inputs", str(inputs), "--receipt", str(tmp_path / "receipt.json"), "--expected-count", "2", "--job-name", "b77_lbhl_1206", "--dry-run"])
    submit.main()
    assert len(calls) == 1 and calls[0][0] == "submit" and "--dry-run" in calls[0]
    assert not (tmp_path / "receipt.json").exists()
    assert b"--array=1-2%2" in (inputs / "run.sbatch").read_bytes()


@pytest.mark.parametrize("section", ["atoms", "vibrational_frequencies"])
def test_semantically_changed_hessian_rejected_even_with_updated_hashes(tmp_path, section):
    recovery = tmp_path / "recovery"
    shutil.copytree(ROOT / RECOVERY, recovery)
    path = recovery / "raw" / RUN / "job.hess"
    text = path.read_text(encoding="ascii")
    start, tail = text.split(f"${section}\n", 1)
    lines = tail.splitlines(keepends=True)
    row_index = 1 if section == "atoms" else 7
    values = lines[row_index].split()
    values[2 if section == "atoms" else 1] = "99.0"
    lines[row_index] = " ".join(values) + "\n"
    payload = (start + f"${section}\n" + "".join(lines)).encode("ascii")
    path.write_bytes(payload)
    report_path = recovery / "report.json"
    report = json.loads(report_path.read_bytes())
    row = next(r for r in report["runs"] if r["run"] == RUN)
    for field in ["output_sha256", "remote_sha256"]:
        row[field]["job.hess"] = hashlib.sha256(payload).hexdigest()
    report_path.write_text(json.dumps(report), encoding="utf8")
    with pytest.raises(ValueError, match="Hessian"):
        module("stage_followup_saddle").stage(output=tmp_path / "staged", recovery=recovery)
