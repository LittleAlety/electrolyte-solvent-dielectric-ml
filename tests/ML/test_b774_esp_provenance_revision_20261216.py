"""Native ESP transfer provenance must be enforced before diagnostics publish."""
import copy
import hashlib
import importlib.util
import json
import shutil
from pathlib import Path

import pytest

ROOT=__import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
BASE=ROOT/"outputs/b774_ionic_descriptors/esp_surface_20261215_v1"
RECOVERY=BASE/"recovery_20261215_0305"
SPEC=importlib.util.spec_from_file_location("esp_provenance_revision",ROOT/"scripts/b774_ionic_descriptors/validate_esp_pilot_20261216.py")
validator=importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(validator)


def read(path):return json.loads(Path(path).read_bytes())


@pytest.fixture(scope="module")
def verified(tmp_path_factory):
    output=tmp_path_factory.mktemp("esp-provenance")/"analysis"
    validator.analyze(RECOVERY,output)
    return read(output/"VALIDATION.json")


@pytest.mark.parametrize("name,content",[("remote_hashes_before.log","TAMPERED"),("remote_hashes_after.log","TAMPERED"),("TRANSFER_PLAN.json","[]")])
def test_declared_provenance_drift_rejected_before_publish(tmp_path,name,content):
    copied=tmp_path/"recovery";shutil.copytree(RECOVERY,copied)
    (copied/name).write_text(content)
    output=tmp_path/"analysis"
    with pytest.raises(ValueError,match="provenance drift"):validator.analyze(copied,output)
    assert not output.exists()


def test_actual_native_provenance_and_source_hashes_are_complete(verified):
    receipt=read(RECOVERY/"RECOVERY_MANIFEST.json")
    p=verified["recovery_provenance"]
    assert p["scheduler"]["job_id"]=="5122917" and p["scheduler"]["state"]=="COMPLETED" and p["scheduler"]["exit_code"]=="0:0"
    assert p["transfer_files"]==len(p["fixed_local_remote_mapping"])==23
    assert p["remote_before_after_native_hashes_match"]
    paths={str((RECOVERY/name).resolve()) for name in ("TRANSFER_PLAN.json","remote_hashes_before.log","remote_hashes_after.log")}
    paths.add(str((ROOT/receipt["scheduler_query"]).resolve()))
    assert paths <= set(verified["source_hashes"])
    assert all(hashlib.sha256(Path(path).read_bytes()).hexdigest()==h for path,h in verified["source_hashes"].items())


def test_physical_metrics_and_failed_mean_convergence_exactly_preserved(verified):
    old=read(BASE/"analysis_20261215_v1/VALIDATION.json")
    for key,value in old.items():
        if key not in {"schema","generator_sha256"}:assert verified[key]==value
    assert verified["formal_feature_admission"] is False and verified["independent_review"] is False
    assert verified["convergence"]["status"]=="NOT_CONVERGED_FIXED_GRIDS"
    mean=verified["convergence"]["metrics"]["surface_area_weighted_mean_V_au"]
    assert not mean["pass"] and .039 < mean["relative_difference"] < .040


@pytest.mark.parametrize("text",["5122917|b774|FAILED|1:0|00:01|1\n","5122917|b774|COMPLETED|1:0|00:01|1\n","5122918|b774|COMPLETED|0:0|00:01|1\n","5122917|b774|COMPLETED|0:0|00:01|1\n"*2,"5122917|b774|COMPLETED|0:0\n",""])
def test_scheduler_semantics_fail_closed(text):
    with pytest.raises(ValueError):validator.parse_terminal_scheduler(text)


@pytest.mark.parametrize("kind",["remote","submitted_script","duplicate_local","duplicate_remote","missing","extra"])
def test_plan_semantics_fail_even_with_updated_declared_plan_hash(tmp_path,kind):
    copied=tmp_path/"recovery";shutil.copytree(RECOVERY,copied)
    receipt=read(copied/"RECOVERY_MANIFEST.json");plan=read(copied/"TRANSFER_PLAN.json")
    if kind=="remote":plan[0]["remote"]+="-wrong"
    elif kind=="submitted_script":next(r for r in plan if r["local_relative"]=="submitted.sbatch")["remote"]=validator.REMOTE_ROOT+"/submitted.sbatch"
    elif kind=="duplicate_local":plan[1]["local_relative"]=plan[0]["local_relative"]
    elif kind=="duplicate_remote":plan[1]["remote"]=plan[0]["remote"]
    elif kind=="missing":plan.pop()
    else:plan.append(copy.deepcopy(plan[0]))
    path=copied/"TRANSFER_PLAN.json";path.write_text(json.dumps(plan))
    receipt["transfer_plan_sha256"]=validator.sha(path)
    with pytest.raises(ValueError,match="plan"):
        validator.verify_recovery_provenance(copied,receipt,set(receipt["remote_file_sha256"]))


@pytest.mark.parametrize("kind",["before","after","duplicate","hash_value"])
def test_hash_inventory_semantics_fail_even_with_updated_declared_log_hash(tmp_path,kind):
    copied=tmp_path/"recovery";shutil.copytree(RECOVERY,copied)
    receipt=read(copied/"RECOVERY_MANIFEST.json")
    label="after" if kind=="after" else "before"
    path=copied/f"remote_hashes_{label}.log";lines=path.read_text().splitlines()
    if kind=="duplicate":lines[-1]=lines[0]
    elif kind=="hash_value":lines[0]="0"*64+lines[0][64:]
    else:lines.pop()
    path.write_text("\n".join(lines)+"\n")
    receipt[f"remote_{label}_sha256"]=validator.sha(path)
    with pytest.raises(ValueError):validator.verify_recovery_provenance(copied,receipt,set(receipt["remote_file_sha256"]))


def test_original_scheduler_hash_drift_rejected_before_publish(tmp_path,monkeypatch):
    target=(ROOT/validator.SCHEDULER_QUERY).resolve();original=Path.read_bytes
    monkeypatch.setattr(Path,"read_bytes",lambda path: original(path)+b"tamper" if path.resolve()==target else original(path))
    output=tmp_path/"analysis"
    with pytest.raises(ValueError,match="provenance drift"):validator.analyze(RECOVERY,output)
    assert not output.exists()


def test_recovery_receipt_drift_rejected_before_publish(tmp_path):
    copied=tmp_path/"recovery";shutil.copytree(RECOVERY,copied)
    path=copied/"RECOVERY_MANIFEST.json";path.write_bytes(path.read_bytes()+b"\n")
    output=tmp_path/"analysis"
    with pytest.raises(ValueError,match="manifest drift"):validator.analyze(copied,output)
    assert not output.exists()


def test_existing_output_is_immutable(tmp_path):
    with pytest.raises(FileExistsError):validator.analyze(RECOVERY,tmp_path)
