"""Full attempt identity, preserved history, fixed clustering and failure gates."""
import copy
import hashlib
import json
import sys
from pathlib import Path

import pytest

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
sys.path.insert(0, str(ROOT / "scripts/b772_multiconformer_orca"))
import audit_historical_attempt_acceptance_20261213 as audit


@pytest.fixture(scope="module")
def verified(tmp_path_factory):
    output = tmp_path_factory.mktemp("attempt-aware") / "candidate"
    return audit.build(ROOT, output), output


def test_actual_identity_denominators_and_preserved_history(verified):
    result, _ = verified
    prior = json.loads((ROOT / audit.PRIOR / "acceptance.json").read_bytes())
    assert result["denominator"] == result["unique_start_denominator"] == len(result["runs"]) == 35
    assert result["attempt_denominator"] == len(result["attempt_ledger"]) == 46
    assert result["observation_denominator"] == len(result["observations"]) == 58
    assert len({r["attempt_id"] for r in result["attempt_ledger"]}) == 46
    assert len({r["run"] for r in result["runs"]}) == 35
    assert result["original_attempt_rows"] == prior["runs"]
    assert sum(r["status"] == "CANCELLED_OPERATIONAL" for r in result["original_attempt_rows"]) == 11
    assert sum(r["latest_result"]["status"] == "CANCELLED_OPERATIONAL" for r in result["attempt_ledger"]) == 11
    assert len(result["retry_links"]) == 11
    assert len({v["run"] for v in result["local_gate_pass_values"]}) == len(result["local_gate_pass_values"])
    assert result["new_terminal_count"] == 17
    assert sum(r["all_gates_pass"] for r in result["new_terminal_results"]) == 16
    assert result["raw_files_verified"] == 122
    assert sum(b["local_input_files_verified"] for b in result["snapshot_batches"]) == 62
    assert sum(b["remote_input_files_verified"] for b in result["snapshot_batches"]) == 62


def test_repeat_observation_does_not_inflate_attempts_and_duplicates_fail_closed(verified):
    result, _ = verified
    observations = copy.deepcopy(result["observations"])
    assert len(audit.observation_ledger(observations)) == 46
    repeated = copy.deepcopy(observations[0])
    repeated["report_sha256"] = "new distinct report"
    repeated["observation_id"] = repeated["report_sha256"] + ":" + repeated["attempt_id"]
    assert len(audit.observation_ledger(observations + [repeated])) == 46
    with pytest.raises(ValueError, match="Duplicate observation"):
        audit.observation_ledger(observations + [observations[0]])
    repeated["unique_run"] = "OTHER_1"
    with pytest.raises(ValueError, match="Attempt identity changed"):
        audit.observation_ledger(observations + [repeated])


def test_retries_link_cancelled_original_without_replacing_history(verified):
    result, _ = verified
    originals = {r["run"]: r for r in result["original_attempt_rows"]}
    latest = {r["run"]: r for r in result["runs"]}
    for link in result["retry_links"]:
        original = originals[link["unique_run"]]
        assert original["status"] == "CANCELLED_OPERATIONAL"
        assert original["raw_hashes"] == link["original_raw_hashes"]
        assert original["array_index"] == link["original_array_index"]
        assert latest[link["unique_run"]]["accepted_attempt_id"] == link["attempt_id"]
    gry = [r for r in result["attempt_ledger"] if r["unique_run"] == "GRYUVYIMDGRRLN-UHFFFAOYSA-N_3"]
    assert len(gry) == 1 and len(gry[0]["observation_ids"]) == 2


def test_original_new_seven_are_submitted_outside_science_snapshot(verified):
    result, _ = verified
    execution = result["global_execution"]
    assert execution["submitted_unique_starts"] == 42 and execution["submitted_attempts"] == 53
    assert execution["unsubmitted_unique_starts"] == 0 and execution["final7_job_id"] == "5105500"
    outside = execution["outside_this_scientific_snapshot_submitted_runs"]
    assert len(outside) == 7 and not set(outside) & {r["run"] for r in result["runs"]}


def test_prior_twenty_seven_starts_thirteen_labels_and_baseline_preserved(verified):
    result, output = verified
    prior = json.loads((ROOT / audit.PRIOR / "acceptance.json").read_bytes())
    assert set(prior["cumulative_accepted_runs"]) <= set(result["cumulative_accepted_runs"])
    assert result["retained_previous_accepted_all_runs"] == prior["cumulative_accepted_runs"]
    assert result["candidate_accepted_starts"] == len(result["cumulative_accepted_runs"]) == 40
    assert result["candidate_unique_minima"] == len(result["independent_representatives"]) == 34
    assert result["salt_count"] == len(result["feature_rows"]) == 14
    assert result["feature_rows"][:4] == prior["feature_rows"][:4]
    assert result["independent_representatives"][:12] == prior["independent_representatives"][:12]
    formal = {r["measurement_id"]: r for r in result["formal_labels"]}
    assert all(formal[r["measurement_id"]] == r for r in prior["formal_labels"])
    assert (output / "baseline_labels.csv").read_bytes() == (ROOT / audit.PRIOR / "baseline_labels.csv").read_bytes()
    changed = {r["inchikey"] for r in prior["feature_rows"]
               if r != next(f for f in result["feature_rows"] if f["inchikey"] == r["inchikey"])}
    assert changed == {"OOKUTCYPKPJYFV-UHFFFAOYSA-N"}


def test_threshold_sensitive_hq_all_withheld_and_jwfp_prior_exact(verified):
    result, _ = verified
    prior = json.loads((ROOT / audit.PRIOR / "acceptance.json").read_bytes())
    hq = "HQWOEDCLDNFWEV-UHFFFAOYSA-M"
    rows = [r for r in result["runs"] if r["inchikey"] == hq]
    assert len(rows) == 3
    assert all(r["status"] == "WITHHELD_THRESHOLD_SENSITIVE" and r["local_all_gates_pass"]
               and not r["all_gates_pass"] and not r["gates"]["clustering"] for r in rows)
    assert not any(r["inchikey"] == hq for r in result["feature_rows"] + result["gas_admitted_labels"] + result["formal_labels"])
    jw = "JWFPQAXAGSAKRF-UHFFFAOYSA-N"
    assert next(r for r in result["feature_rows"] if r["inchikey"] == jw) == next(r for r in prior["feature_rows"] if r["inchikey"] == jw)
    assert result["representative_sources"][jw] == prior["representative_sources"][jw]
    assert [r for r in result["a5_geometry"]["new_rows"] if r["inchikey"] == jw] == [r for r in prior["a5_geometry"]["new_rows"] if r["inchikey"] == jw]
    assert len([r for r in result["runs"] if r["status"] == "WITHHELD_THRESHOLD_SENSITIVE"]) == 5
    for row in result["feature_rows"]:
        if row["n_unique_minima"] == 1:
            assert row["A3_dipole_sigma"] == row["A3_S_mu"] == row["A3_alpha_sigma"] == ""
            assert not row["formal_common7arm_eligible"]


def test_soft_negative_gry_frequency_retains_all_ten_gates(verified):
    result, _ = verified
    row = next(r for r in result["runs"] if r["run"] == "GRYUVYIMDGRRLN-UHFFFAOYSA-N_3")
    assert row["status"] == "EXCLUDED" and not row["all_gates_pass"]
    assert len(row["gates"]) == 10 and not row["gates"]["frequency"]
    assert row["frequency"]["minimum_vibrational_cm_inverse"] == -9.54
    assert row["run"] not in result["cumulative_accepted_runs"]


@pytest.mark.parametrize("key,population,minima", [
    ("GSGLHYXFTXGIAQ-UHFFFAOYSA-M",3,3), ("OOKUTCYPKPJYFV-UHFFFAOYSA-N",3,2),
    ("QRCRANRUHQKZME-UHFFFAOYSA-N",3,2), ("SIXHYMZEOJSYQH-UHFFFAOYSA-M",3,3),
    ("VCAIYEJBOWHUGP-UHFFFAOYSA-N",2,2),
])
def test_stable_new_groups_recompute_all_descriptors_tensor_a5(verified,key,population,minima):
    result, _ = verified
    feature = next(r for r in result["feature_rows"] if r["inchikey"] == key)
    group = [v for v in result["local_gate_pass_values"] if v["inchikey"] == key]
    selected = [v for v in result["independent_representatives"] if v["inchikey"] == key]
    assert len(group) == population and len(selected) == minima
    assert feature["n_accepted_starts"] == population and feature["n_unique_minima"] == minima
    assert len({json.dumps(v) for v in result["clustering_sensitivity_A"][key].values()}) == 1
    assert all(feature[k] == v for k,v in audit.science.descriptors(selected).items())
    lowest = min(selected,key=lambda v:(v["energy_hartree"],v["run"]))
    assert all(feature[k] == v for k,v in lowest["tensor"].items())
    assert feature["A2_selected_run"] == lowest["run"]
    molecule = audit.old.geometry.Chem.AddHs(audit.old.geometry.Chem.MolFromSmiles(next(
        j["original_chemistry_reference"]["smiles"] for batch,stage,_,_ in audit.SNAPSHOTS
        for j in json.loads((ROOT/audit.BASE/(stage+"_inputs/manifest.json")).read_bytes())["jobs"] if j["inchikey"] == key)))
    points=audit.old.geometry.read_xyz(Path(lowest["native_xyz"]).read_text()).points
    described=audit.old.describe(molecule,points,ROOT/"outputs/b773_corrected_transfer/a5_definition_20261207")
    assert all(feature[k] == described[k] for k in ("A5_COM_A","A5_nearest_contact_A","A5_hbond_proxy_count"))


@pytest.mark.parametrize("kind", ["prior","old_hessian","new_hessian","swapped_hessian","native","input","reference","report","receipt","accounting","remotechecksum","helper","final7receipt","missing_hessian"])
def test_integrity_drift_fails_before_output(tmp_path,monkeypatch,kind):
    recovery=ROOT/audit.RECOVERY
    target={
        "prior":ROOT/audit.PRIOR/"acceptance.json",
        "old_hessian":ROOT/audit.BASE/"historical_cancellation_recovery_20261212/snapshot_after_retry_v1/chunk2/raw/KLTUZFZUYLXTFF-UHFFFAOYSA-N_3/job.hess",
        "new_hessian":recovery/"retrybatch1/raw/GSGLHYXFTXGIAQ-UHFFFAOYSA-M_1/job.hess",
        "swapped_hessian":recovery/"retrybatch1/raw/GSGLHYXFTXGIAQ-UHFFFAOYSA-M_1/job.hess",
        "missing_hessian":recovery/"retrybatch1/raw/GSGLHYXFTXGIAQ-UHFFFAOYSA-M_1/job.hess",
        "native":recovery/"retrychunk2/raw/OOKUTCYPKPJYFV-UHFFFAOYSA-N_2/job.xyz",
        "input":ROOT/audit.BASE/"historical_cancellation_recovery_20261212/retrychunk2_inputs/OOKUTCYPKPJYFV-UHFFFAOYSA-N_2/job.inp",
        "reference":ROOT/audit.BASE/"historical_cancellation_recovery_20261212/retrychunk2_inputs/original_reference/OOKUTCYPKPJYFV-UHFFFAOYSA-N/geom.xyz",
        "report":recovery/"retrychunk2/report.json", "receipt":recovery/"retrychunk2/receipt.json",
        "accounting":recovery/"retrychunk2/accounting.txt", "remotechecksum":recovery/"retrychunk2/remote_inputs.sha256",
        "helper":ROOT/"scripts/b772_multiconformer_orca/audit_historical_recovery.py", "final7receipt":ROOT/audit.FINAL_RECEIPT}[kind].resolve()
    original=Path.read_bytes
    def changed(path):
        if path.resolve() == target:
            if kind == "missing_hessian":
                raise FileNotFoundError(str(path))
            if kind == "swapped_hessian":
                return original(recovery/"retrybatch1/raw/GSGLHYXFTXGIAQ-UHFFFAOYSA-M_2/job.hess")
            return original(path)+b"tamper"
        return original(path)
    monkeypatch.setattr(Path,"read_bytes",changed)
    output=tmp_path/"bad"
    with pytest.raises(FileNotFoundError if kind == "missing_hessian" else ValueError):
        audit.build(ROOT,output)
    assert not output.exists()


@pytest.mark.parametrize("field",["unique_run","new_array_index","original_array_index","original_job_id","original_raw_hashes","original_scheduler_state","original_exit_code","original_remote_directory"])
def test_retry_mapping_fields_independently_fail_closed(field):
    prior=json.loads((ROOT/audit.PRIOR/"acceptance.json").read_bytes())
    rows={r["run"]:r for r in prior["runs"]}
    retry=json.loads((ROOT/audit.BASE/"historical_cancellation_recovery_20261212/retrybatch1_inputs/manifest.json").read_bytes())["jobs"][0]
    original_manifest=json.loads((ROOT/audit.BASE/"historical_expansion_20261210_batch1_inputs/manifest.json").read_bytes())
    originals={j["run"]:j for j in original_manifest["jobs"]}
    receipt=json.loads((ROOT/audit.BASE/"historical_expansion_20261210_batch1_submission.json").read_bytes())
    receipts={run:receipt for run in originals}
    audit.bind_retry(retry,1,rows,originals,receipts)
    retry=copy.deepcopy(retry)
    retry["retry_of"][field]={} if field == "original_raw_hashes" else "tamper"
    with pytest.raises(ValueError):
        audit.bind_retry(retry,1,rows,originals,receipts)


def test_failed_new_scientific_gate_excludes_instead_of_admitting(tmp_path,monkeypatch):
    original=audit.terminal_result
    def failed(folder,*args):
        result,value=original(folder,*args)
        if folder.name == "SIXHYMZEOJSYQH-UHFFFAOYSA-M_3":
            result["gates"]["hessian_geometry"]=False
            result.update(status="EXCLUDED",all_gates_pass=False,reasons=["hessian_geometry"])
            return result,None
        return result,value
    monkeypatch.setattr(audit,"terminal_result",failed)
    result=audit.build(ROOT,tmp_path/"candidate")
    run="SIXHYMZEOJSYQH-UHFFFAOYSA-M_3"
    assert run not in result["cumulative_accepted_runs"]
    assert len(result["runs"]) == 35 and result["attempt_denominator"] == 46
    assert next(r for r in result["runs"] if r["run"] == run)["status"] == "EXCLUDED"


def test_immutable_output_rejected_before_any_source_read(tmp_path,monkeypatch):
    def forbidden(_):
        raise AssertionError("must reject existing output first")
    monkeypatch.setattr(Path,"read_bytes",forbidden)
    with pytest.raises(ValueError,match="new immutable"):
        audit.build(ROOT,tmp_path)


def test_each_saved_source_pin_matches_current_bytes(verified):
    result,_=verified
    assert all(hashlib.sha256(Path(p).read_bytes()).hexdigest() == h for p,h in result["source_hashes"].items())


def test_two_qualified_attempts_same_unique_run_rejected_without_energy_selection():
    values = {"same_1": {"run": "same_1", "energy_hartree": -1.0}}
    with pytest.raises(ValueError, match="Two qualified attempts"):
        audit.merge_value(values, "same_1", "same", {"energy_hartree": -99.0})
    assert values["same_1"]["energy_hartree"] == -1.0


def test_every_new_terminal_pass_has_all_ten_frozen_gates(verified):
    result, _ = verified
    passed = [r for r in result["new_terminal_results"] if r["all_gates_pass"]]
    assert len(passed) == 16
    assert all(len(r["gates"]) == 10 and all(v is True for v in r["gates"].values()) for r in passed)


def test_observation_job_index_and_report_identity_must_bind(verified):
    result, _ = verified
    for field in ("job_id", "array_index", "observation_id"):
        observation = copy.deepcopy(result["observations"][0])
        observation[field] = "tamper"
        with pytest.raises(ValueError, match="Observation identity binding"):
            audit.observation_ledger([observation])
