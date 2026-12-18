"""Incremental observations preserve history and recompute affected gas groups."""
import copy
import hashlib
import json
import sys
from pathlib import Path

import pytest

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
sys.path.insert(0, str(ROOT / "scripts/b772_multiconformer_orca"))
import audit_historical_attempt_acceptance_20261214 as audit


@pytest.fixture(scope="module")
def verified(tmp_path_factory):
    output=tmp_path_factory.mktemp("dec14")/"candidate"
    return audit.build(ROOT,output),output


def prior():
    return json.loads((ROOT/audit.PRIOR/"acceptance.json").read_bytes())


def test_snapshot_covers_all_forty_two_unique_starts(verified):
    result,_=verified
    assert (result["unique_start_denominator"],result["attempt_denominator"],result["observation_denominator"]) == (42,53,73)
    assert len(result["runs"]) == len({r["run"] for r in result["runs"]}) == 42
    assert len(result["attempt_ledger"]) == len({a["attempt_id"] for a in result["attempt_ledger"]}) == 53
    assert result["raw_files_verified"] == 45
    assert sum(b["local_input_files_verified"] for b in result["new_snapshot_batches"]) == 30
    assert sum(b["remote_input_files_verified"] for b in result["new_snapshot_batches"]) == 30
    assert len(result["new_snapshot_batches"]) == 3
    assert sum(b["denominator"] for b in result["new_snapshot_batches"]) == 15
    assert result["statuses"] == {"LOCAL_GATES_PASS":29,"EXCLUDED":2,"WITHHELD_THRESHOLD_SENSITIVE":5,"AWAITING_TERMINAL_JOB":6}
    assert sum(r["scheduler_state"] == "RUNNING" for r in result["runs"] if r["status"] == "AWAITING_TERMINAL_JOB") == 2
    assert sum(r["scheduler_state"] == "PENDING" for r in result["runs"] if r["status"] == "AWAITING_TERMINAL_JOB") == 4


def test_preserved_history_and_latest_attempt_observation_consistency(verified):
    result,_=verified
    old=prior()
    assert result["observations"][:58] == old["observations"]
    assert result["original_attempt_rows"] == old["original_attempt_rows"]
    assert result["retry_links"] == old["retry_links"]
    assert sum(r["status"] == "CANCELLED_OPERATIONAL" for r in result["original_attempt_rows"]) == 11
    assert {a["attempt_id"] for a in old["attempt_ledger"]} <= {a["attempt_id"] for a in result["attempt_ledger"]}
    for attempt in result["attempt_ledger"]:
        latest=[o for o in result["observations"] if o["attempt_id"]==attempt["attempt_id"]][-1]
        assert attempt["latest_result"] == latest["result"]
    assert result["attempt_ledger"] == audit.chronology(result["observations"])


def test_reviewed_values_and_native_source_paths_not_duplicated_by_observation(verified):
    result,_=verified
    old=prior()
    old_values={v["run"]:v for v in old["local_gate_pass_values"]}
    values={v["run"]:v for v in result["local_gate_pass_values"]}
    assert len(values)==len(result["local_gate_pass_values"])
    assert all(values[run] == value for run,value in old_values.items())
    assert len(result["new_terminal_results"]) == result["new_terminal_count"] == 4
    assert all(r["all_gates_pass"] and len(r["gates"])==10 and all(r["gates"].values()) for r in result["new_terminal_results"])
    assert {r["run"] for r in result["new_terminal_results"]} == {
        "UCCKRVYTJPMHRO-UHFFFAOYSA-N_1","UCCKRVYTJPMHRO-UHFFFAOYSA-N_2","UCCKRVYTJPMHRO-UHFFFAOYSA-N_3","VCAIYEJBOWHUGP-UHFFFAOYSA-N_3"}


def test_all_previous_acceptance_labels_and_unaffected_features_preserved(verified):
    result,output=verified
    old=prior()
    assert set(old["cumulative_accepted_runs"]) <= set(result["cumulative_accepted_runs"])
    assert len(result["cumulative_accepted_runs"]) == result["candidate_accepted_starts"] == 44
    assert result["candidate_unique_minima"] == len(result["independent_representatives"]) == 38
    assert result["salt_count"] == len(result["feature_rows"]) == 15
    assert result["feature_rows"][:4] == old["feature_rows"][:4]
    lookup={r["inchikey"]:r for r in result["feature_rows"]}
    assert all(lookup[r["inchikey"]]==r for r in old["feature_rows"] if r["inchikey"]!="VCAIYEJBOWHUGP-UHFFFAOYSA-N")
    formal={r["measurement_id"]:r for r in result["formal_labels"]}
    assert all(formal[r["measurement_id"]]==r for r in old["formal_labels"])
    assert len(formal)==19 and len({r["inchikey"] for r in formal.values()})==14
    assert set(formal)-{r["measurement_id"] for r in old["formal_labels"]} == {"huang2011-t1-20"}
    assert (output/"baseline_labels.csv").read_bytes()==(ROOT/audit.PRIOR/"baseline_labels.csv").read_bytes()


def test_withheld_and_soft_mode_scientific_failures_remain_exact(verified):
    result,_=verified
    old=prior()
    latest={r["run"]:r for r in result["runs"]}
    for row in old["runs"]:
        if row["status"] in {"WITHHELD_THRESHOLD_SENSITIVE","EXCLUDED"}:
            assert latest[row["run"]]==row
    for key in ("HQWOEDCLDNFWEV-UHFFFAOYSA-M","JWFPQAXAGSAKRF-UHFFFAOYSA-N"):
        assert result["clustering_sensitivity_A"][key] == old["clustering_sensitivity_A"][key]
    assert not any(r["inchikey"]=="HQWOEDCLDNFWEV-UHFFFAOYSA-M" for r in result["feature_rows"])


@pytest.mark.parametrize("key",["UCCKRVYTJPMHRO-UHFFFAOYSA-N","VCAIYEJBOWHUGP-UHFFFAOYSA-N"])
def test_affected_groups_recompute_all_clusters_descriptors_tensor_a5(verified,key):
    result,_=verified
    group=sorted((v for v in result["local_gate_pass_values"] if v["inchikey"]==key),key=lambda v:v["run"])
    selected=[v for v in result["independent_representatives"] if v["inchikey"]==key]
    feature=next(r for r in result["feature_rows"] if r["inchikey"]==key)
    assert len(group)==len(selected)==3
    manifest=json.loads((ROOT/audit.BASE/"historical_expansion_20261213_final7_inputs/manifest.json").read_bytes())
    if key.startswith("UCC"):
        manifest=json.loads((ROOT/audit.BASE/"historical_expansion_20261212_chunk4_inputs/manifest.json").read_bytes())
    smiles=next(j["original_chemistry_reference"]["smiles"] for j in manifest["jobs"] if j["inchikey"]==key)
    mol=audit.old.geometry.Chem.AddHs(audit.old.geometry.Chem.MolFromSmiles(smiles))
    points={v["run"]:audit.old.geometry.read_xyz(Path(v["native_xyz"]).read_text()).points for v in group}
    comparisons,partitions,stable=audit.science.cluster_analysis(group,mol,points)
    assert stable and partitions==result["clustering_sensitivity_A"][key]
    assert all(len(p)==3 and all(len(c)==1 for c in p) for p in partitions.values())
    assert [{"inchikey":key,**r} for r in comparisons]==[r for r in result["symmetry_aware_comparisons"] if r["inchikey"]==key]
    assert all(feature[k]==v for k,v in audit.science.descriptors(selected).items())
    lowest=min(selected,key=lambda v:(v["energy_hartree"],v["run"]))
    assert feature["A2_selected_run"]==lowest["run"]
    assert all(feature[k]==v for k,v in lowest["tensor"].items())
    described=audit.old.describe(mol,points[lowest["run"]],ROOT/"outputs/b773_corrected_transfer/a5_definition_20261207")
    assert all(feature[k]==described[k] for k in ("A5_COM_A","A5_nearest_contact_A","A5_hbond_proxy_count"))
    assert lowest["run"]==key+("_2" if key.startswith("UCC") else "_1")


def test_time_reversal_and_duplicate_observations_fail_closed(verified):
    result,_=verified
    backwards=copy.deepcopy(result["observations"])
    backwards[-1]["checked_at"]="2000-01-01T00:00:00+08:00"
    # Last final7 attempt is newly observed; append an older observation of the same attempt.
    older=copy.deepcopy(backwards[-1]);older["report_sha256"]="older";older["observation_id"]="older:"+older["attempt_id"]
    with pytest.raises(ValueError,match="time reversed"):
        audit.chronology(result["observations"]+[older])
    with pytest.raises(ValueError,match="Duplicate observation"):
        audit.chronology(result["observations"]+[result["observations"][-1]])


@pytest.mark.parametrize("kind",["state","exit","attempt","raw"])
def test_repeated_success_requires_same_qualified_attempt_and_scheduler(kind):
    run="TEST_1"
    result={"status":"LOCAL_GATES_PASS","raw_hashes":{"job.out":"same"}}
    record={"scheduler_state":"COMPLETED","exit_code":"0:0","output_sha256":{"job.out":"same"}}
    attempt_id="123_1"
    if kind=="state":record["scheduler_state"]="FAILED"
    if kind=="exit":record["exit_code"]="1:0"
    if kind=="attempt":attempt_id="124_1"
    if kind=="raw":record["output_sha256"]["job.out"]="different"
    with pytest.raises(ValueError):
        audit.completed_result(run,"TEST",1,"batch",record,None,None,None,None,{run:result},{run:{}},attempt_id,
            [{"attempt_id":"123_1","unique_run":run,"latest_result":{"all_gates_pass":True}}])


@pytest.mark.parametrize("kind",["priorreview","priorpackage","oldhessian","newhessian","native","input","reference","receipt","report","accounting","remoteinputs","completedregistry","helper","missinghessian"])
def test_integrity_drift_fails_before_any_output(tmp_path,monkeypatch,kind):
    rec=ROOT/audit.RECOVERY
    target={
      "priorreview":ROOT/audit.PRIOR.parent/"independent_review.json",
      "priorpackage":ROOT/audit.PRIOR/"acceptance.json",
      "oldhessian":ROOT/audit.BASE/"historical_recovery_20261213_1645/retrybatch1/raw/GSGLHYXFTXGIAQ-UHFFFAOYSA-M_1/job.hess",
      "newhessian":rec/"chunk3/raw/UCCKRVYTJPMHRO-UHFFFAOYSA-N_1/job.hess",
      "missinghessian":rec/"chunk3/raw/UCCKRVYTJPMHRO-UHFFFAOYSA-N_1/job.hess",
      "native":rec/"final7/raw/VCAIYEJBOWHUGP-UHFFFAOYSA-N_3/job.xyz",
      "input":ROOT/audit.BASE/"historical_expansion_20261213_final7_inputs/VCAIYEJBOWHUGP-UHFFFAOYSA-N_3/job.inp",
      "reference":ROOT/audit.BASE/"historical_expansion_20261213_final7_inputs/original_reference/VCAIYEJBOWHUGP-UHFFFAOYSA-N/geom.xyz",
      "receipt":rec/"final7/receipt.json","report":rec/"final7/report.json","accounting":rec/"final7/accounting.txt",
      "remoteinputs":rec/"final7/remote_inputs.sha256","completedregistry":rec/"ARTIFACT_SHA256_completed.json",
      "helper":ROOT/"scripts/b772_multiconformer_orca/audit_historical_attempt_acceptance_20261213.py"}[kind].resolve()
    original=Path.read_bytes
    def changed(path):
        if path.resolve()==target:
            if kind=="missinghessian":raise FileNotFoundError(str(path))
            return original(path)+b"tamper"
        return original(path)
    monkeypatch.setattr(Path,"read_bytes",changed)
    output=tmp_path/"candidate"
    with pytest.raises(FileNotFoundError if kind=="missinghessian" else ValueError):audit.build(ROOT,output)
    assert not output.exists()


def test_existing_output_immutable(tmp_path,monkeypatch):
    monkeypatch.setattr(Path,"read_bytes",lambda p: (_ for _ in ()).throw(AssertionError("must reject existing output first")))
    with pytest.raises(ValueError,match="new immutable"):audit.build(ROOT,tmp_path)


def test_each_final_source_pin_matches_exact_current_bytes(verified):
    result,_=verified
    assert all(hashlib.sha256(Path(p).read_bytes()).hexdigest()==h for p,h in result["source_hashes"].items())
