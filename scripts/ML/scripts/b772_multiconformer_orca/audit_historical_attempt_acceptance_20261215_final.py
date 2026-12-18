"""Append the final fixed December15 observations to a reviewed scientific history."""
import argparse
import copy
import hashlib
import json
import re
from collections import Counter
from datetime import datetime
from pathlib import Path

import audit_historical_attempt_acceptance_20261213 as previous

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
BASE = previous.BASE
PRIOR = BASE / "historical_attempt_acceptance_20261214_refresh_v1/candidate_v1"
RECOVERY = BASE / "historical_recovery_20261215_0126"
REVIEW_SHA = "5618f6434c7d4967449c7f3aec42ec802ea3445cadb46bcc4c3b7e4b469ce065"
REGISTRY_SHA = "3758ab5871dcb8789a672e30bf7a8c2776cfff22418326978dd88e5c8f5ceebc"
SNAPSHOTS = (
    ("final7", "historical_expansion_20261213_final7", "5105500", 7),
)
science = previous.science
old = previous.old
require = previous.require
terminal_result = previous.terminal_result


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def chronology(observations):
    times = {}
    for row in observations:
        stamp = datetime.fromisoformat(row["checked_at"])
        require(stamp.tzinfo is not None, "Observation timestamp has no timezone")
        attempt = row["attempt_id"]
        require(attempt not in times or stamp >= times[attempt], "Observation time reversed")
        times[attempt] = stamp
    return previous.observation_ledger(observations)


def completed_result(run, key, index, batch, record, folder, original, molecule, read, latest, values, attempt_id, prior_attempts):
    """Repeat terminal observations preserve the reviewed native source and value."""
    if run in latest and latest[run]["status"] == "LOCAL_GATES_PASS":
        qualified = [a for a in prior_attempts if a["unique_run"] == run and a["latest_result"]["all_gates_pass"]]
        require(len(qualified) == 1 and qualified[0]["attempt_id"] == attempt_id,
                "Different qualified attempt for reviewed unique run")
        require(record["scheduler_state"] == "COMPLETED" and record["exit_code"] == "0:0",
                "Reviewed terminal scheduler state changed")
        require(record["output_sha256"] == latest[run]["raw_hashes"], "Reviewed terminal raw changed")
        require(run in values, "Reviewed success missing unique value")
        return copy.deepcopy(latest[run]), False
    audited, value = terminal_result(folder, original, molecule, record, read)
    result = {"run": run, "inchikey": key, "array_index": index, "batch": batch,
              "scheduler_state": record["scheduler_state"], "exit_code": record["exit_code"], **audited}
    if value is not None:
        previous.merge_value(values, run, key, value)
    return result, True


def build(root, output):
    root, output = Path(root), Path(output)
    require(not output.exists(), "Output must be a new immutable package")
    sources = {}

    def read(path, expected=None):
        path = Path(path).resolve()
        raw = path.read_bytes()
        sha = digest(raw)
        require(expected is None or sha == expected, f"Source hash mismatch: {path}")
        require(str(path) not in sources or sources[str(path)] == sha, "Source changed during build")
        sources[str(path)] = sha
        return raw

    read(Path(__file__))
    review = json.loads(read(root / PRIOR.parent / "independent_review.json", REVIEW_SHA))
    require(review["verdict"] == "NO_CRITICAL_OR_IMPORTANT_FINDINGS"
            and review["package_status"] == "LOCAL_BATCH_ACCEPTANCE_REVIEWED"
            and review["canonical_candidate"] == "candidate_v1", "Reviewed prior admission missing")
    for path, sha in review["code_hashes"].items():
        read(root / path, sha)
    for name, sha in review["package_hashes"].items():
        read(root / PRIOR / name, sha)
    prior = json.loads(read(root / PRIOR / "acceptance.json", review["package_hashes"]["acceptance.json"]))
    baseline_labels = read(root / PRIOR / "baseline_labels.csv", review["package_hashes"]["baseline_labels.csv"])
    for path, sha in prior["source_hashes"].items():
        read(path, sha)
    require((prior["candidate_accepted_starts"], prior["candidate_unique_minima"], prior["salt_count"])
            == (45, 39, 16), "Reviewed45/39/16 baseline differs")
    require((prior["unique_start_denominator"], prior["attempt_denominator"], prior["observation_denominator"])
            == (42, 53, 80), "Reviewed identity denominator differs")
    observations = copy.deepcopy(prior["observations"])
    require(chronology(observations) == prior["attempt_ledger"], "Prior attempt ledger differs from observations")
    latest = {r["run"]: copy.deepcopy(r) for r in prior["runs"]}
    values = {v["run"]: copy.deepcopy(v) for v in prior["local_gate_pass_values"]}
    require(len(values) == len(prior["local_gate_pass_values"]), "Prior unique values repeated")
    registry = json.loads(read(root / RECOVERY / "ARTIFACT_SHA256_completed.json", REGISTRY_SHA))
    for name, sha in registry["files"].items():
        read(root / RECOVERY / name, sha)
    original_graphs = {j["inchikey"]: j for j in json.loads(read(root / old.geometry.PACKAGE / "manifest.json"))["jobs"]}
    new_terminal, batches, affected, molecules, raw_count = [], [], set(), {}, 0
    seen_attempts = set()
    for batch, stage_name, job_id, count in SNAPSHOTS:
        recovery = root / RECOVERY / batch
        receipt_raw = read(root / BASE / (stage_name + "_submission.json"))
        require(read(recovery / "receipt.json") == receipt_raw, "Archived receipt differs")
        receipt = json.loads(receipt_raw)
        inputs = root / BASE / (stage_name + "_inputs")
        manifest_raw = read(inputs / "manifest.json", receipt["manifest_sha256"])
        require(read(recovery / "input_manifest.json") == manifest_raw, "Archived manifest differs")
        manifest = json.loads(manifest_raw)
        for path, sha in manifest["source_hashes"].items():
            read(path, sha)
        report_raw = read(recovery / "report.json")
        report, report_sha = json.loads(report_raw), digest(report_raw)
        for path, sha in report["collector_source_hashes"].items():
            read(path, sha)
        jobs = manifest["jobs"]
        names = [j["run"] for j in jobs]
        require(len(jobs) == len(set(names)) == count == report["denominator"] == receipt["count"], "Snapshot denominator differs")
        require(receipt["job_id"] == report["job_id"] == job_id
                and receipt["array_index"] == {str(i): n for i, n in enumerate(names, 1)}, "Receipt array mapping differs")
        require(report["remote_manifest_verified"] is True and report["manifest_sha256"] == receipt["manifest_sha256"]
                and report["local_input_files_verified"] == report["remote_input_files_verified"] == count * 2,
                "Snapshot input binding differs")
        expected_remote = {receipt["remote_directory"] + "/manifest.json": receipt["manifest_sha256"]}
        for job in jobs:
            for name, field in (("geom.xyz", "geometry_sha256"), ("job.inp", "input_sha256")):
                expected_remote[receipt["remote_directory"] + "/" + job["run"] + "/" + name] = job[field]
        pairs = [r.split(None, 1) for r in read(recovery / "remote_inputs.sha256").decode().splitlines() if r.strip()]
        require(all(len(r) == 2 for r in pairs) and len(pairs) == len(expected_remote)
                and {r[1]: r[0] for r in pairs} == expected_remote, "Remote checksum binding differs")
        states = science.array_states(read(recovery / "accounting.txt").decode(), job_id, count)
        records = {r["run"]: r for r in report["runs"]}
        require(set(states) == {str(i) for i in range(1, count + 1)}
                and len(records) == len(report["runs"]) == count and set(records) == set(names), "Incomplete scheduler/records")
        for index, job in enumerate(jobs, 1):
            run, key = job["run"], job["inchikey"]
            attempt_id = f"{job_id}_{index}"
            require(attempt_id not in seen_attempts, "Repeated fresh attempt observation")
            seen_attempts.add(attempt_id)
            require(run == f"{key}_{job['orientation']}" and re.fullmatch(r"[A-Z0-9-]+_[123]", run), "Run identity differs")
            record = records[run]
            require(record["inchikey"] == key and record["array_index"] == index
                    and states[str(index)] == [record["scheduler_state"], record["exit_code"]]
                    and record["scheduler_base_state"] == science.base_state(record["scheduler_state"]), "Scheduler identity differs")
            payloads = {name: read(inputs / run / name, job[field])
                        for name, field in (("geom.xyz", "geometry_sha256"), ("job.inp", "input_sha256"))}
            require(payloads["job.inp"] == science.SPEC, "Electronic input differs")
            ref = job["original_chemistry_reference"]
            require(ref["smiles"] == original_graphs[key]["smiles"]
                    and manifest["source_hashes"].get(str(Path(ref["source_path"]).resolve())) == ref["geometry_sha256"],
                    "Original reference binding differs")
            original_raw = read(ref["source_path"], ref["geometry_sha256"])
            require(read(inputs / ref["local_copy"], ref["geometry_sha256"]) == original_raw, "Original reference copy differs")
            original = old.geometry.read_xyz(original_raw.decode())
            molecule = old.geometry.Chem.AddHs(old.geometry.Chem.MolFromSmiles(ref["smiles"]))
            require(old.geometry.Chem.MolToInchiKey(old.geometry.Chem.RemoveHs(molecule)) == key
                    and original.symbols == old.geometry.read_xyz(payloads["geom.xyz"].decode()).symbols
                    == tuple(a.GetSymbol() for a in molecule.GetAtoms()), "Chemical identity/order differs")
            molecules[key] = molecule
            if record["status"] == "AWAITING_TERMINAL_JOB":
                require(science.base_state(record["scheduler_state"]) in {"RUNNING", "PENDING", "CONFIGURING", "COMPLETING"}
                        and not record.get("output_sha256"), "Nonterminal evidence differs")
                result = {"run": run, "inchikey": key, "array_index": index, "batch": batch,
                          "status": "AWAITING_TERMINAL_JOB", "all_gates_pass": False, "reasons": ["AWAITING_TERMINAL_JOB"],
                          "scheduler_state": record["scheduler_state"], "exit_code": record["exit_code"]}
                require(run not in values, "Qualified unique start became nonterminal")
            else:
                require(record["remote_inputs_match_manifest"] is True
                        and record["output_sha256"] == record["remote_sha256"], "Remote raw binding differs")
                require(set(record["output_sha256"]) <= {"geom.xyz", "job.inp", "job.out", "job.hess", "job.xyz"}, "Unexpected raw file")
                folder = recovery / "raw" / run
                for name, sha in record["output_sha256"].items():
                    raw = read(folder / name, sha)
                    require(name not in payloads or raw == payloads[name], "Recovered input differs")
                    raw_count += 1
                result, is_new = completed_result(run, key, index, batch, record, folder, original, molecule, read, latest, values, attempt_id, prior["attempt_ledger"])
                if is_new:
                    new_terminal.append(copy.deepcopy(result))
                    affected.add(key)
            observations.append({"observation_id": report_sha + ":" + attempt_id, "report_sha256": report_sha,
                "checked_at": report["checked_at"], "attempt_id": attempt_id, "job_id": job_id,
                "array_index": index, "unique_run": run, "retry_of": None, "result": copy.deepcopy(result)})
            latest[run] = copy.deepcopy(result)
        batches.append({"batch": batch, "job_id": job_id, "denominator": count, "report_sha256": report_sha,
                        "checked_at": report["checked_at"], "local_input_files_verified": count * 2, "remote_input_files_verified": count * 2})
    attempts = chronology(observations)
    order = manifest["all_stageB_run_order"]
    require(len(order) == len(set(order)) == 42 and set(order) == set(latest), "Fixed42 unique scope differs")
    require(len(attempts) == len(prior["attempt_ledger"]) + len(prior["global_execution"]["outside_this_scientific_snapshot_submitted_runs"]), "Attempt denominator differs")
    require({r["unique_run"] for r in attempts} == set(latest), "Attempt unique scope differs")
    require(observations[:len(prior["observations"])] == prior["observations"], "Prior observations changed")
    # Only groups with newly evaluated scientific results are reconstructed.
    features = [copy.deepcopy(r) for r in prior["feature_rows"] if r["inchikey"] not in affected]
    independent = [copy.deepcopy(v) for v in prior["independent_representatives"] if v["inchikey"] not in affected]
    reps = {k: copy.deepcopy(v) for k, v in prior["representative_sources"].items() if k not in affected}
    a5_rows = [copy.deepcopy(r) for r in prior["a5_geometry"]["new_rows"] if r["inchikey"] not in affected]
    sensitivity = copy.deepcopy(prior["clustering_sensitivity_A"])
    comparisons = [copy.deepcopy(r) for r in prior["symmetry_aware_comparisons"] if r["inchikey"] not in affected]
    dispositions = [copy.deepcopy(r) for r in prior["clustering_dispositions"] if r["inchikey"] not in affected]
    prior_accepted = set(prior["cumulative_accepted_runs"])
    withheld = {r["run"] for r in prior["runs"] if r["status"] == "WITHHELD_THRESHOLD_SENSITIVE"}
    definition = root / "outputs/b773_corrected_transfer/a5_definition_20261207"
    for key in sorted(affected):
        group = sorted((v for v in values.values() if v["inchikey"] == key), key=lambda v: v["run"])
        if not group:
            continue
        points = {v["run"]: old.geometry.read_xyz(read(v["native_xyz"]).decode()).points for v in group}
        compared, grouped, stable = science.cluster_analysis(group, molecules[key], points)
        comparisons += [{"inchikey": key, **r} for r in compared]
        sensitivity[key] = grouped
        if not stable:
            retained = {v["run"] for v in group} & prior_accepted
            new = {v["run"] for v in group} - retained
            withheld.update(new)
            for run in retained | new:
                row = latest[run]
                row["local_gates"] = copy.deepcopy(row.get("local_gates", row["gates"]))
                row["local_all_gates_pass"] = True
                row["gates"] = {**row["local_gates"], "clustering": run in retained}
                row["all_gates_pass"] = run in retained
                if run in new:
                    row["status"] = "WITHHELD_THRESHOLD_SENSITIVE"
                    row["reasons"] = list(dict.fromkeys([*row["reasons"], "clustering"]))
            previous_feature = next((r for r in prior["feature_rows"] if r["inchikey"] == key), None)
            if previous_feature:
                features.append(copy.deepcopy(previous_feature))
                independent += [copy.deepcopy(v) for v in prior["independent_representatives"] if v["inchikey"] == key]
                reps[key] = copy.deepcopy(prior["representative_sources"][key])
                a5_rows += [copy.deepcopy(r) for r in prior["a5_geometry"]["new_rows"] if r["inchikey"] == key]
            dispositions.append({"inchikey": key, "status": "WITHHELD_THRESHOLD_SENSITIVE",
                                 "retained_reviewed_runs": sorted(retained), "withheld_new_runs": sorted(new),
                                 "prior_feature_preserved": previous_feature is not None})
            continue
        selected, checked_comp, checked_groups = science.distinct(group, molecules[key], points)
        require(compared == checked_comp and grouped == checked_groups, "Reviewed clustering helper differs")
        lowest = min(selected, key=lambda v: (v["energy_hartree"], v["run"]))
        a5 = old.describe(molecules[key], points[lowest["run"]], definition)
        features.append({"inchikey": key, "n_accepted_starts": len(group), "n_unique_minima": len(selected),
                         **science.descriptors(selected), **lowest["tensor"], "A4_trace_check": True,
                         **{k: a5[k] for k in ("A5_COM_A", "A5_nearest_contact_A", "A5_hbond_proxy_count")}})
        independent += selected
        reps[key] = {"log": lowest["log"], "native_xyz": lowest["native_xyz"]}
        a5_rows.append({"inchikey": key, "selected_run": lowest["run"], **a5})
    admitted = [v for v in values.values() if v["run"] not in withheld]
    accepted_runs = set(prior["baseline_accepted_runs"]) | {v["run"] for v in admitted}
    require(prior_accepted <= accepted_runs, "Reviewed accepted start lost")
    eligible, excluded = science.cohort(*(previous.csv_rows(read(p, sources[str(Path(p).resolve())]))
                                           for p in (science.LABELS, science.IDENT, science.LEDGER)))
    lookup = {r["inchikey"]: r for r in features}
    prior_labels = {r["measurement_id"]: r for r in prior["formal_labels"]}
    formal, gas, label_audit = [], [], []
    for row in eligible:
        clean = {k: v for k, v in row.items() if k != "features"}
        if row["measurement_id"] in prior_labels:
            old_label = prior_labels[row["measurement_id"]]
            require(all(clean[k] == old_label[k] for k in ("measurement_id", "value", "doi", "experiment_id", "team_id", "T_K", "inchikey")), "Prior label metadata changed")
            clean = copy.deepcopy(old_label)
        feature = lookup.get(row["inchikey"])
        reason = "NO_GAS_ADMITTED_MINIMUM" if feature is None else "SINGLE_MINIMUM_A3_UNIDENTIFIABLE" if feature["n_unique_minima"] < 2 else ""
        if feature and not reason and not feature.get("formal_common7arm_eligible", True):
            reason = "A3_DESCRIPTOR_UNIDENTIFIABLE"
        if feature:
            gas.append(clean)
        if not reason:
            formal.append(clean)
        label_audit.append({"measurement_id": row["measurement_id"], "inchikey": row["inchikey"], "gas_admitted": bool(feature),
                            "formal_common7arm_eligible": not reason, "reason": reason})
    formal_ids = {r["measurement_id"]: r for r in formal}
    require(all(formal_ids.get(k) == v for k, v in prior_labels.items()), "Prior19 labels changed or lost")
    require(features[:4] == prior["feature_rows"][:4], "Four baseline features changed")
    require(all(lookup[r["inchikey"]] == r for r in prior["feature_rows"] if r["inchikey"] not in affected), "Unaffected feature changed")
    for attempt in attempts:
        observed = [o for o in observations if o["attempt_id"] == attempt["attempt_id"]][-1]
        require(attempt["latest_result"] == observed["result"], "Attempt latest observation differs")
    result = {"schema": "b772.historical_attempt_acceptance/20261215-final", "status": "PENDING_INDEPENDENT_REVIEW",
        "denominator": len(latest), "unique_start_denominator": len(latest), "attempt_denominator": len(attempts),
        "observation_denominator": len(observations), "original_attempt_rows": copy.deepcopy(prior["original_attempt_rows"]),
        "observations": observations, "attempt_ledger": attempts, "retry_links": copy.deepcopy(prior["retry_links"]),
        "runs": [latest[run] for run in order], "statuses": dict(Counter(r["status"] for r in latest.values())),
        "snapshot_batches": copy.deepcopy(prior["snapshot_batches"]) + batches, "new_snapshot_batches": batches,
        "raw_files_verified": raw_count, "new_terminal_results": new_terminal, "new_terminal_count": len(new_terminal),
        "newly_terminal_runs": [r["run"] for r in new_terminal if next(x for x in prior["runs"] if x["run"] == r["run"])["status"] == "AWAITING_TERMINAL_JOB"],
        "terminal_reparse_scope": "new_terminal_results includes repeated prior failures; newly_terminal_runs distinguishes first terminal observations",
        "candidate_accepted_starts": len(accepted_runs), "candidate_unique_minima": len(independent), "salt_count": len(features),
        "feature_rows": features, "independent_representatives": independent, "representative_sources": reps,
        "local_gate_pass_values": list(values.values()), "new_accepted_values": admitted, "cumulative_accepted_runs": sorted(accepted_runs),
        "baseline_accepted_runs": copy.deepcopy(prior["baseline_accepted_runs"]), "retained_previous_accepted_all_runs": prior["cumulative_accepted_runs"],
        "clustering_dispositions": dispositions, "symmetry_aware_comparisons": comparisons, "clustering_sensitivity_A": sensitivity,
        "a5_geometry": {"previous": prior["a5_geometry"]["previous"], "new_rows": a5_rows},
        "formal_labels": formal, "gas_admitted_labels": gas, "label_dispositions": label_audit,
        "historical_eligible_labels": len(eligible), "historical_eligible_salts": len({r["inchikey"] for r in eligible}),
        "historical_label_exclusions": excluded, "old_labels_preserved": len(prior_labels),
        "global_execution": {"submitted_unique_starts": len(latest), "submitted_attempts": len(attempts),
            "outside_this_scientific_snapshot_submitted_runs": [], "unsubmitted_unique_starts": 0, "final7_job_id": "5105500"},
        "retry_attempts_are_not_new_unique_starts": True, "outside_this_snapshot_stageB_starts": 0,
        "previous_cumulative_acceptance": str((root / PRIOR / "acceptance.json").resolve()), "affected_salts": sorted(affected),
        "source_hashes": sources, "scope": "Fixed December15 final terminal scientific snapshot, all42unique/53attempts retained; failed outcomes remain in denominator. Every prior observation/cancellation retained. Stable gas-phase protocol gates do not establish wavefunction stability, populations or liquid speciation. No new model result or project completion claimed."}
    require(all(digest(Path(p).read_bytes()) == sha for p, sha in sources.items()), "Source drift during build")
    output.mkdir(parents=True)
    for filename, data in (("features.csv", features), ("labels.csv", formal), ("gas_admitted_labels.csv", gas)):
        old.write_csv(output / filename, data, list(dict.fromkeys(k for r in data for k in r)))
    (output / "baseline_labels.csv").write_bytes(baseline_labels)
    (output / "acceptance.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf8", newline="\n")
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    result = build(ROOT, args.output)
    print(json.dumps({k: result[k] for k in ("status", "denominator", "attempt_denominator", "observation_denominator", "candidate_accepted_starts", "candidate_unique_minima", "salt_count", "statuses")}))
