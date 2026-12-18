"""Attempt-aware immutable admission candidate from the fixed 2026-12-13 snapshot."""
import argparse
import copy
import csv
import hashlib
import io
import json
import re
from collections import Counter
from pathlib import Path

import audit_historical_recovery_20261212_refresh as science

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
BASE = Path("outputs/b772_multiconformer_orca")
PRIOR = BASE / "historical_acceptance_20261212_refresh/candidate_v1"
RECOVERY = BASE / "historical_recovery_20261213_1645"
PRIOR_REVIEW_SHA = "bfefb56381e3d80b35694cc8754d0fadef37dc4b0586759b0608eac87a1ee4e5"
RECOVERY_REGISTRY_SHA = "c573b8b8fc58a33c9da39366c2c9928032cda563896e46731e454389b5923b4d"
FINAL_RECEIPT_SHA = "89b69945aca6c6450c3fbd149bd29275886eea7744bc6cf0d8e7dad7d0b03ed5"
FINAL_RECEIPT = BASE / "historical_expansion_20261213_final7_submission.json"
SNAPSHOTS = (
    ("batch1_original", "historical_expansion_20261210_batch1", "5062035", 12),
    ("retrybatch1", "historical_cancellation_recovery_20261212/retrybatch1", "5086321", 6),
    ("retrychunk2", "historical_cancellation_recovery_20261212/retrychunk2", "5086354", 5),
    ("chunk3", "historical_expansion_20261212_chunk3", "5086634", 5),
    ("chunk4", "historical_expansion_20261212_chunk4", "5086920", 3),
)
HELPERS = {
    "scripts/b772_multiconformer_orca/audit_historical_recovery_20261212_refresh.py": "ccad9b56d449a77a6e7021cd5f17808173607ac2fed38e8a9006d4a4acce32e5",
    "scripts/b772_multiconformer_orca/audit_historical_recovery.py": "e9579ad92316c094bfd51e666577165a76db5898dae8f545d07e376f1e4674fc",
    "scripts/b772_multiconformer_orca/slurm_array_states_20261212.py": "558a0f06b1bd4f9bfc2b12022e791bd39f408fff53d1de325f562e95840807c4",
}
old = science.old
require = science.require
terminal_result = science.terminal_result


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def csv_rows(raw):
    return list(csv.DictReader(io.StringIO(raw.decode("utf-8-sig"), newline="")))


def observation_ledger(observations):
    """An observation is not an attempt; repeated evidence cannot add starts."""
    seen, attempts = set(), {}
    for row in observations:
        require(row["attempt_id"] == f"{row['job_id']}_{row['array_index']}"
                and row["observation_id"] == row["report_sha256"] + ":" + row["attempt_id"],
                "Observation identity binding differs")
        key = (row["report_sha256"], row["attempt_id"])
        require(key not in seen, "Duplicate observation")
        seen.add(key)
        attempt = attempts.setdefault(row["attempt_id"], {"attempt_id": row["attempt_id"],
            "job_id": row["job_id"], "array_index": row["array_index"], "unique_run": row["unique_run"],
            "observation_ids": [], "retry_of": row.get("retry_of")})
        require((attempt["job_id"], attempt["array_index"], attempt["unique_run"], attempt["retry_of"])
                == (row["job_id"], row["array_index"], row["unique_run"], row.get("retry_of")),
                "Attempt identity changed across observations")
        attempt["observation_ids"].append(row["observation_id"])
        attempt["latest_result"] = row["result"]
    return list(attempts.values())


def merge_value(values, run, key, value):
    require(run not in values, "Two qualified attempts for same unique run; no energy selection authorized")
    values[run] = {"run": run, "inchikey": key, **value}


def bind_retry(job, index, original_rows, original_jobs, original_receipts):
    link = job["retry_of"]
    run = job["run"]
    require(link["unique_run"] == run and link["new_array_index"] == index, "Retry unique/new index differs")
    original = original_rows[run]
    original_job, receipt = original_jobs[run], original_receipts[run]
    require(original["status"] == "CANCELLED_OPERATIONAL"
            and original["scientific_admission"] == "NOT_EVALUATED", "Retry source was not cancelled")
    require(link["original_job_id"] == receipt["job_id"]
            and link["original_array_index"] == original["array_index"]
            and receipt["array_index"][str(original["array_index"])] == run
            and link["original_scheduler_state"] == original["scheduler_state"]
            and link["original_exit_code"] == original["exit_code"]
            and link["original_remote_directory"] == receipt["remote_directory"] + "/" + run
            and link["original_raw_hashes"] == original["raw_hashes"], "Retry original mapping/raw evidence differs")
    require({k: v for k, v in job.items() if k != "retry_of"} == original_job,
            "Retry input/reference job differs from original")
    return copy.deepcopy(link)


def build(root, output):
    root, output = Path(root), Path(output)
    require(not output.exists(), "Output must be a new immutable package")
    sources = {}

    def read(path, expected=None):
        path = Path(path).resolve()
        raw = path.read_bytes()
        sha = digest(raw)
        require(expected is None or expected == sha, f"Source hash mismatch: {path}")
        require(str(path) not in sources or sources[str(path)] == sha, "Source changed during build")
        sources[str(path)] = sha
        return raw

    for path, sha in HELPERS.items():
        read(root / path, sha)
    read(Path(__file__))
    review = json.loads(read(root / PRIOR.parent / "independent_review.json", PRIOR_REVIEW_SHA))
    require(review["verdict"] == "NO_CRITICAL_OR_IMPORTANT_FINDINGS"
            and review["package_status"] == "LOCAL_BATCH_ACCEPTANCE_REVIEWED", "Prior review missing")
    for path, sha in review["code_hashes"].items():
        read(root / path, sha)
    for name, sha in review["package_hashes"].items():
        read(root / PRIOR / name, sha)
    prior = json.loads(read(root / PRIOR / "acceptance.json", review["package_hashes"]["acceptance.json"]))
    for path, sha in prior["source_hashes"].items():
        read(path, sha)
    require((prior["candidate_accepted_starts"], prior["candidate_unique_minima"], prior["salt_count"])
            == (27, 23, 10), "Reviewed prior27/23/10 differs")
    require(len(prior["formal_labels"]) == 13 and len({r["inchikey"] for r in prior["formal_labels"]}) == 8,
            "Reviewed prior formal cohort differs")
    original_rows = {r["run"]: r for r in prior["runs"]}
    require(len(original_rows) == len(prior["runs"]) == 27, "Prior original denominator differs")
    # Recover all three original scheduler identities from their frozen receipts/manifests.
    original_jobs, original_receipts, original_reports = {}, {}, {}
    for batch, count, stage_name, recovery_name, receipt_sha, _, report_sha in science.SNAPSHOTS:
        receipt = json.loads(read(root / BASE / (stage_name + "_submission.json"), receipt_sha))
        manifest = json.loads(read(root / BASE / (stage_name + "_inputs/manifest.json"), receipt["manifest_sha256"]))
        report = json.loads(read(root / BASE / recovery_name / "report.json", report_sha))
        names = [j["run"] for j in manifest["jobs"]]
        require(len(names) == count and receipt["array_index"] == {str(i): n for i, n in enumerate(names, 1)},
                "Original receipt map differs")
        for index, job in enumerate(manifest["jobs"], 1):
            run = job["run"]
            require(original_rows[run]["batch"] == batch and original_rows[run]["array_index"] == index,
                    "Prior original identity differs")
            original_jobs[run], original_receipts[run] = job, receipt
            original_reports[run] = (report_sha, report["checked_at"])
    observations = []

    def append_observation(run, receipt, index, report_sha, checked_at, result, retry=None):
        attempt_id = f"{receipt['job_id']}_{index}"
        observations.append({"observation_id": report_sha + ":" + attempt_id,
            "report_sha256": report_sha, "checked_at": checked_at,
            "attempt_id": attempt_id, "job_id": receipt["job_id"], "array_index": index,
            "unique_run": run, "retry_of": retry, "result": copy.deepcopy(result)})

    for row in prior["runs"]:
        receipt = original_receipts[row["run"]]
        report_sha, checked_at = original_reports[row["run"]]
        append_observation(row["run"], receipt, row["array_index"], report_sha, checked_at, row)
    registry = json.loads(read(root / RECOVERY / "ARTIFACT_SHA256.json", RECOVERY_REGISTRY_SHA))
    # The pinned registry binds snapshot raw/native/accounting bytes; probes are evidence only.
    for name, sha in registry["files"].items():
        read(root / RECOVERY / name, sha)
    latest = copy.deepcopy(original_rows)
    values = {v["run"]: copy.deepcopy(v) for v in prior["local_gate_pass_values"]}
    require(len(values) == len(prior["local_gate_pass_values"]), "Prior values duplicate unique starts")
    molecules, batch_evidence, new_terminal, raw_count = {}, [], [], 0
    retry_links, new_unique, fresh_attempt_ids = [], set(), set()
    original_graphs = {j["inchikey"]: j for j in json.loads(read(root / old.geometry.PACKAGE / "manifest.json"))["jobs"]}
    for batch, stage_name, job_id, count in SNAPSHOTS:
        recovery = root / RECOVERY / batch
        receipt_raw = read(root / BASE / (stage_name + "_submission.json"))
        require(receipt_raw == read(recovery / "receipt.json"), "Archived receipt differs")
        receipt = json.loads(receipt_raw)
        manifest_raw = read(root / BASE / (stage_name + "_inputs/manifest.json"), receipt["manifest_sha256"])
        require(manifest_raw == read(recovery / "input_manifest.json"), "Archived manifest differs")
        manifest = json.loads(manifest_raw)
        for path, sha in manifest["source_hashes"].items():
            read(path, sha)
        inputs = root / BASE / (stage_name + "_inputs")
        report_raw = read(recovery / "report.json")
        report_sha, report = digest(report_raw), json.loads(report_raw)
        for path, sha in report["collector_source_hashes"].items():
            read(path, sha)
        jobs = manifest["jobs"]
        names = [j["run"] for j in jobs]
        require(len(names) == len(set(names)) == count == receipt["count"] == report["denominator"], "Snapshot denominator differs")
        require(receipt["job_id"] == report["job_id"] == job_id
                and receipt["array_index"] == {str(i): n for i, n in enumerate(names, 1)}, "Snapshot array mapping differs")
        require(report["remote_manifest_verified"] is True and report["manifest_sha256"] == receipt["manifest_sha256"]
                and report["local_input_files_verified"] == report["remote_input_files_verified"] == count * 2,
                "Snapshot input binding differs")
        expected_remote = {receipt["remote_directory"] + "/manifest.json": receipt["manifest_sha256"]}
        for job in jobs:
            for name, field in (("geom.xyz", "geometry_sha256"), ("job.inp", "input_sha256")):
                expected_remote[receipt["remote_directory"] + "/" + job["run"] + "/" + name] = job[field]
        pairs = [line.split(None, 1) for line in read(recovery / "remote_inputs.sha256").decode().splitlines() if line.strip()]
        require(all(len(p) == 2 for p in pairs) and len(pairs) == len(expected_remote)
                and {p[1]: p[0] for p in pairs} == expected_remote, "Remote checksum binding differs")
        records = {r["run"]: r for r in report["runs"]}
        require(len(records) == len(report["runs"]) == count and set(records) == set(names), "Recovery records differ")
        states = science.array_states(read(recovery / "accounting.txt").decode(), job_id, count)
        require(set(states) == {str(i) for i in range(1, count + 1)}, "Missing scheduler evidence")
        for index, job in enumerate(jobs, 1):
            run, key = job["run"], job["inchikey"]
            require(run == f"{key}_{job['orientation']}" and re.fullmatch(r"[A-Z0-9-]+_[123]", run), "Run identity differs")
            require(f"{job_id}_{index}" not in fresh_attempt_ids, "Duplicate fresh attempt")
            fresh_attempt_ids.add(f"{job_id}_{index}")
            record = records[run]
            require(record["inchikey"] == key and record["array_index"] == index
                    and states[str(index)] == [record["scheduler_state"], record["exit_code"]]
                    and record["scheduler_base_state"] == science.base_state(record["scheduler_state"]), "Scheduler/record identity differs")
            payloads = {name: read(inputs / run / name, job[field])
                        for name, field in (("geom.xyz", "geometry_sha256"), ("job.inp", "input_sha256"))}
            require(payloads["job.inp"] == science.SPEC, "Electronic protocol differs")
            ref = job["original_chemistry_reference"]
            require(ref["smiles"] == original_graphs[key]["smiles"]
                    and manifest["source_hashes"].get(str(Path(ref["source_path"]).resolve())) == ref["geometry_sha256"],
                    "Original reference source binding differs")
            original_raw = read(ref["source_path"], ref["geometry_sha256"])
            require(read(inputs / ref["local_copy"], ref["geometry_sha256"]) == original_raw, "Original reference copy differs")
            original = old.geometry.read_xyz(original_raw.decode())
            molecule = old.geometry.Chem.AddHs(old.geometry.Chem.MolFromSmiles(ref["smiles"]))
            require(old.geometry.Chem.MolToInchiKey(old.geometry.Chem.RemoveHs(molecule)) == key
                    and original.symbols == old.geometry.read_xyz(payloads["geom.xyz"].decode()).symbols
                    == tuple(a.GetSymbol() for a in molecule.GetAtoms()), "Chemical identity/order differs")
            molecules[key] = molecule
            retry = bind_retry(job, index, original_rows, original_jobs, original_receipts) if "retry_of" in job else None
            if retry:
                retry_links.append({"attempt_id": f"{job_id}_{index}", **retry,
                                    "new_raw_hashes": record.get("output_sha256", {})})
            elif run not in original_rows:
                require(run not in new_unique, "Duplicate new unique start")
                new_unique.add(run)
            if record["status"] == "AWAITING_TERMINAL_JOB":
                require(science.base_state(record["scheduler_state"]) in {"RUNNING", "PENDING", "CONFIGURING", "COMPLETING"}
                        and not record.get("output_sha256"), "Nonterminal evidence differs")
                result = {"run": run, "inchikey": key, "status": "AWAITING_TERMINAL_JOB", "all_gates_pass": False,
                          "reasons": ["AWAITING_TERMINAL_JOB"], "scheduler_state": record["scheduler_state"], "exit_code": record["exit_code"]}
            else:
                require(record["remote_inputs_match_manifest"] is True
                        and record["output_sha256"] == record["remote_sha256"], "Remote raw hashes differ")
                raw = record["output_sha256"]
                require(set(raw) <= {"geom.xyz", "job.inp", "job.out", "job.xyz", "job.hess"}, "Unexpected raw file")
                folder = recovery / "raw" / run
                for name, sha in raw.items():
                    payload = read(folder / name, sha)
                    require(name not in payloads or payload == payloads[name], "Recovered input differs")
                    raw_count += 1
                if science.base_state(record["scheduler_state"]) == "CANCELLED":
                    require(run in original_rows and record["status"] == "CANCELLED_OPERATIONAL"
                            and raw == original_rows[run]["raw_hashes"], "Original cancellation changed")
                    result = copy.deepcopy(original_rows[run])
                elif run in original_rows and original_rows[run]["status"] == "LOCAL_GATES_PASS":
                    require(raw == original_rows[run]["raw_hashes"], "Previously accepted raw result changed")
                    result = copy.deepcopy(original_rows[run])
                else:
                    audited, value = terminal_result(folder, original, molecule, record, read)
                    result = {"run": run, "inchikey": key, "array_index": index, "batch": batch,
                              "scheduler_state": record["scheduler_state"], "exit_code": record["exit_code"], **audited}
                    new_terminal.append(copy.deepcopy(result))
                    if value is not None:
                        merge_value(values, run, key, value)
            append_observation(run, receipt, index, report_sha, report["checked_at"], result, retry)
            # A repeated CANCELLED observation cannot overwrite a linked successful retry.
            if run not in latest or latest[run].get("status") != "LOCAL_GATES_PASS" or not retry:
                latest[run] = copy.deepcopy(result)
            if retry:
                latest[run] = copy.deepcopy(result)
                latest[run]["accepted_attempt_id"] = f"{job_id}_{index}"
        batch_evidence.append({"batch": batch, "job_id": job_id, "denominator": count,
                               "report_sha256": report_sha, "checked_at": report["checked_at"],
                               "local_input_files_verified": count * 2, "remote_input_files_verified": count * 2})
    attempts = observation_ledger(observations)
    require(len(attempts) == 27 + sum(c for _, _, _, c in SNAPSHOTS[1:]), "Lost attempt denominator")
    require(set(latest) == set(original_rows) | new_unique, "Lost unique denominator")
    require({a["unique_run"] for a in attempts} == set(latest), "Attempt/unique ledger mismatch")
    final_receipt = json.loads(read(root / FINAL_RECEIPT, FINAL_RECEIPT_SHA))
    final_manifest = json.loads(read(root / BASE / "historical_expansion_20261213_final7_inputs/manifest.json", final_receipt["manifest_sha256"]))
    outside = [j["run"] for j in final_manifest["jobs"]]
    require(final_receipt["job_id"] == "5105500" and final_receipt["count"] == len(outside) == 7
            and final_receipt["array_index"] == {str(i): n for i, n in enumerate(outside, 1)}
            and not set(outside) & set(latest)
            and final_manifest["all_stageB_run_order"] == final_manifest["submitted_prefix"] + outside
            and set(final_manifest["submitted_prefix"]) == set(latest), "Outside submitted final7 binding differs")
    definition = root / "outputs/b773_corrected_transfer/a5_definition_20261207"
    features = copy.deepcopy(prior["feature_rows"][:4])
    independent = copy.deepcopy(prior["independent_representatives"][:12])
    reps = {k: copy.deepcopy(v) for k, v in prior["representative_sources"].items()
            if k in {f["inchikey"] for f in features}}
    a5_rows, comparisons, sensitivity, dispositions = [], [], {}, []
    withheld = set()
    prior_accepted = set(prior["cumulative_accepted_runs"])
    prior_features = {f["inchikey"]: f for f in prior["feature_rows"]}
    for key in sorted({v["inchikey"] for v in values.values()}):
        group = sorted((v for v in values.values() if v["inchikey"] == key), key=lambda v: v["run"])
        if key not in molecules:
            ref_job = next(j for j in original_jobs.values() if j["inchikey"] == key)
            molecules[key] = old.geometry.Chem.AddHs(old.geometry.Chem.MolFromSmiles(ref_job["original_chemistry_reference"]["smiles"]))
        points = {v["run"]: old.geometry.read_xyz(read(v["native_xyz"]).decode()).points for v in group}
        compared, grouped, stable = science.cluster_analysis(group, molecules[key], points)
        comparisons += [{"inchikey": key, **r} for r in compared]
        sensitivity[key] = grouped
        if not stable:
            retained = {v["run"] for v in group} & prior_accepted
            new = {v["run"] for v in group} - retained
            withheld.update(new)
            for run in new | retained:
                row = latest[run]
                row["local_gates"] = copy.deepcopy(row.get("local_gates", row["gates"]))
                row["local_all_gates_pass"] = True
                row["gates"] = {**row["local_gates"], "clustering": run in retained}
                row["all_gates_pass"] = run in retained
                if run in new:
                    row["status"] = "WITHHELD_THRESHOLD_SENSITIVE"
                    row["reasons"] = list(dict.fromkeys([*row["reasons"], "clustering"]))
            if key in prior_features:
                features.append(copy.deepcopy(prior_features[key]))
                independent += [copy.deepcopy(v) for v in prior["independent_representatives"] if v["inchikey"] == key]
                reps[key] = copy.deepcopy(prior["representative_sources"][key])
                a5_rows += [copy.deepcopy(r) for r in prior["a5_geometry"]["new_rows"] if r["inchikey"] == key]
            dispositions.append({"inchikey": key, "status": "WITHHELD_THRESHOLD_SENSITIVE",
                                 "retained_reviewed_runs": sorted(retained), "withheld_new_runs": sorted(new),
                                 "prior_feature_preserved": key in prior_features})
            continue
        selected, checked_comp, checked_groups = science.distinct(group, molecules[key], points)
        require(compared == checked_comp and grouped == checked_groups, "Stable clustering helper differs")
        lowest = min(selected, key=lambda v: (v["energy_hartree"], v["run"]))
        a5 = old.describe(molecules[key], points[lowest["run"]], definition)
        feature = {"inchikey": key, "n_accepted_starts": len(group), "n_unique_minima": len(selected),
                   **science.descriptors(selected), **lowest["tensor"], "A4_trace_check": True,
                   **{k: a5[k] for k in ("A5_COM_A", "A5_nearest_contact_A", "A5_hbond_proxy_count")}}
        features.append(feature)
        independent += selected
        reps[key] = {"log": lowest["log"], "native_xyz": lowest["native_xyz"]}
        a5_rows.append({"inchikey": key, "selected_run": lowest["run"], **a5})
    admitted = [v for v in values.values() if v["run"] not in withheld]
    accepted_runs = set(prior["baseline_accepted_runs"]) | {v["run"] for v in admitted}
    require(prior_accepted <= accepted_runs, "Previously accepted start lost")
    eligible, excluded = science.cohort(*(csv_rows(read(p, sources[str(Path(p).resolve())]))
                                           for p in (science.LABELS, science.IDENT, science.LEDGER)))
    lookup = {r["inchikey"]: r for r in features}
    old_labels = {r["measurement_id"]: r for r in prior["formal_labels"]}
    formal, gas, label_audit = [], [], []
    for row in eligible:
        clean = {k: v for k, v in row.items() if k != "features"}
        if row["measurement_id"] in old_labels:
            previous = old_labels[row["measurement_id"]]
            require(all(clean[k] == previous[k] for k in ("measurement_id", "value", "doi", "experiment_id", "team_id", "T_K", "inchikey")), "Prior label metadata differs")
            clean = copy.deepcopy(previous)
        feature = lookup.get(row["inchikey"])
        reason = "NO_GAS_ADMITTED_MINIMUM" if feature is None else "SINGLE_MINIMUM_A3_UNIDENTIFIABLE" if feature["n_unique_minima"] < 2 else ""
        if feature and not reason and not feature.get("formal_common7arm_eligible", True):
            reason = "A3_DESCRIPTOR_UNIDENTIFIABLE"
        if feature:
            gas.append(clean)
        if not reason:
            formal.append(clean)
        label_audit.append({"measurement_id": row["measurement_id"], "inchikey": row["inchikey"],
                            "gas_admitted": bool(feature), "formal_common7arm_eligible": not reason, "reason": reason})
    formal_ids = {r["measurement_id"]: r for r in formal}
    require(all(formal_ids.get(k) == v for k, v in old_labels.items()), "Prior13 formal labels lost")
    require(features[:4] == prior["feature_rows"][:4], "Reviewed baseline features changed")
    for key in set(prior_features) - {"OOKUTCYPKPJYFV-UHFFFAOYSA-N"}:
        require(lookup[key] == prior_features[key], "Unaffected reviewed feature changed")
    result = {"schema": "b772.historical_attempt_acceptance/20261213", "status": "PENDING_INDEPENDENT_REVIEW",
        "denominator": len(latest), "unique_start_denominator": len(latest), "attempt_denominator": len(attempts),
        "observation_denominator": len(observations), "original_attempt_rows": copy.deepcopy(prior["runs"]),
        "observations": observations, "attempt_ledger": attempts, "retry_links": retry_links,
        "runs": list(latest.values()), "statuses": dict(Counter(r["status"] for r in latest.values())),
        "snapshot_batches": batch_evidence, "raw_files_verified": raw_count,
        "new_terminal_results": new_terminal, "new_terminal_count": len(new_terminal),
        "candidate_accepted_starts": len(accepted_runs), "candidate_unique_minima": len(independent), "salt_count": len(features),
        "feature_rows": features, "independent_representatives": independent, "representative_sources": reps,
        "local_gate_pass_values": list(values.values()), "new_accepted_values": admitted,
        "cumulative_accepted_runs": sorted(accepted_runs), "baseline_accepted_runs": prior["baseline_accepted_runs"],
        "retained_previous_accepted_all_runs": prior["cumulative_accepted_runs"],
        "clustering_dispositions": dispositions, "symmetry_aware_comparisons": comparisons,
        "clustering_sensitivity_A": sensitivity, "a5_geometry": {"previous": prior["a5_geometry"]["previous"], "new_rows": a5_rows},
        "formal_labels": formal, "gas_admitted_labels": gas, "label_dispositions": label_audit,
        "historical_eligible_labels": len(eligible), "historical_eligible_salts": len({r["inchikey"] for r in eligible}),
        "historical_label_exclusions": excluded, "old_labels_preserved": len(old_labels),
        "global_execution": {"submitted_unique_starts": len(latest) + len(outside), "submitted_attempts": len(attempts) + len(outside),
                             "outside_this_scientific_snapshot_submitted_runs": outside, "unsubmitted_unique_starts": 0,
                             "final7_job_id": final_receipt["job_id"], "final7_receipt_sha256": FINAL_RECEIPT_SHA},
        "retry_attempts_are_not_new_unique_starts": True, "outside_this_snapshot_stageB_starts": len(outside),
        "previous_cumulative_acceptance": str((root / PRIOR / "acceptance.json").resolve()), "source_hashes": sources,
        "scope": "Fixed16:45 scientific snapshot35unique/46attempts; final7 submitted later outside snapshot. Original27 rows and every observation/cancellation retained. Repeated observation does not add attempt or science start. Local gas screens do not establish wavefunction stability, populations or liquid speciation. A3 uses distinct sampled minima. No model evaluation or project completion claimed."}
    require(all(digest(Path(p).read_bytes()) == sha for p, sha in sources.items()), "Source drift during build")
    output.mkdir(parents=True)
    for filename, data in (("features.csv", features), ("labels.csv", formal), ("gas_admitted_labels.csv", gas)):
        old.write_csv(output / filename, data, list(dict.fromkeys(k for r in data for k in r)))
    (output / "baseline_labels.csv").write_bytes(read(root / PRIOR / "baseline_labels.csv", review["package_hashes"]["baseline_labels.csv"]))
    (output / "acceptance.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf8", newline="\n")
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    result = build(ROOT, args.output)
    print(json.dumps({k: result[k] for k in ("status", "denominator", "attempt_denominator", "observation_denominator", "candidate_accepted_starts", "candidate_unique_minima", "salt_count", "statuses")}))
