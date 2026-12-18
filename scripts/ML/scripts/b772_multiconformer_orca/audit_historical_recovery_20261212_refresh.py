"""Extend reviewed gas-phase features from a fixed partial historical snapshot.

Every staged start remains in the denominator. This creates a candidate package,
never a reviewed admission or a claim that the full Stage-B scope is terminal.
"""
import argparse
import csv
import hashlib
import io
import json
import math
import re
from collections import Counter
from itertools import combinations
from pathlib import Path

import audit_historical_recovery as science
from slurm_array_states_20261212 import array_states, base_state
from stage_historical_expansion import IDENT, LABELS, LEDGER, SPEC, cohort

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
BASE = Path("outputs/b772_multiconformer_orca")
PREVIOUS = BASE / "etso4_acceptance_20261210/candidate_v2"
PREVIOUS_ROUND = BASE / "historical_acceptance_20261212/candidate_v1"
HELPER_SHA = "e9579ad92316c094bfd51e666577165a76db5898dae8f545d07e376f1e4674fc"
PRIOR_REVIEW_SHA = "2cddb60b85ed909898e75315d56b0a72948c3cb406d64c194e9a3bdbb980a8b3"
PARSER_SHA = "558a0f06b1bd4f9bfc2b12022e791bd39f408fff53d1de325f562e95840807c4"
NEW_TERMINAL_REVIEW = BASE / "historical_cancellation_recovery_20261212/independent_new_terminal_review.json"
NEW_TERMINAL_REVIEW_SHA = "b1d5a47b12379118f61763289066a7556ec7d150c77c017deee67dacacead5b9"
BASELINE_SHA = "afe8b709f9255b96eda8f9578e83b2fa2ca752a2185c6a3f0347a13bb8eb9797"
BASELINE_REVIEW_SHA = "330da91c033650f0f039a13f87a69b8095d86f21d216c0fe5b82878d83a82fe3"
SNAPSHOTS = (
    ("batch1", 12, "historical_expansion_20261210_batch1", "historical_cancellation_recovery_20261212/snapshot_after_retry_v1/batch1",
     "16b15034694abf11e9b2ab082c8e2cf70611afd91b8e2a6651cdca4eb0740f7c",
     "5a8d13e56754acc8cf26b8de4f9640584745396c64ccd85b111dd142e82a9020",
     "21dbfb8a7174b5ea638dc0967ef0dc7beb2de9271cfa955fe21de0f5ec5e8326"),
    ("batch2_chunk1", 4, "historical_expansion_20261210_batch2_chunk1", "historical_expansion_20261211_recovery_133804/batch2_chunk1",
     "7786b02a3ec227f386d5c41eece15f0cd575474bb8d6ca47cf8845a0468b1901",
     "bda5815e086846730ea5ef5ca07cec52b5411010dd89403077767ce59a3568db",
     "9436c9cb72a4bd38c63d1024a9ec10f543b60264ea8843fafde02a14fc0d0830"),
    ("chunk2", 11, "historical_expansion_20261211_chunk2", "historical_cancellation_recovery_20261212/snapshot_after_retry_v1/chunk2",
     "d600f179717e46cb6fc36973a409de3b6f44a145a43c634dc5fb8d88a53265d1",
     "3cfbb5cc3fc1771d0140ad50bc5f1d196be9d5c65092b80a848b70ac74cd4450",
     "383376ce34354cd182e4a3bcde124eab305233650896277c3c90a60413456428"),
)
old = science.old
require = old.require


descriptors = science.descriptors
distinct = science.distinct
terminal_result = science.terminal_result


def cluster_analysis(values, molecule, points):
    """Record all fixed thresholds before deciding whether new minima are identifiable."""
    distances, comparisons = {}, []
    for a, b in combinations(values, 2):
        rmsd = old.symmetry_rmsd(molecule, points[a["run"]], points[b["run"]])
        require(math.isfinite(rmsd), "Nonfinite symmetry RMSD")
        distances[frozenset((a["run"], b["run"]))] = rmsd
        comparisons.append({"a": a["run"], "b": b["run"], "heavy_atom_rmsd_A": rmsd})
    grouped = {str(t): old.clusters([v["run"] for v in values], distances, t) for t in (.05, .1, .2)}
    return comparisons, grouped, grouped["0.05"] == grouped["0.1"] == grouped["0.2"]


def build(root, output):
    root, output = Path(root), Path(output)
    require(not output.exists(), "Output must be a new immutable package")
    sources = {}

    def read(path, expected=None):
        path = Path(path).resolve()
        raw = path.read_bytes()
        sha = hashlib.sha256(raw).hexdigest()
        require(expected is None or sha == expected, f"Source hash mismatch: {path}")
        require(str(path) not in sources or sources[str(path)] == sha, "Source changed during build")
        sources[str(path)] = sha
        return raw

    def rows(raw):
        return list(csv.DictReader(io.StringIO(raw.decode("utf-8-sig"), newline="")))

    read(root / "scripts/b772_multiconformer_orca/audit_historical_recovery.py", HELPER_SHA)
    read(root / "scripts/b772_multiconformer_orca/slurm_array_states_20261212.py", PARSER_SHA)
    read(root / "scripts/b772_multiconformer_orca/audit_historical_recovery_20261212_refresh.py")
    terminal_review = json.loads(read(root / NEW_TERMINAL_REVIEW, NEW_TERMINAL_REVIEW_SHA))
    require(terminal_review["verdict"] == "TWO_LOCAL_GATE_PASSES_NO_SCIENTIFIC_ADMISSION",
            "New terminal evidence review differs")
    prior_review = json.loads(read(root / PREVIOUS_ROUND.parent / "independent_review.json", PRIOR_REVIEW_SHA))
    require(prior_review["verdict"] == "NO_CRITICAL_OR_IMPORTANT_FINDINGS"
            and prior_review["package_status"] == "LOCAL_BATCH_ACCEPTANCE_REVIEWED", "Prior cumulative review missing")
    for name, sha in prior_review["package_hashes"].items():
        read(root / PREVIOUS_ROUND / name, sha)
    for path, sha in prior_review["code_hashes"].items():
        read(root / path, sha)
    prior_round = json.loads(read(root / PREVIOUS_ROUND / "acceptance.json",
                                  prior_review["package_hashes"]["acceptance.json"]))
    for path, sha in prior_round["source_hashes"].items():
        read(path, sha)
    previous = json.loads(read(root / PREVIOUS / "acceptance.json", BASELINE_SHA))
    review = json.loads(read(root / PREVIOUS.parent / "independent_review.json", BASELINE_REVIEW_SHA))
    require(review["verdict"] == "NO_CRITICAL_OR_IMPORTANT_FINDINGS", "Baseline review missing")
    require((previous["candidate_accepted_starts"], previous["candidate_unique_minima"],
             previous["salt_count"]) == (15, 12, 4), "Baseline cohort differs")
    for name, sha in review["package_hashes"].items():
        read(root / PREVIOUS / name, sha)
    for path, sha in review["code_hashes"].items():
        read(root / path, sha)
    for path, sha in previous["source_hashes"].items():
        read(path, sha)
    first_path = root / "outputs/b773_corrected_transfer/admitted_minima_20261207_four_salts/admission.json"
    torsion_path = root / BASE / "torsion_acceptance_20261208/candidate_v2/acceptance.json"
    first = json.loads(read(first_path, sources[str(first_path.resolve())]))
    torsion = json.loads(read(torsion_path, sources[str(torsion_path.resolve())]))
    baseline_runs = {r["run"] for r in first["conformer_dispositions"]
                     if r["disposition"] in {"REPRESENTATIVE", "NEAR_DUPLICATE"}}
    baseline_runs |= {r["run"] for r in torsion["runs"] if r["all_gates_pass"]}
    baseline_runs |= {r["run"] for r in previous["runs"] if r["all_gates_pass"]}
    require(len(baseline_runs) == previous["candidate_accepted_starts"], "Baseline accepted run ledger differs")
    old_labels_raw = read(root / PREVIOUS / "labels.csv", review["package_hashes"]["labels.csv"])
    old_labels = rows(old_labels_raw)
    original_jobs = {j["inchikey"]: j for j in json.loads(
        read(root / old.geometry.PACKAGE / "manifest.json"))["jobs"]}
    all_rows, values, molecules, raw_count = [], [], {}, 0
    batch_evidence = []
    for batch, count, stage_name, recovery_name, receipt_sha, review_sha, report_sha in SNAPSHOTS:
        stage = BASE / stage_name
        inputs, recovery = root / (str(stage) + "_inputs"), root / BASE / recovery_name
        stage_review = json.loads(read(root / stage / "independent_review.json", review_sha))
        require(stage_review["verdict"] == "NO_CRITICAL_OR_IMPORTANT_FINDINGS", "Stage review missing")
        for path, sha in stage_review["reviewed_hashes"].items():
            read(root / path, sha)
        receipt_raw = read(root / (str(stage) + "_submission.json"), receipt_sha)
        require(read(recovery / "receipt.json") == receipt_raw, "Archived receipt differs")
        receipt = json.loads(receipt_raw)
        manifest_raw = read(inputs / "manifest.json", receipt["manifest_sha256"])
        require(read(recovery / "input_manifest.json") == manifest_raw, "Archived manifest differs")
        manifest = json.loads(manifest_raw)
        for path, sha in manifest["source_hashes"].items():
            read(path, sha)
        report = json.loads(read(recovery / "report.json", report_sha))
        for path, sha in report.get("collector_source_hashes", {}).items():
            read(path, sha)
        jobs = manifest["jobs"]
        names = [j["run"] for j in jobs]
        require(len(jobs) == len(set(names)) == count == receipt["count"] == report["denominator"],
                "Batch denominator differs")
        require(receipt["array_index"] == {str(i): n for i, n in enumerate(names, 1)}
                and all(re.fullmatch(r"[A-Z0-9-]+_[123]", n) for n in names), "Array map differs")
        require(report["job_id"] == receipt["job_id"] and report["remote_manifest_verified"] is True
                and report["manifest_sha256"] == receipt["manifest_sha256"], "Report binding differs")
        require(report["local_input_files_verified"] == report["remote_input_files_verified"] == count * 2,
                "Incomplete input verification")
        expected_remote = {receipt["remote_directory"] + "/manifest.json": receipt["manifest_sha256"]}
        for job in jobs:
            for name, field in (("geom.xyz", "geometry_sha256"), ("job.inp", "input_sha256")):
                expected_remote[receipt["remote_directory"] + "/" + job["run"] + "/" + name] = job[field]
        remote_lines = read(recovery / "remote_inputs.sha256").decode().splitlines()
        remote_pairs = [line.split(None, 1) for line in remote_lines if line.strip()]
        require(all(len(p) == 2 for p in remote_pairs) and len(remote_pairs) == len(expected_remote)
                and {p[1]: p[0] for p in remote_pairs} == expected_remote, "Remote input hashes differ")
        records = {r["run"]: r for r in report["runs"]}
        require(len(records) == len(report["runs"]) == count and set(records) == set(names), "Recovery rows differ")
        states = array_states(read(recovery / "accounting.txt").decode(), receipt["job_id"], count)
        require(set(states) == {str(i) for i in range(1, count + 1)}, "Incomplete scheduler evidence")
        batch_evidence.append({"batch": batch, "job_id": receipt["job_id"], "denominator": count,
                               "report_sha256": report_sha, "checked_at": report["checked_at"],
                               "local_input_files_verified": report["local_input_files_verified"],
                               "remote_input_files_verified": report["remote_input_files_verified"]})
        for index, job in enumerate(jobs, 1):
            run, key = job["run"], job["inchikey"]
            require(run == f"{key}_{job['orientation']}", "Run identity differs")
            record = records[run]
            require(record["inchikey"] == key and record["array_index"] == index, "Record identity differs")
            require(states[str(index)] == [record["scheduler_state"], record["exit_code"]], "Scheduler row differs")
            state = base_state(record["scheduler_state"])
            if "scheduler_base_state" in record:
                require(record["scheduler_base_state"] == state, "Scheduler base state differs")
            payloads = {name: read(inputs / run / name, job[field])
                        for name, field in (("geom.xyz", "geometry_sha256"), ("job.inp", "input_sha256"))}
            require(payloads["job.inp"] == SPEC, "Electronic input protocol differs")
            ref = job["original_chemistry_reference"]
            require(ref["smiles"] == original_jobs[key]["smiles"], "Original graph differs")
            require(manifest["source_hashes"].get(str(Path(ref["source_path"]).resolve()))
                    == ref["geometry_sha256"], "Original reference lacks source pin")
            original_raw = read(ref["source_path"], ref["geometry_sha256"])
            require(read(inputs / ref["local_copy"], ref["geometry_sha256"]) == original_raw, "Original copy differs")
            original = old.geometry.read_xyz(original_raw.decode())
            mol = old.geometry.Chem.AddHs(old.geometry.Chem.MolFromSmiles(ref["smiles"]))
            require(old.geometry.Chem.MolToInchiKey(old.geometry.Chem.RemoveHs(mol)) == key
                    and original.symbols == old.geometry.read_xyz(payloads["geom.xyz"].decode()).symbols
                    == tuple(a.GetSymbol() for a in mol.GetAtoms()), "Chemical identity or atom order differs")
            molecules[key] = mol
            if record["status"] == "AWAITING_TERMINAL_JOB":
                require(state in {"RUNNING", "PENDING", "CONFIGURING", "COMPLETING"}
                        and not record.get("output_sha256"), "Nonterminal evidence differs")
                all_rows.append({"run": run, "inchikey": key, "array_index": index, "batch": batch,
                                 "status": "AWAITING_TERMINAL_JOB", "all_gates_pass": False,
                                 "reasons": ["AWAITING_TERMINAL_JOB"], "scheduler_state": record["scheduler_state"]})
                continue
            require(record["remote_inputs_match_manifest"] is True
                    and record["output_sha256"] == record["remote_sha256"], "Remote hashes differ")
            folder = recovery / "raw" / run
            raw = record["output_sha256"]
            require(set(raw) <= {"job.out", "job.hess", "job.xyz", "geom.xyz", "job.inp"}, "Unexpected raw file")
            for name, sha in raw.items():
                payload = read(folder / name, sha)
                if name in payloads:
                    require(payload == payloads[name], "Recovered input differs")
                raw_count += 1
            if state == "CANCELLED":
                require(record["status"] == "CANCELLED_OPERATIONAL"
                        and record["operational_disposition"] == "CANCELLED_NOT_A_CHEMICAL_OUTCOME",
                        "Cancellation disposition differs")
                all_rows.append({"run": run, "inchikey": key, "batch": batch, "array_index": index,
                                 "scheduler_state": record["scheduler_state"], "exit_code": record["exit_code"],
                                 "status": "CANCELLED_OPERATIONAL", "all_gates_pass": False,
                                 "scientific_admission": "NOT_EVALUATED",
                                 "operational_disposition": "CANCELLED_NOT_A_CHEMICAL_OUTCOME",
                                 "reasons": ["CANCELLED_OPERATIONAL_NOT_CHEMICAL_REJECTION"],
                                 "raw_hashes": dict(raw),
                                 "missing_terminal_files": sorted({"job.out", "job.hess", "job.xyz"} - set(raw))})
                continue
            result, value = terminal_result(folder, original, mol, record, read)
            all_rows.append({"run": run, "inchikey": key, "batch": batch, "array_index": index,
                             "scheduler_state": record["scheduler_state"], "exit_code": record["exit_code"], **result})
            if value is not None:
                values.append({"run": run, "inchikey": key, **value})
    require(len(all_rows) == len({r["run"] for r in all_rows}) == 27, "Lost snapshot denominator")
    previous_passed = {r["run"] for r in prior_round["runs"] if r["all_gates_pass"]}
    previous_all_runs = baseline_runs | previous_passed
    require(len(previous_all_runs) == prior_round["candidate_accepted_starts"]
            and previous_all_runs == set(prior_round["cumulative_accepted_runs"]),
            "Reviewed prior cumulative run ledger differs")
    require(previous_passed <= {r["run"] for r in all_rows if r["all_gates_pass"]},
            "Previously accepted start lost from cumulative snapshot")
    prior_keys = {r["inchikey"] for r in previous["feature_rows"]}
    require(not prior_keys & set(molecules), "Historical keys overlap baseline")
    definition = root / "outputs/b773_corrected_transfer/a5_definition_20261207"
    proof_path = root / "outputs/b779_multiscale_evaluation/final/closure_20261207/round6/a5_source_proof.json"
    proof = json.loads(read(proof_path, sources[str(proof_path.resolve())]))
    for name in ("protocol.json", "BaseFeatures.fdef"):
        read(definition / name, proof[str((definition / name).resolve())])
    features = list(previous["feature_rows"])
    independent = list(previous["independent_representatives"])
    representatives = dict(previous["representative_sources"])
    comparisons, sensitivity, a5_rows, clustering_dispositions = [], {}, [], []
    withheld_runs = set()
    for key in sorted({v["inchikey"] for v in values}):
        group = sorted((v for v in values if v["inchikey"] == key), key=lambda v: v["run"])
        points = {v["run"]: old.geometry.read_xyz(read(v["native_xyz"]).decode()).points for v in group}
        compared, grouped, stable = cluster_analysis(group, molecules[key], points)
        sensitivity[key] = grouped
        comparisons += [{"inchikey": key, **r} for r in compared]
        if not stable:
            retained_runs = {v["run"] for v in group} & previous_passed
            new_runs = {v["run"] for v in group} - retained_runs
            withheld_runs.update(new_runs)
            for row in all_rows:
                if row["run"] in retained_runs | new_runs:
                    row["local_gates"] = dict(row["gates"])
                    row["local_all_gates_pass"] = row["all_gates_pass"]
                    row["gates"] = {**row["gates"], "clustering": row["run"] in retained_runs}
                    row["all_gates_pass"] = row["run"] in retained_runs
                    if row["run"] in new_runs:
                        row["status"] = "WITHHELD_THRESHOLD_SENSITIVE"
                        row["reasons"] = [*row["reasons"], "clustering"]
            prior_feature = next((r for r in prior_round["feature_rows"] if r["inchikey"] == key), None)
            if prior_feature is not None:
                features.append(prior_feature)
                independent += [r for r in prior_round["independent_representatives"] if r["inchikey"] == key]
                representatives[key] = prior_round["representative_sources"][key]
                a5_rows += [r for r in prior_round["a5_geometry"]["new_rows"] if r["inchikey"] == key]
            clustering_dispositions.append({"inchikey": key, "status": "WITHHELD_THRESHOLD_SENSITIVE",
                                            "retained_reviewed_runs": sorted(retained_runs),
                                            "withheld_new_runs": sorted(new_runs),
                                            "prior_feature_preserved": prior_feature is not None,
                                            "reason": "Fixed0.05/0.1/0.2A partitions differ; no new minima or formal labels admitted."})
            continue
        selected, verified_comparisons, verified_groups = distinct(group, molecules[key], points)
        require(compared == verified_comparisons and grouped == verified_groups,
                "Stable clustering differs from reviewed helper")
        independent += selected
        lowest = min(selected, key=lambda v: (v["energy_hartree"], v["run"]))
        a5 = old.describe(molecules[key], points[lowest["run"]], definition)
        a5_rows.append({"inchikey": key, "selected_run": lowest["run"], **a5})
        features.append({"inchikey": key, "n_accepted_starts": len(group), "n_unique_minima": len(selected),
                         **descriptors(selected), **lowest["tensor"], "A4_trace_check": True,
                         **{k: a5[k] for k in ("A5_COM_A", "A5_nearest_contact_A", "A5_hbond_proxy_count")}})
        representatives[key] = {"log": lowest["log"], "native_xyz": lowest["native_xyz"]}
    # Join only provenance/identity-eligible historical labels, never residuals or target magnitude.
    eligible, excluded = cohort(*(rows(read(p, sources[str(Path(p).resolve())])) for p in (LABELS, IDENT, LEDGER)))
    require(len(eligible) == 26 and len({r["inchikey"] for r in eligible}) == 21, "Historical label scope differs")
    feature_lookup = {r["inchikey"]: r for r in features}
    old_by_id = {r["measurement_id"]: r for r in old_labels}
    formal, gas, label_audit = [], [], []
    preserved = set()
    for row in eligible:
        clean = {k: v for k, v in row.items() if k != "features"}
        old_label = old_by_id.get(row["measurement_id"])
        if old_label:
            for k in ("measurement_id", "value", "doi", "experiment_id", "team_id", "T_K", "inchikey"):
                require(old_label[k] == row[k], "Old label critical fields differ")
            clean = old_label
            preserved.add(row["measurement_id"])
        feature = feature_lookup.get(row["inchikey"])
        reason = "NO_GAS_ADMITTED_MINIMUM" if feature is None else (
            "SINGLE_MINIMUM_A3_UNIDENTIFIABLE" if feature["n_unique_minima"] < 2 else "")
        if feature is not None and not reason and not feature.get("formal_common7arm_eligible", True):
            reason = "A3_DESCRIPTOR_UNIDENTIFIABLE"
        if feature is not None:
            gas.append(clean)
        if not reason:
            formal.append(clean)
        label_audit.append({"measurement_id": row["measurement_id"], "inchikey": row["inchikey"],
                            "gas_admitted": feature is not None, "formal_common7arm_eligible": not reason,
                            "reason": reason})
    require(preserved == set(old_by_id) and len(old_labels) == 9, "Old nine labels not retained")
    formal_by_id = {r["measurement_id"]: r for r in formal}
    require(all(formal_by_id.get(r["measurement_id"]) == r for r in prior_round["formal_labels"]),
            "Previously accepted formal label changed or lost")
    admitted_values = [v for v in values if v["run"] not in withheld_runs]
    require(previous_passed <= {r["run"] for r in all_rows if r["all_gates_pass"]},
            "Previously accepted start lost after clustering")
    cumulative_accepted_runs = baseline_runs | {v["run"] for v in admitted_values}
    require(previous_all_runs <= cumulative_accepted_runs, "Previously accepted start lost from cumulative ledger")
    result = {"schema": "b772.historical_partial_acceptance/20261212_refresh", "status": "PENDING_INDEPENDENT_REVIEW",
              "denominator": len(all_rows), "snapshot_batches": batch_evidence, "raw_files_verified": raw_count,
              "runs": all_rows, "statuses": dict(Counter(r["status"] for r in all_rows)),
              "candidate_accepted_starts": previous["candidate_accepted_starts"] + len(admitted_values),
              "candidate_unique_minima": len(independent), "salt_count": len(features),
              "feature_rows": features, "independent_representatives": independent,
              "representative_sources": representatives, "new_accepted_values": admitted_values,
              "local_gate_pass_values": values, "clustering_dispositions": clustering_dispositions,
              "symmetry_aware_comparisons": comparisons, "clustering_sensitivity_A": sensitivity,
              "a5_geometry": {"previous": previous["a5_geometry"], "new_rows": a5_rows},
              "historical_eligible_labels": len(eligible), "historical_eligible_salts": 21,
              "formal_labels": formal, "gas_admitted_labels": gas, "label_dispositions": label_audit,
              "historical_label_exclusions": excluded, "old_labels_preserved": len(preserved),
              "previous_acceptance": str((root / PREVIOUS / "acceptance.json").resolve()),
              "previous_cumulative_acceptance": str((root / PREVIOUS_ROUND / "acceptance.json").resolve()),
              "retained_previous_accepted_runs": sorted(previous_passed),
              "baseline_accepted_runs": sorted(baseline_runs),
              "retained_previous_accepted_all_runs": sorted(previous_all_runs),
              "cumulative_accepted_runs": sorted(cumulative_accepted_runs),
              "outside_this_snapshot_stageB_starts": 42 - len(all_rows),
              "retry_attempts_are_not_new_unique_starts": True,
              "source_hashes": sources,
              "scope": "Original-attempt27-start immutable snapshot of42 StageB;15 other unique starts lie outside this snapshot. Retried attempts are not additional science starts. Cancelled attempts retain raw evidence and are operational outcomes, not chemical success or rejection. This snapshot does not describe the live queue. Gas-phase protocol screens do not prove wavefunction stability or liquid speciation. A3 equal-weight distinct sampled minima, not thermodynamic populations; single-minimum A3 unidentifiable. Formal A0-A6/H1 evaluation not run."}
    require(all(hashlib.sha256(Path(p).read_bytes()).hexdigest() == sha for p, sha in sources.items()),
            "Source drift during build")
    output.mkdir(parents=True)
    fields = list(dict.fromkeys(k for r in features for k in r))
    old.write_csv(output / "features.csv", features, fields)
    for name, data in (("labels.csv", formal), ("gas_admitted_labels.csv", gas)):
        old.write_csv(output / name, data, list(dict.fromkeys(k for r in data for k in r)))
    (output / "baseline_labels.csv").write_bytes(old_labels_raw)
    (output / "acceptance.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n",
                                             encoding="utf-8", newline="\n")
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    result = build(ROOT, args.output)
    print(json.dumps({k: result[k] for k in ("status", "denominator", "statuses", "candidate_accepted_starts",
                                           "candidate_unique_minima", "salt_count")}))
