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

import audit_etso4_recovery as old
from stage_historical_expansion import IDENT, LABELS, LEDGER, SPEC, cohort

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
BASE = Path("outputs/b772_multiconformer_orca")
PREVIOUS = BASE / "etso4_acceptance_20261210/candidate_v2"
RECOVERY = BASE / "historical_expansion_20261211_recovery_133804"
BASELINE_SHA = "afe8b709f9255b96eda8f9578e83b2fa2ca752a2185c6a3f0347a13bb8eb9797"
BASELINE_REVIEW_SHA = "330da91c033650f0f039a13f87a69b8095d86f21d216c0fe5b82878d83a82fe3"
SNAPSHOTS = (
    ("batch1", 12, "16b15034694abf11e9b2ab082c8e2cf70611afd91b8e2a6651cdca4eb0740f7c",
     "5a8d13e56754acc8cf26b8de4f9640584745396c64ccd85b111dd142e82a9020",
     "426bb7e60cc9b3c87ff93b10e9160f1a7cdf56161e64d2904d1d61b4a5ca939f"),
    ("batch2_chunk1", 4, "7786b02a3ec227f386d5c41eece15f0cd575474bb8d6ca47cf8845a0468b1901",
     "bda5815e086846730ea5ef5ca07cec52b5411010dd89403077767ce59a3568db",
     "9436c9cb72a4bd38c63d1024a9ec10f543b60264ea8843fafde02a14fc0d0830"),
)
require = old.require


def descriptors(selected):
    result = old.assemble(selected)
    if len(selected) < 2:
        for key in ("A3_dipole_sigma", "A3_S_mu", "A3_alpha_sigma"):
            result[key] = ""
    result["formal_common7arm_eligible"] = len(selected) >= 2 and all(
        result.get(k) not in (None, "") for k in ("A3_dipole_sigma", "A3_S_mu", "A3_alpha_sigma"))
    return result


def verified_frequency(text, atoms, record):
    frequency = old.parse_frequencies(text, atoms)
    require(frequency["status"] == record["numerical_status"] == record["status"],
            "Reparsed frequency status differs")
    require(all(record.get(k) == v for k, v in frequency.items() if k != "status"),
            "Reparsed frequency values differ")
    return frequency


def distinct(values, molecule, points):
    """Select stable complete-link clusters without counting duplicate starts twice."""
    distances, comparisons = {}, []
    for a, b in combinations(values, 2):
        rmsd = old.symmetry_rmsd(molecule, points[a["run"]], points[b["run"]])
        require(math.isfinite(rmsd), "Nonfinite symmetry RMSD")
        distances[frozenset((a["run"], b["run"]))] = rmsd
        comparisons.append({"a": a["run"], "b": b["run"], "heavy_atom_rmsd_A": rmsd})
    grouped = {str(t): old.clusters([v["run"] for v in values], distances, t) for t in (.05, .1, .2)}
    require(grouped["0.05"] == grouped["0.1"] == grouped["0.2"], "Threshold-sensitive clustering")
    lookup = {v["run"]: v for v in values}
    selected = [min((lookup[n] for n in group), key=lambda v: (v["energy_hartree"], v["run"]))
                for group in grouped["0.1"]]
    return selected, comparisons, grouped


def terminal_result(folder, original, molecule, record, read):
    """Scientific failures retain their reasons; byte/identity binding fails closed."""
    raw = record["output_sha256"]
    missing = sorted({"job.out", "job.hess", "job.xyz", "geom.xyz", "job.inp"} - set(raw))
    if missing:
        return {"status": "EXCLUDED", "all_gates_pass": False,
                "reasons": ["MISSING_TERMINAL_RAW:" + ",".join(missing)], "raw_hashes": raw}, None
    final = old.geometry.read_xyz(read(folder / "job.xyz").decode())
    require(final.symbols == original.symbols, "Terminal atom order differs")
    text = read(folder / "job.out").decode(errors="replace")
    frequency = verified_frequency(text, len(original.symbols), record)
    info, proxy = old.geometry.audit_result(folder, original, molecule)
    protocol = old.geometry.parse_validated(text, old.geometry.load_parser()(text))
    properties = old.geometry.parse_output(folder / "job.out")
    protons = old.geometry.classify_proton_ownership(molecule, original.points, final.points)
    charges = re.findall(r"Total Charge\s+Charge\s+\.{4}\s+(-?\d+)", text)
    spins = re.findall(r"Multiplicity\s+Mult\s+\.{4}\s+(\d+)", text)
    mu_a, mu_b = properties["dipole_magnitude_D"], protocol["dipole_D"]
    gates = {
        "scheduler": record["scheduler_state"] == "COMPLETED" and record["exit_code"] == "0:0",
        "frequency": frequency["status"] == "NUMERICAL_MINIMUM_SCREEN_PASS",
        "geometry": info["status"] == "ACCEPTED_GEOMETRY_PROXY",
        "electronic_protocol": protocol["status"] == "ACCEPTED",
        "orca_version": "Program Version 6.1.1" in text,
        "printed_charge_spin": bool(charges and spins) and set(charges) == {"0"} and set(spins) == {"1"},
        "dipole_parsers": properties["dipole_unit_consistent"] is True
        and mu_a is not None and mu_b is not None and math.isclose(mu_a, mu_b, abs_tol=1e-6, rel_tol=1e-6),
        "hessian_geometry": old.geometry.hessian_geometry_check(read(folder / "job.hess").decode(), final),
        "original_proton_ownership": not protons, "stationary_properties": False,
    }
    tensor, energy = None, None
    if gates["geometry"] and gates["electronic_protocol"]:
        try:
            stationary, energy = old.stationary_section(text)
            require(info.get("energy_hartree") == energy, "Corrected stationary energy differs")
            tensor = old.tensor_values(text, protocol["polarizability_au"])
            values = re.findall(r"Magnitude \(Debye\)\s*:\s*(\S+)", stationary)
            gates["stationary_properties"] = len(values) == 1 and mu_a is not None and math.isclose(
                float(values[0]), mu_a, abs_tol=1e-6, rel_tol=1e-6)
        except (ValueError, TypeError):
            gates["stationary_properties"] = False
    passed = all(v is True for v in gates.values())
    row = {"gates": gates, "all_gates_pass": passed, "status": "LOCAL_GATES_PASS" if passed else "EXCLUDED",
           "reasons": [k for k, v in gates.items() if v is not True], "frequency": frequency,
           "geometry": info, "electronic_protocol": protocol, "properties": properties,
           "proton_ownership_candidates": protons, "energy_hartree": energy, "tensor": tensor,
           "proxy": proxy, "raw_hashes": raw}
    value = {"energy_hartree": energy, "dipole_D": mu_a,
             "isotropic_polarizability_au": protocol["polarizability_au"], "tensor": tensor,
             "origin": "new", "native_xyz": str((folder / "job.xyz").resolve()),
             "log": str((folder / "job.out").resolve())} if passed else None
    return row, value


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
    old_labels_raw = read(root / PREVIOUS / "labels.csv", review["package_hashes"]["labels.csv"])
    old_labels = rows(old_labels_raw)
    original_jobs = {j["inchikey"]: j for j in json.loads(
        read(root / old.geometry.PACKAGE / "manifest.json"))["jobs"]}
    all_rows, values, molecules, raw_count = [], [], {}, 0
    batch_evidence = []
    for batch, count, receipt_sha, review_sha, report_sha in SNAPSHOTS:
        stage = BASE / ("historical_expansion_20261210_" + batch)
        inputs, recovery = root / (str(stage) + "_inputs"), root / RECOVERY / batch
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
        states = old.array_states(read(recovery / "accounting.txt").decode(), receipt["job_id"], count)
        require(set(states) == {str(i) for i in range(1, count + 1)}, "Incomplete scheduler evidence")
        batch_evidence.append({"batch": batch, "job_id": receipt["job_id"], "denominator": count,
                               "report_sha256": report_sha, "checked_at": report["checked_at"]})
        for index, job in enumerate(jobs, 1):
            run, key = job["run"], job["inchikey"]
            require(run == f"{key}_{job['orientation']}", "Run identity differs")
            record = records[run]
            require(record["inchikey"] == key and record["array_index"] == index, "Record identity differs")
            require(states[str(index)] == [record["scheduler_state"], record["exit_code"]], "Scheduler row differs")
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
                require(record["scheduler_state"] in {"RUNNING", "PENDING", "CONFIGURING", "COMPLETING"}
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
            result, value = terminal_result(folder, original, mol, record, read)
            all_rows.append({"run": run, "inchikey": key, "batch": batch, "array_index": index,
                             "scheduler_state": record["scheduler_state"], "exit_code": record["exit_code"], **result})
            if value is not None:
                values.append({"run": run, "inchikey": key, **value})
    require(len(all_rows) == len({r["run"] for r in all_rows}) == 16, "Lost snapshot denominator")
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
    comparisons, sensitivity, a5_rows = [], {}, []
    for key in sorted({v["inchikey"] for v in values}):
        group = sorted((v for v in values if v["inchikey"] == key), key=lambda v: v["run"])
        points = {v["run"]: old.geometry.read_xyz(read(v["native_xyz"]).decode()).points for v in group}
        selected, compared, grouped = distinct(group, molecules[key], points)
        sensitivity[key] = grouped
        comparisons += [{"inchikey": key, **r} for r in compared]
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
    result = {"schema": "b772.historical_partial_acceptance/v1", "status": "PENDING_INDEPENDENT_REVIEW",
              "denominator": len(all_rows), "snapshot_batches": batch_evidence, "raw_files_verified": raw_count,
              "runs": all_rows, "statuses": dict(Counter(r["status"] for r in all_rows)),
              "candidate_accepted_starts": previous["candidate_accepted_starts"] + len(values),
              "candidate_unique_minima": len(independent), "salt_count": len(features),
              "feature_rows": features, "independent_representatives": independent,
              "representative_sources": representatives, "new_accepted_values": values,
              "symmetry_aware_comparisons": comparisons, "clustering_sensitivity_A": sensitivity,
              "a5_geometry": {"previous": previous["a5_geometry"], "new_rows": a5_rows},
              "historical_eligible_labels": len(eligible), "historical_eligible_salts": 21,
              "formal_labels": formal, "gas_admitted_labels": gas, "label_dispositions": label_audit,
              "historical_label_exclusions": excluded, "old_labels_preserved": len(preserved),
              "previous_acceptance": str((root / PREVIOUS / "acceptance.json").resolve()),
              "source_hashes": sources,
              "scope": "Partial16-start snapshot; later submissions and full42 StageB outcomes are outside snapshot. Gas-phase protocol screens do not prove wavefunction stability or liquid speciation. A3 equal-weight distinct sampled minima, not thermodynamic populations; single-minimum A3 unidentifiable. Formal A0-A6/H1 evaluation not run."}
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
