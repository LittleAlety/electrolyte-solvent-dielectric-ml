"""Verify a local torsion recovery and prepare independently reviewable features.

No remote calls, submissions, fitting, or changes to existing admissions. Generated
features remain a candidate package until an independent review binds their hashes.
"""
import argparse
import hashlib
import json
import math
import re
import sys
from collections import Counter
from itertools import combinations
from pathlib import Path

import audit_live_recovery as geometry
from stage_torsion_diversity import SPEC, symmetry_rmsd

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
sys.path.insert(0, str(ROOT / "scripts/b773_corrected_transfer"))
sys.path.insert(0, str(ROOT / "scripts/b770_geometry_remediation"))
from assemble_corrected_features import assemble, write_csv
from collect_frequency import array_states, parse_frequencies
from prepare_transfer import tensor_values


def require(condition, message):
    if not condition:
        raise ValueError(message)


def stationary_section(text):
    parts = text.split("FINAL ENERGY EVALUATION AT THE STATIONARY POINT")
    require(len(parts) == 2, "Expected one stationary-point evaluation")
    tail = parts[1].split("ORCA NUMERICAL FREQUENCIES", 1)[0]
    require("SCF CONVERGED AFTER" in tail, "Missing stationary-point SCF")
    values = re.findall(r"FINAL SINGLE POINT ENERGY\s+([-+0-9.eEdD]+)", tail)
    require(len(values) == 1, "Ambiguous stationary-point corrected energy")
    energy = float(values[0].replace("D", "E").replace("d", "e"))
    require(math.isfinite(energy), "Nonfinite stationary energy")
    return tail, energy


def clusters(names, distances, threshold):
    """Deterministic complete-link grouping: never merge via a distant bridge."""
    result = []
    for name in names:
        group = next((g for g in result if all(
            distances[frozenset((name, other))] < threshold for other in g)), None)
        if group is None:
            result.append([name])
        else:
            group.append(name)
    return result


def build(root, inputs, recovery, base, output):
    root, inputs, recovery, base, output = map(Path, (root, inputs, recovery, base, output))
    require(not output.exists(), "Output must be a new immutable package")
    sources = {}

    def read(path, expected=None):
        path = Path(path).resolve()
        raw = path.read_bytes()
        sha = hashlib.sha256(raw).hexdigest()
        require(expected is None or sha == expected, f"Source hash mismatch: {path}")
        sources[str(path)] = sha
        return raw

    report = json.loads(read(recovery / "report.json"))
    receipt_path = inputs.with_name(inputs.name.replace("_inputs", "_submission.json"))
    receipt_raw = read(receipt_path)
    require(read(recovery / "receipt.json") == receipt_raw, "Archived receipt differs")
    receipt = json.loads(receipt_raw)
    manifest_raw = read(inputs / "manifest.json", receipt["manifest_sha256"])
    require(read(recovery / "input_manifest.json") == manifest_raw, "Archived manifest differs")
    manifest = json.loads(manifest_raw)
    jobs = manifest["jobs"]
    for path, sha in manifest["source_hashes"].items():
        read(path, sha)
    names = [j["run"] for j in jobs]
    require(len(jobs) == len(set(names)) == report["denominator"] == receipt["count"] == 8,
            "Lost eight-start denominator")
    require(all(re.fullmatch(r"[A-Z0-9-]+_torsion_[12]", n) for n in names), "Unsafe run name")
    require(receipt["array_index"] == {str(i): n for i, n in enumerate(names, 1)},
            "Array mapping differs")
    require(report["job_id"] == receipt["job_id"] and report["remote_manifest_verified"] is True
            and report["manifest_sha256"] == receipt["manifest_sha256"], "Report binding differs")
    require(report["local_input_files_verified"] == report["remote_input_files_verified"] == 16,
            "Incomplete input verification")
    records = {r["run"]: r for r in report["runs"]}
    require(len(records) == len(report["runs"]) == 8 and set(records) == set(names),
            "Recovery rows differ")
    states = array_states(read(recovery / "accounting.txt").decode(), receipt["job_id"], 8)
    require(set(states) == {str(i) for i in range(1, 9)}, "Incomplete scheduler evidence")
    prior = json.loads(read(base / "admission.json", manifest["source_hashes"][
        str((base / "admission.json").resolve())]))
    require((prior["accepted_starts"], prior["unique_minima"], prior["salt_count"]) == (7, 4, 4),
            "Unexpected existing cohort")
    # Recheck every source recorded in the prior reviewed cohort.
    for path, sha in prior["source_hashes"].items():
        read(path, sha)
    proof_path = root / "outputs/b779_multiscale_evaluation/final/closure_20261207/round6/a5_source_proof.json"
    proof = json.loads(read(proof_path, manifest["source_hashes"][str(proof_path.resolve())]))
    labels_path = (base / "labels.csv").resolve()
    labels = read(labels_path, proof[str(labels_path)])
    original_jobs = {j["inchikey"]: j for j in json.loads(
        read(root / geometry.PACKAGE / "manifest.json"))["jobs"]}
    parser = geometry.load_parser()
    rows, candidates, models, original_by_key = [], {}, {}, {}
    raw_count = 0
    for index, job in enumerate(jobs, 1):
        run, key = job["run"], job["inchikey"]
        record = records[run]
        require(record["inchikey"] == key and record["array_index"] == index, "Run identity differs")
        require(states[str(index)] == [record["scheduler_state"], record["exit_code"]],
                "Scheduler row differs")
        require(record["remote_inputs_match_manifest"] is True
                and record["output_sha256"] == record["remote_sha256"], "Remote hashes differ")
        folder = recovery / "raw" / run
        raw_files = record["output_sha256"]
        require(set(raw_files) <= {"job.out", "job.hess", "job.xyz", "job.inp", "geom.xyz"}
                and {"job.out", "job.inp", "geom.xyz", "job.xyz"} <= set(raw_files),
                "Unexpected or missing raw files")
        for name, sha in raw_files.items():
            read(folder / name, sha)
            raw_count += 1
        for name, field in (("geom.xyz", "geometry_sha256"), ("job.inp", "input_sha256")):
            payload = read(inputs / run / name, job[field])
            require(read(folder / name) == payload, "Recovered input differs")
        require(read(folder / "job.inp") == SPEC, "Unexpected electronic input protocol")
        reference = job["original_chemistry_reference"]
        require(reference["smiles"] == original_jobs[key]["smiles"], "Original source graph differs")
        reference_path = str(Path(reference["source_path"]).resolve())
        require(manifest["source_hashes"].get(reference_path) == reference["geometry_sha256"],
                "Original reference lacks source pin")
        original_raw = read(reference_path, reference["geometry_sha256"])
        require(read(inputs / reference["local_copy"]) == original_raw, "Original reference differs")
        original = geometry.read_xyz(original_raw.decode())
        molecule = geometry.Chem.AddHs(geometry.Chem.MolFromSmiles(reference["smiles"]))
        require(geometry.Chem.MolToInchiKey(geometry.Chem.RemoveHs(molecule)) == key,
                "Source InChIKey differs")
        initial = geometry.read_xyz(read(folder / "geom.xyz").decode())
        final = geometry.read_xyz(read(folder / "job.xyz").decode())
        require(original.symbols == initial.symbols == final.symbols == tuple(
            a.GetSymbol() for a in molecule.GetAtoms()), "Atom order differs")
        models[key], original_by_key[key] = molecule, original
        text = read(folder / "job.out").decode(errors="replace")
        frequencies = parse_frequencies(text, len(original.symbols))
        require(frequencies["status"] == record["numerical_status"], "Frequency status differs")
        for field, value in frequencies.items():
            if field != "status":
                require(record.get(field) == value, "Reparsed frequency evidence differs")
        info, proxy = geometry.audit_result(folder, original, molecule)
        protocol = geometry.parse_validated(text, parser(text))
        properties = geometry.parse_output(folder / "job.out")
        protons = geometry.classify_proton_ownership(molecule, original.points, final.points)
        charges = re.findall(r"Total Charge\s+Charge\s+\.{4}\s+(-?\d+)", text)
        spins = re.findall(r"Multiplicity\s+Mult\s+\.{4}\s+(\d+)", text)
        mu_a, mu_b = properties["dipole_magnitude_D"], protocol["dipole_D"]
        gates = {
            "scheduler": record["scheduler_state"] == "COMPLETED" and record["exit_code"] == "0:0",
            "frequency": frequencies["status"] == "NUMERICAL_MINIMUM_SCREEN_PASS",
            "geometry": info["status"] == "ACCEPTED_GEOMETRY_PROXY",
            "electronic_protocol": protocol["status"] == "ACCEPTED",
            "orca_version": "Program Version 6.1.1" in text,
            "printed_charge_spin": bool(charges and spins) and set(charges) == {"0"}
            and set(spins) == {"1"},
            "dipole_parsers": properties["dipole_unit_consistent"] is True
            and mu_a is not None and mu_b is not None
            and math.isclose(mu_a, mu_b, abs_tol=1e-6, rel_tol=1e-6),
            "hessian_geometry": False,
            "original_proton_ownership": not protons,
            "stationary_properties": False,
        }
        tensor, energy = None, None
        if gates["geometry"]:
            stationary, energy = stationary_section(text)
            require(energy == info["energy_hartree"], "Corrected stationary energy differs")
            if protocol["polarizability_au"] is not None:
                tensor = tensor_values(text, protocol["polarizability_au"])
                values = re.findall(r"Magnitude \(Debye\)\s*:\s*(\S+)", stationary)
                gates["stationary_properties"] = len(values) == 1 and math.isclose(
                    float(values[0]), mu_a, abs_tol=1e-6, rel_tol=1e-6)
        if "job.hess" in raw_files and gates["geometry"]:
            gates["hessian_geometry"] = geometry.hessian_geometry_check(
                read(folder / "job.hess").decode(), final)
        reason = [k for k, v in gates.items() if v is not True]
        if "The optimization did not converge but reached the maximum" in text:
            reason.append("OPTIMIZATION_MAX_CYCLES_NO_FREQUENCY")
        accepted = not reason
        row = {"run": run, "inchikey": key, "gates": gates, "all_gates_pass": accepted,
               "status": "LOCAL_GATES_PASS" if accepted else "EXCLUDED",
               "reasons": reason, "frequency": frequencies, "geometry": info,
               "electronic_protocol": protocol, "properties": properties,
               "proton_ownership_candidates": protons, "raw_hashes": raw_files,
               "energy_hartree": energy, "tensor": tensor, "proxy": proxy}
        rows.append(row)
        if accepted:
            candidates[run] = {"run": run, "inchikey": key, "energy_hartree": energy,
                               "dipole_D": mu_a,
                               "isotropic_polarizability_au": protocol["polarizability_au"],
                               "tensor": tensor, "points": final.points, "origin": "new"}

    # Old representatives are retained and their native geometries are pinned by
    # the torsion manifest. Corrected energies are reparsed, never taken from SCF Total Energy.
    for key, ref in prior["representative_sources"].items():
        job = next(j for j in jobs if j["inchikey"] == key)
        require(Path(ref["native_xyz"]).resolve() == Path(job["parent_native_path"]).resolve(),
                "Old representative differs from torsion parent")
        xyz = geometry.read_xyz(read(ref["native_xyz"], job["parent_native_sha256"]).decode())
        log = read(ref["log"], prior["source_hashes"][str(Path(ref["log"]))]).decode()
        _, energy = stationary_section(log)
        info, _ = geometry.audit_result(Path(ref["log"]).parent, original_by_key[key], models[key])
        require(info["status"] == "ACCEPTED_GEOMETRY_PROXY" and energy == info["energy_hartree"],
                "Old representative geometry/energy changed")
        properties = geometry.parse_output(Path(ref["log"]))
        tensor = tensor_values(log, properties["alpha_iso_au"])
        name = Path(ref["log"]).parent.name
        require(name not in candidates, "Duplicate old/new run name")
        candidates[name] = {"run": name, "inchikey": key, "energy_hartree": energy,
                            "dipole_D": properties["dipole_magnitude_D"],
                            "isotropic_polarizability_au": properties["alpha_iso_au"],
                            "tensor": tensor, "points": xyz.points, "origin": "existing"}
    comparisons, features, sensitivity = [], [], {}
    for key in sorted(models):
        values = sorted((v for v in candidates.values() if v["inchikey"] == key),
                        key=lambda v: (v["origin"] != "existing", v["run"]))
        distances = {}
        for a, b in combinations(values, 2):
            rmsd = symmetry_rmsd(models[key], a["points"], b["points"])
            require(math.isfinite(rmsd), "Nonfinite symmetry RMSD")
            distances[frozenset((a["run"], b["run"]))] = rmsd
            comparisons.append({"inchikey": key, "a": a["run"], "b": b["run"],
                                "heavy_atom_rmsd_A": rmsd,
                                "same_cluster_at_A": {str(t): rmsd < t for t in (.05, .1, .2)}})
        grouped = {str(t): clusters([v["run"] for v in values], distances, t) for t in (.05, .1, .2)}
        sensitivity[key] = grouped
        require(grouped["0.05"] == grouped["0.1"] == grouped["0.2"],
                "Threshold-sensitive clustering requires further review")
        selected = [min((candidates[n] for n in g), key=lambda v: (v["energy_hartree"], v["run"]))
                    for g in grouped["0.1"]]
        lowest = min(selected, key=lambda v: (v["energy_hartree"], v["run"]))
        old = next(r for r in prior["feature_rows"] if r["inchikey"] == key)
        features.append({"inchikey": key,
                         "n_accepted_starts": old["n_accepted_starts"] + sum(v["origin"] == "new" for v in values),
                         "n_unique_minima": len(selected), **assemble(selected), **lowest["tensor"],
                         "A4_trace_check": True})
    result = {"schema": "b772.torsion_local_acceptance/v1", "job_id": receipt["job_id"],
              "status": "PENDING_INDEPENDENT_REVIEW", "denominator": 8,
              "raw_files_verified": raw_count, "runs": rows,
              "statuses": dict(Counter(r["status"] for r in rows)),
              "candidate_accepted_starts": prior["accepted_starts"] + sum(r["all_gates_pass"] for r in rows),
              "candidate_unique_minima": sum(r["n_unique_minima"] for r in features),
              "salt_count": len(features), "feature_rows": features,
              "symmetry_aware_comparisons": comparisons, "clustering_sensitivity_A": sensitivity,
              "representatives": [{k: v for k, v in c.items() if k != "points"} for c in candidates.values()],
              "source_hashes": sources,
              "scope": "Closed-shell r2SCAN-3c gas-phase protocol and geometry screens; no wavefunction stability proof, liquid speciation, exhaustive conformer ensemble, or formal A0-A6 evaluation. A3 uses equal-weight distinct minima, not thermodynamic populations. Existing admission/status snapshots unchanged."}
    require(all(hashlib.sha256(Path(p).read_bytes()).hexdigest() == sha for p, sha in sources.items()),
            "Source drift during audit")
    output.mkdir(parents=True)
    write_csv(output / "features.csv", features, list(features[0]))
    (output / "labels.csv").write_bytes(labels)
    (output / "acceptance.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n",
                                            encoding="utf8", newline="\n")
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path, required=True)
    parser.add_argument("--recovery", type=Path, required=True)
    parser.add_argument("--base", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    result = build(ROOT, args.inputs, args.recovery, args.base, args.output)
    print(json.dumps({k: result[k] for k in ("statuses", "candidate_accepted_starts",
                                           "candidate_unique_minima", "salt_count")}))
