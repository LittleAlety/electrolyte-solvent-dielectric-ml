"""Review EtSO4 repairs and extend the hash-bound four-salt gas-phase cohort."""
import argparse
import hashlib
import json
import math
import re
from collections import Counter
from itertools import combinations
from pathlib import Path

import audit_live_recovery as geometry
from audit_torsion_recovery import (
    assemble,
    clusters,
    parse_frequencies,
    require,
    stationary_section,
    tensor_values,
    write_csv,
)
from collect_frequency import array_states
from prepare_a5_geometry import describe
from stage_etso4_repair import KEY, SPEC
from stage_torsion_diversity import symmetry_rmsd

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
BASE = Path("outputs/b772_multiconformer_orca")
INPUTS = BASE / "etso4_repair_20261209_inputs"
RECOVERY = BASE / "etso4_repair_20261210_recovery_1433"
PREVIOUS = BASE / "torsion_acceptance_20261208/candidate_v2"
STAGE_REVIEW = BASE / "etso4_repair_20261209"


def build(root, output):
    root, output = Path(root), Path(output)
    require(not output.exists(), "Output must be a new immutable package")
    sources = {}

    def read(path, expected=None):
        path = Path(path).resolve()
        raw = path.read_bytes()
        sha = hashlib.sha256(raw).hexdigest()
        require(expected is None or sha == expected, f"Source hash mismatch: {path}")
        sources[str(path)] = sha
        return raw

    # The reviewed staging package pins both its inputs and the prior admission.
    frozen = json.loads(read(root / STAGE_REVIEW / "ARTIFACT_SHA256.json"))
    for item in frozen["files"]:
        read(item["path"], item["sha256"])
    stage_review = json.loads(read(root / STAGE_REVIEW / "independent_review.json"))
    require(stage_review["verdict"] == "NO_CRITICAL_OR_IMPORTANT_FINDINGS", "Stage review missing")
    inputs, recovery = root / INPUTS, root / RECOVERY
    receipt_raw = read(root / BASE / "etso4_repair_20261209_submission.json")
    require(read(recovery / "receipt.json") == receipt_raw, "Archived receipt differs")
    receipt = json.loads(receipt_raw)
    manifest_raw = read(inputs / "manifest.json", receipt["manifest_sha256"])
    require(read(recovery / "input_manifest.json") == manifest_raw, "Archived manifest differs")
    manifest = json.loads(manifest_raw)
    require(stage_review["reviewed_hashes"][str(INPUTS / "manifest.json").replace("\\", "/")]
            == receipt["manifest_sha256"], "Reviewed stage manifest differs")
    for path, sha in manifest["source_hashes"].items():
        read(path, sha)
    previous = json.loads(read(root / PREVIOUS / "acceptance.json"))
    old_review = json.loads(read(root / BASE / "torsion_acceptance_20261208/independent_review.json"))
    require(old_review["verdict"] == "NO_CRITICAL_OR_IMPORTANT_FINDINGS"
            and (old_review["accepted_starts"], old_review["unique_minima"], old_review["salt_count"])
            == (13, 10, 4), "Unexpected previous reviewed admission")
    for name, sha in old_review["package_hashes"].items():
        read(root / PREVIOUS / name, sha)
    for path, sha in previous["source_hashes"].items():
        read(path, sha)
    labels = read(root / PREVIOUS / "labels.csv", old_review["package_hashes"]["labels.csv"])
    report = json.loads(read(recovery / "report.json"))
    jobs = manifest["jobs"]
    names = [j["run"] for j in jobs]
    require(len(jobs) == len(set(names)) == report["denominator"] == receipt["count"] == 3,
            "Lost three-start denominator")
    require(receipt["job_id"] == report["job_id"] == "5024325"
            and report["manifest_sha256"] == receipt["manifest_sha256"]
            and report["remote_manifest_verified"] is True, "Recovery binding differs")
    require(receipt["array_index"] == {str(i): n for i, n in enumerate(names, 1)}
            and all(re.fullmatch(r"[A-Za-z0-9_-]+", n) for n in names), "Array map differs")
    require(report["local_input_files_verified"] == report["remote_input_files_verified"] == 6,
            "Incomplete input verification")
    records = {r["run"]: r for r in report["runs"]}
    require(len(records) == len(report["runs"]) == 3 and set(records) == set(names),
            "Recovery rows differ")
    states = array_states(read(recovery / "accounting.txt").decode(), "5024325", 3)
    require(set(states) == {"1", "2", "3"}, "Incomplete scheduler evidence")
    originals = {j["inchikey"]: j for j in json.loads(
        read(root / geometry.PACKAGE / "manifest.json"))["jobs"]}
    parser = geometry.load_parser()
    rows, new_values, raw_count = [], [], 0
    for index, job in enumerate(jobs, 1):
        run, record = job["run"], records[job["run"]]
        require(job["inchikey"] == record["inchikey"] == KEY and record["array_index"] == index,
                "Run identity differs")
        require(states[str(index)] == [record["scheduler_state"], record["exit_code"]],
                "Scheduler row differs")
        require(record["remote_inputs_match_manifest"] is True
                and record["output_sha256"] == record["remote_sha256"], "Remote hashes differ")
        folder = recovery / "raw" / run
        require(set(record["output_sha256"]) == {"job.out", "job.hess", "job.xyz", "geom.xyz", "job.inp"},
                "Missing terminal raw evidence")
        for name, sha in record["output_sha256"].items():
            read(folder / name, sha)
            raw_count += 1
        for name, field in (("geom.xyz", "geometry_sha256"), ("job.inp", "input_sha256")):
            require(read(inputs / run / name, job[field]) == read(folder / name), "Recovered input differs")
        require(read(folder / "job.inp") == SPEC, "Electronic input protocol differs")
        reference = job["original_chemistry_reference"]
        require(reference["smiles"] == originals[KEY]["smiles"], "Original graph differs")
        require(manifest["source_hashes"].get(str(Path(reference["source_path"]).resolve()))
                == reference["geometry_sha256"], "Original reference lacks source pin")
        original_raw = read(reference["source_path"], reference["geometry_sha256"])
        require(read(inputs / reference["local_copy"]) == original_raw, "Original copy differs")
        original = geometry.read_xyz(original_raw.decode())
        molecule = geometry.Chem.AddHs(geometry.Chem.MolFromSmiles(reference["smiles"]))
        final = geometry.read_xyz(read(folder / "job.xyz").decode())
        initial = geometry.read_xyz(read(folder / "geom.xyz").decode())
        require(geometry.Chem.MolToInchiKey(geometry.Chem.RemoveHs(molecule)) == KEY
                and original.symbols == initial.symbols == final.symbols == tuple(
                    a.GetSymbol() for a in molecule.GetAtoms()), "Chemical identity or atom order differs")
        text = read(folder / "job.out").decode(errors="replace")
        frequency = parse_frequencies(text, len(original.symbols))
        require(frequency["status"] == record["numerical_status"] == record["status"],
                "Reparsed frequency status differs")
        require(all(record.get(k) == v for k, v in frequency.items() if k != "status"),
                "Reparsed frequency values differ")
        info, proxy = geometry.audit_result(folder, original, molecule)
        protocol = geometry.parse_validated(text, parser(text))
        properties = geometry.parse_output(folder / "job.out")
        protons = geometry.classify_proton_ownership(molecule, original.points, final.points)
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
            and mu_a is not None and mu_b is not None
            and math.isclose(mu_a, mu_b, abs_tol=1e-6, rel_tol=1e-6),
            "hessian_geometry": geometry.hessian_geometry_check(read(folder / "job.hess").decode(), final),
            "original_proton_ownership": not protons,
            "stationary_properties": False,
        }
        stationary, energy = stationary_section(text)
        require(info.get("energy_hartree") == energy, "Corrected stationary energy differs")
        tensor = tensor_values(text, protocol["polarizability_au"])
        values = re.findall(r"Magnitude \(Debye\)\s*:\s*(\S+)", stationary)
        gates["stationary_properties"] = len(values) == 1 and mu_a is not None and math.isclose(
            float(values[0]), mu_a, abs_tol=1e-6, rel_tol=1e-6)
        passed = all(v is True for v in gates.values())
        row = {"run": run, "inchikey": KEY, "gates": gates, "all_gates_pass": passed,
               "status": "LOCAL_GATES_PASS" if passed else "EXCLUDED",
               "reasons": [k for k, v in gates.items() if v is not True],
               "frequency": frequency, "geometry": info, "electronic_protocol": protocol,
               "properties": properties, "proton_ownership_candidates": protons,
               "energy_hartree": energy, "tensor": tensor, "proxy": proxy,
               "raw_hashes": record["output_sha256"]}
        rows.append(row)
        if passed:
            new_values.append({"run": run, "inchikey": KEY, "energy_hartree": energy,
                               "dipole_D": mu_a, "isotropic_polarizability_au": protocol["polarizability_au"],
                               "tensor": tensor, "origin": "new", "native_xyz": str((folder / "job.xyz").resolve()),
                               "log": str((folder / "job.out").resolve())})
    candidates = []
    for old in previous["representatives"]:
        paths = [Path(p) for p in previous["source_hashes"] if Path(p).name == "job.out"
                 and Path(p).parent.name == old["run"]]
        require(len(paths) == 1, "Ambiguous old representative source")
        log_path = paths[0]
        log = read(log_path, previous["source_hashes"][str(log_path)]).decode()
        xyz_path = log_path.with_name("job.xyz")
        read(xyz_path, previous["source_hashes"][str(xyz_path)])
        _, energy = stationary_section(log)
        properties = geometry.parse_output(log_path)
        tensor = tensor_values(log, properties["alpha_iso_au"])
        require(energy == old["energy_hartree"] and properties["dipole_magnitude_D"] == old["dipole_D"]
                and properties["alpha_iso_au"] == old["isotropic_polarizability_au"]
                and tensor == old["tensor"], "Old representative properties differ")
        candidates.append({**old, "origin": "existing", "native_xyz": str(xyz_path.resolve()),
                           "log": str(log_path.resolve())})
    candidates += new_values
    require(len({r["run"] for r in candidates}) == len(candidates), "Duplicate representative run")
    definition = root / "outputs/b773_corrected_transfer/a5_definition_20261207"
    proof_path = root / "outputs/b779_multiscale_evaluation/final/closure_20261207/round6/a5_source_proof.json"
    proof = json.loads(read(proof_path, sources[str(proof_path.resolve())]))
    for name in ("protocol.json", "BaseFeatures.fdef"):
        read(definition / name, proof[str((definition / name).resolve())])
    a5_protocol = json.loads(read(definition / "protocol.json"))
    features, comparisons, sensitivity, a5_rows = [], [], {}, []
    representatives, independent = {}, []
    for key in sorted({v["inchikey"] for v in candidates}):
        mol = geometry.Chem.AddHs(geometry.Chem.MolFromSmiles(originals[key]["smiles"]))
        values = sorted((v for v in candidates if v["inchikey"] == key),
                        key=lambda v: (v["origin"] != "existing", v["run"]))
        points = {}
        for v in values:
            xyz = geometry.read_xyz(read(v["native_xyz"]).decode())
            require(xyz.symbols == tuple(a.GetSymbol() for a in mol.GetAtoms()), "Old/new atom order differs")
            points[v["run"]] = xyz.points
        distances = {}
        for a, b in combinations(values, 2):
            rmsd = symmetry_rmsd(mol, points[a["run"]], points[b["run"]])
            require(math.isfinite(rmsd), "Nonfinite symmetry RMSD")
            distances[frozenset((a["run"], b["run"]))] = rmsd
            comparisons.append({"inchikey": key, "a": a["run"], "b": b["run"], "heavy_atom_rmsd_A": rmsd,
                                "same_cluster_at_A": {str(t): rmsd < t for t in (.05, .1, .2)}})
        grouped = {str(t): clusters([v["run"] for v in values], distances, t) for t in (.05, .1, .2)}
        require(grouped["0.05"] == grouped["0.1"] == grouped["0.2"], "Threshold-sensitive clustering")
        sensitivity[key] = grouped
        lookup = {v["run"]: v for v in values}
        selected = [min((lookup[n] for n in g), key=lambda v: (v["energy_hartree"], v["run"]))
                    for g in grouped["0.1"]]
        independent += selected
        lowest = min(selected, key=lambda v: (v["energy_hartree"], v["run"]))
        prior = next(r for r in previous["feature_rows"] if r["inchikey"] == key)
        a5 = describe(mol, points[lowest["run"]], definition)
        a5_rows.append({"inchikey": key, "selected_run": lowest["run"], **a5})
        features.append({"inchikey": key, "n_accepted_starts": prior["n_accepted_starts"]
                         + sum(v["origin"] == "new" for v in values), "n_unique_minima": len(selected),
                         **assemble(selected), **lowest["tensor"], "A4_trace_check": True,
                         **{k: a5[k] for k in ("A5_COM_A", "A5_nearest_contact_A", "A5_hbond_proxy_count")}})
        representatives[key] = {"log": lowest["log"], "native_xyz": lowest["native_xyz"]}
    result = {"schema": "b772.etso4_local_acceptance/v1", "job_id": "5024325",
              "status": "PENDING_INDEPENDENT_REVIEW", "denominator": 3, "raw_files_verified": raw_count,
              "runs": rows, "statuses": dict(Counter(r["status"] for r in rows)),
              "candidate_accepted_starts": 13 + len(new_values), "candidate_unique_minima": len(independent),
              "salt_count": len(features), "feature_rows": features, "representative_sources": representatives,
              "a5_geometry": {"rows": a5_rows, "protocol": a5_protocol,
                              "constant_features": [k for k in ("A5_COM_A", "A5_nearest_contact_A", "A5_hbond_proxy_count")
                                                    if len({r[k] for r in a5_rows}) == 1]},
              "independent_representatives": independent, "symmetry_aware_comparisons": comparisons,
              "clustering_sensitivity_A": sensitivity, "previous_acceptance": str((root / PREVIOUS / "acceptance.json").resolve()),
              "source_hashes": sources,
              "scope": "Closed-shell protocol and gas-phase geometry/frequency screens, not wavefunction stability or liquid speciation. A3 is an equal-weight descriptor of distinct sampled minima, not thermodynamic populations. Formal A0-A6 common-cohort evaluation not run. All historical failures retained."}
    require(all(hashlib.sha256(Path(p).read_bytes()).hexdigest() == sha for p, sha in sources.items()),
            "Source drift during build")
    output.mkdir(parents=True)
    write_csv(output / "features.csv", features, list(features[0]))
    (output / "labels.csv").write_bytes(labels)
    (output / "acceptance.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n",
                                            encoding="utf8", newline="\n")
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    result = build(ROOT, args.output)
    print(json.dumps({k: result[k] for k in ("statuses", "candidate_accepted_starts",
                                           "candidate_unique_minima", "salt_count")}))
