"""Stage two saddle displacements and one nonstationary EtSO4 continuation."""
import argparse
import hashlib
import json
import sys
from pathlib import Path

import audit_live_recovery as geometry
import numpy as np
from audit_pair_geometries import MAX_NONBOND_RATIO, charged_fragments, topology_diagnostics
from postprocess_orca import final_cartesian

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
sys.path.insert(0, str(ROOT / "scripts/b770_geometry_remediation"))
from collect_frequency import array_states, parse_frequencies
from stage_saddle_remediation import MAX_ATOM_DISPLACEMENT_A, SPEC, displacement

KEY = "VRFOKYHDLYBVAL-UHFFFAOYSA-M"
BASE = Path("outputs/b772_multiconformer_orca")
REVIEWED = BASE / "torsion_acceptance_20261208"
RECOVERY = BASE / "torsion_diversity_20261208_recovery_1105"
INPUTS = BASE / "torsion_diversity_20261207_retry1_inputs"


def require(value, message):
    if not value:
        raise ValueError(message)


def stage(root, output):
    root, output = Path(root), Path(output)
    require(not output.exists(), "Output must be a new immutable stage")
    sources = {}

    def read(path, expected=None):
        path = Path(path).resolve()
        raw = path.read_bytes()
        sha = hashlib.sha256(raw).hexdigest()
        require(expected is None or expected == sha, f"Source hash mismatch: {path}")
        sources[str(path)] = sha
        return raw

    progress = json.loads(read(root / REVIEWED / "progress.json"))
    review = json.loads(read(root / REVIEWED / "independent_review.json", progress["review"]["sha256"]))
    require(review["verdict"] == "NO_CRITICAL_OR_IMPORTANT_FINDINGS"
            and review["package_status"] == "LOCAL_BATCH_ACCEPTANCE_REVIEWED", "Review missing")
    require((review["accepted_starts"], review["unique_minima"], review["salt_count"]) == (13, 10, 4),
            "Unexpected reviewed cohort")
    package = root / REVIEWED / "candidate_v2"
    for name, sha in review["package_hashes"].items():
        read(package / name, sha)
    acceptance = json.loads(read(package / "acceptance.json"))
    for path, sha in acceptance["source_hashes"].items():
        read(path, sha)
    recovery, inputs = root / RECOVERY, root / INPUTS
    report = json.loads(read(recovery / "report.json"))
    receipt = json.loads(read(recovery / "receipt.json"))
    manifest_raw = read(recovery / "input_manifest.json", receipt["manifest_sha256"])
    require(read(inputs / "manifest.json") == manifest_raw, "Input manifest differs")
    manifest = json.loads(manifest_raw)
    require(report["job_id"] == receipt["job_id"] == acceptance["job_id"] == "4982148"
            and report["remote_manifest_verified"] is True
            and report["manifest_sha256"] == receipt["manifest_sha256"], "Recovery binding differs")
    jobs = manifest["jobs"]
    require(len(jobs) == len(report["runs"]) == report["denominator"] == receipt["count"] == 8
            and len({r["run"] for r in report["runs"]}) == 8, "Lost parent denominator")
    require(receipt["array_index"] == {str(i): j["run"] for i, j in enumerate(jobs, 1)},
            "Parent array map differs")
    states = array_states(read(recovery / "accounting.txt").decode(), "4982148", 8)
    raw_count = 0
    for index, (job, row) in enumerate(zip(jobs, report["runs"], strict=True), 1):
        require(row["run"] == job["run"] and row["inchikey"] == job["inchikey"]
                and row["array_index"] == index and states[str(index)] == ["COMPLETED", "0:0"]
                and row["scheduler_state"] == "COMPLETED" and row["exit_code"] == "0:0",
                "Parent scheduler/run identity differs")
        require(row["output_sha256"] == row["remote_sha256"]
                and row["remote_inputs_match_manifest"] is True, "Raw remote binding differs")
        for name, sha in row["output_sha256"].items():
            read(recovery / "raw" / row["run"] / name, sha)
            raw_count += 1
    require(raw_count == 39, "Unexpected parent raw denominator")
    references = [j for j in jobs if j["inchikey"] == KEY]
    require(len(references) == 2, "EtSO4 parent count differs")
    reference = references[0]["original_chemistry_reference"]
    require(all(j["original_chemistry_reference"] == reference for j in references),
            "Conflicting original chemistry references")
    original_raw = read(reference["source_path"], reference["geometry_sha256"])
    require(manifest["source_hashes"].get(str(Path(reference["source_path"]).resolve()))
            == reference["geometry_sha256"], "Original reference lacks source pin")
    require(read(inputs / reference["local_copy"]) == original_raw, "Original local copy differs")
    original = geometry.read_xyz(original_raw.decode())
    molecule = geometry.Chem.AddHs(geometry.Chem.MolFromSmiles(reference["smiles"]))
    require(geometry.Chem.MolToInchiKey(geometry.Chem.RemoveHs(molecule)) == KEY
            and original.symbols == tuple(a.GetSymbol() for a in molecule.GetAtoms()), "Source graph differs")
    first, second = [recovery / "raw" / f"{KEY}_torsion_{i}" for i in (1, 2)]
    text = read(first / "job.out").decode()
    final = geometry.read_xyz(read(first / "job.xyz").decode())
    numerical = parse_frequencies(text, len(final.symbols))
    require(numerical["status"] == "REJECTED_IMAGINARY_MODE"
            and numerical["imaginary_below_minus_20_cm_inverse"] == [-50.61],
            "Expected one EtSO4 saddle mode")
    info, _ = geometry.audit_result(first, original, molecule)
    protocol = geometry.parse_validated(text, geometry.load_parser()(text))
    require(info["status"] == "ACCEPTED_GEOMETRY_PROXY" and protocol["status"] == "ACCEPTED",
            "Saddle parent geometry/protocol differs")
    geometry.hessian_geometry_check(read(first / "job.hess").decode(), final)
    symbols, center, mode, index, frequency = displacement(
        read(first / "job.hess").decode(), read(first / "job.xyz").decode(), -50.61)
    require(index == 6 and tuple(symbols) == original.symbols
            and np.allclose(center, final.points, rtol=0, atol=1e-12), "Wrong saddle source")
    require(abs(np.linalg.norm(mode, axis=1).max() - MAX_ATOM_DISPLACEMENT_A) < 1e-12,
            "Wrong displacement amplitude")
    last_text = read(second / "job.out").decode()
    last_raw = read(second / "job.xyz")
    last = geometry.read_xyz(last_raw.decode())
    last_cart = final_cartesian(last_text)
    require("The optimization did not converge but reached the maximum" in last_text
            and "THE OPTIMIZATION HAS CONVERGED" not in last_text
            and parse_frequencies(last_text, len(last.symbols))["status"] == "MISSING_FREQUENCY_SECTION",
            "Expected maximum-cycle nonstationary restart")
    require(last_cart is not None and tuple(r[0] for r in last_cart) == last.symbols == original.symbols
            and np.allclose(last.points, np.array([r[1:] for r in last_cart]), rtol=0, atol=2e-6),
            "Native restart geometry differs from final logged geometry")
    variants = [("EMIM_EtSO4_torsion1_mode6_1", center - mode, None, 1, -1),
                ("EMIM_EtSO4_torsion1_mode6_2", center + mode, None, 1, 1),
                ("EMIM_EtSO4_torsion2_continue", last.points, last_raw, 2, None)]
    require(np.allclose((variants[0][1] + variants[1][1]) / 2, center, rtol=0, atol=1e-12),
            "Displacements are not symmetric")
    staged, payloads = [], {}
    for name, points, native, parent_number, sign in variants:
        require(np.isfinite(points).all(), "Nonfinite staged geometry")
        require(not geometry.classify_proton_ownership(molecule, original.points, points),
                "Staged geometry changes original proton ownership")
        _, changed, ratio = topology_diagnostics(
            molecule, original.points, points, charged_fragments(molecule))
        require(not changed and ratio >= MAX_NONBOND_RATIO,
                "Staged geometry fails source connectivity screen")
        xyz = native or (f"{len(symbols)}\nEtSO4 repair start; scientific admission NOT_EVALUATED\n" + "".join(
            f"{s:2s} {x:17.10f} {y:17.10f} {z:17.10f}\n"
            for s, (x, y, z) in zip(symbols, points, strict=True))).encode("ascii")
        payloads[name] = xyz
        staged.append({"run": name, "inchikey": KEY,
                       "parent_run": f"{KEY}_torsion_{parent_number}", "parent_job_id": "4982148",
                       "parent_array_task": 6 + parent_number,
                       "parent_geometry_status": "STATIONARY_SADDLE" if sign else "NONSTATIONARY_MAX_CYCLES",
                       "mode_index": index if sign else None,
                       "frequency_cm_inverse": frequency if sign else None,
                       "direction": sign, "max_atom_displacement_A": MAX_ATOM_DISPLACEMENT_A if sign else 0.,
                       "geometry_sha256": hashlib.sha256(xyz).hexdigest(),
                       "input_sha256": hashlib.sha256(SPEC).hexdigest(),
                       "original_chemistry_reference": reference, "scientific_admission": "NOT_EVALUATED"})
    result = {"scope": "Three EtSO4 repair starts only; no admission, future full terminal audit and symmetry deduplication required.",
              "jobs": staged, "parent_denominator": 8, "parent_raw_files_verified": 39,
              "original_failures_retained": True, "max_optimization_cycles": 300,
              "source_hashes": sources, "scientific_admission": "NOT_EVALUATED"}
    require(all(hashlib.sha256(Path(p).read_bytes()).hexdigest() == sha for p, sha in sources.items()),
            "Source drift during staging")
    output.mkdir(parents=True)
    for job in staged:
        folder = output / job["run"]
        folder.mkdir()
        (folder / "geom.xyz").write_bytes(payloads[job["run"]])
        (folder / "job.inp").write_bytes(SPEC)
    ref_path = output / reference["local_copy"]
    ref_path.parent.mkdir(parents=True)
    ref_path.write_bytes(original_raw)
    (output / "manifest.json").write_bytes((json.dumps(result, indent=2, allow_nan=False) + "\n").encode())
    (output / "joblist").write_bytes(("\n".join(j["run"] for j in staged) + "\n").encode())
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    result = stage(ROOT, args.output)
    print(json.dumps({"staged": len(result["jobs"]), "submitted": False}))
