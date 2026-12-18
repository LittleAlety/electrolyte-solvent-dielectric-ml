"""Audit checksum-bound local recovery without opening a remote connection."""

import json
import math
import re
import sys
from collections import Counter
from pathlib import Path

import numpy as np
from rdkit import Chem

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
sys.path.insert(0, str(ROOT / "scripts/b761_ionic_representation"))
sys.path.insert(0, str(ROOT / "scripts/b740_expansion"))
from audit_pair_geometries import PACKAGE, digest, read_xyz, write_csv
from diagnose_preflight_rejections import classify_proton_ownership, mayer_bonds
from postprocess_orca import parse_output
from summarize_m2_pilot import aligned_rmsd
from validate_new_orca_results import load_parser, parse_validated
from validate_pair_remediation import audit_result

LIVE = ROOT / "outputs/b779_multiscale_evaluation/final/live_check_20261206"
OUT = ROOT / "outputs/b772_multiconformer_orca/live_acceptance_20261206"


def preflight_reference(run, key):
    base = ROOT / "outputs/b770_geometry_remediation/preflight_nonimidazolium"
    jobs = {j["run"]: j for j in json.loads((base / "manifest.json").read_bytes())["jobs"]}
    job = jobs[run]
    payload = (base / "jobs" / run / "geom.xyz").read_bytes()
    if job["inchikey"] != key or digest(payload) != job["geom_sha256"]:
        raise ValueError("Pre-optimization reference identity mismatch")
    return read_xyz(payload.decode())


def hessian_geometry_check(text, geometry):
    section = text.split("$atoms\n", 1)[1].split("\n$", 1)[0].strip().splitlines()
    atoms = [line.split() for line in section[1:]]
    if int(section[0]) != len(geometry.symbols) or len(atoms) != len(geometry.symbols):
        raise ValueError("Hessian atom count mismatch")
    points = np.array([row[2:] for row in atoms], dtype=float) * 0.529177210903
    if (tuple(row[0] for row in atoms) != geometry.symbols
            or not np.allclose(points, geometry.points, rtol=0, atol=2e-6)):
        raise ValueError("Hessian geometry and accepted stationary point differ")
    return True


def audit(inputs, batch, originals):
    jobs = json.loads((inputs / "manifest.json").read_bytes())["jobs"]
    receipt = json.loads(inputs.with_name(inputs.name.replace("_inputs", "_submission.json"))
                         .read_bytes())
    assert digest((inputs / "manifest.json").read_bytes()) == receipt["manifest_sha256"]
    assert receipt["array_index"] == {str(i): j["run"] for i, j in enumerate(jobs, 1)}
    recovered = {r["run"]: r for r in batch["runs"]}
    assert set(recovered) == {j["run"] for j in jobs}
    parser = load_parser()
    rows, features = [], []
    for job in jobs:
        run, key = job["run"], job["inchikey"]
        record = recovered[run]
        folder = LIVE / "raw" / batch["job_id"] / run
        for filename, expected in record["download_sha256"].items():
            if digest((folder / filename).read_bytes()) != expected:
                raise ValueError(f"Recovered evidence changed: {run}/{filename}")
        for filename, field in [("geom.xyz", "geometry_sha256"), ("job.inp", "input_sha256")]:
            if digest((inputs / run / filename).read_bytes()) != job[field]:
                raise ValueError(f"Input changed: {run}/{filename}")
        if not record["inputs_match"] or not record["downloads_match_remote"]:
            raise ValueError("Remote evidence identity was not verified")
        molecule = Chem.AddHs(Chem.MolFromSmiles(originals[key]["smiles"]))
        initial = read_xyz((inputs / run / "geom.xyz").read_text())
        if (Chem.MolToInchiKey(Chem.RemoveHs(molecule)) != key
                or initial.symbols != tuple(a.GetSymbol() for a in molecule.GetAtoms())):
            raise ValueError("Source identity or atom order mismatch")
        info, proxy = audit_result(folder, initial, molecule)
        text = (folder / "job.out").read_text(errors="replace")
        numerical = parse_validated(text, parser(text))
        properties = parse_output(folder / "job.out")
        row = {"run": run, "inchikey": key, "job_id": batch["job_id"],
               "scheduler_state": record["scheduler_state"], "exit_code": record["exit_code"],
               "geometry_screen_status": info["status"], **info,
               "electronic_protocol_gate": numerical, "properties": properties,
               "frequency_status": record.get("status", "NO_FREQUENCY_EVIDENCE")}
        reasons = []
        if record["scheduler_state"] != "COMPLETED" or record["exit_code"] != "0:0":
            reasons.append("SCHEDULER_EXIT_NOT_ACCEPTED")
        if "Program Version 6.1.1" not in text:
            reasons.append("ORCA_VERSION_NOT_VERIFIED")
        if numerical["status"] != "ACCEPTED":
            reasons.append(numerical["reason"])
        charges = re.findall(r"Total Charge\s+Charge\s+\.{4}\s+(-?\d+)", text)
        spins = re.findall(r"Multiplicity\s+Mult\s+\.{4}\s+(\d+)", text)
        row["printed_charge_multiplicity_verified"] = bool(charges and spins) and (
            set(charges) == {"0"} and set(spins) == {"1"})
        if not row["printed_charge_multiplicity_verified"]:
            reasons.append("PRINTED_CHARGE_MULTIPLICITY_MISMATCH")
        if properties["dipole_unit_consistent"] is not True:
            reasons.append("DIPOLE_UNIT_CHECK_FAILED")
        if (properties["dipole_magnitude_D"] is None or numerical["dipole_D"] is None
                or not math.isclose(properties["dipole_magnitude_D"], numerical["dipole_D"],
                                    abs_tol=1e-6, rel_tol=1e-6)):
            reasons.append("PROPERTY_PARSER_DISAGREEMENT")
        candidates = []
        if (folder / "job.xyz").exists():
            final = read_xyz((folder / "job.xyz").read_text())
            if final.symbols != initial.symbols:
                raise ValueError("Final atom order mismatch")
            if record.get("status") == "NUMERICAL_MINIMUM_SCREEN_PASS":
                row["hessian_geometry_matches_stationary_point"] = hessian_geometry_check(
                    (folder / "job.hess").read_text(), final)
            # Use original source geometry because a displaced/retry input may already
            # contain a transferred proton; otherwise transfer could go undetected.
            reference_path = (ROOT / "outputs/b770_geometry_remediation"
                              / "preflight_nonimidazolium/jobs" / run / "geom.xyz")
            if not reference_path.exists():
                reference_path = ROOT / PACKAGE / "jobs" / key / "geom.xyz"
            original = (preflight_reference(run, key) if reference_path.parent.name == run
                        and "preflight_nonimidazolium" in reference_path.parts
                        else read_xyz(reference_path.read_text()))
            if original.symbols != initial.symbols:
                raise ValueError("Original graph atom order mismatch")
            candidates = classify_proton_ownership(molecule, original.points, final.points)
        row["proton_ownership_candidates"] = candidates
        row["rejection_reasons"] = reasons
        if reasons:
            row["status"] = "REJECTED_PROTOCOL_GATE"
        elif candidates:
            row["status"] = "GAS_PHASE_PROTON_TRANSFER_CANDIDATE"
        elif info["status"] == "ACCEPTED_GEOMETRY_PROXY":
            row["status"] = ("ACCEPTED_GAS_PHASE_MINIMUM" if
                             record.get("status") == "NUMERICAL_MINIMUM_SCREEN_PASS"
                             else "ACCEPTED_GEOMETRY_AWAITING_FREQUENCY")
        if row["status"] in {"ACCEPTED_GAS_PHASE_MINIMUM", "ACCEPTED_GEOMETRY_AWAITING_FREQUENCY"}:
            features.append({"run": run, "inchikey": key, "job_id": batch["job_id"],
                             "status": row["status"], "energy_hartree": info["energy_hartree"],
                             "dipole_D": numerical["dipole_D"],
                             "isotropic_polarizability_au": numerical["polarizability_au"],
                             "log_sha256": info["output_sha256"]["job.out"],
                             "geometry_sha256": info["output_sha256"]["job.xyz"], **proxy})
        rows.append(row)
    return rows, features


def main():
    live = json.loads((LIVE / "verification.json").read_bytes())
    originals = {j["inchikey"]: j for j in
                 json.loads((ROOT / PACKAGE / "manifest.json").read_bytes())["jobs"]}
    rows, features = [], []
    for batch in live["batches"]:
        if batch["batch"] not in {"saddle", "preflight_retry"}:
            continue
        parent = "b770_geometry_remediation" if batch["batch"] == "saddle" else "b772_multiconformer_orca"
        stem = "saddle_remediation" if batch["batch"] == "saddle" else "preflight_retry"
        records, values = audit(ROOT / "outputs" / parent / (stem + "_inputs"), batch, originals)
        rows.extend(records)
        features.extend(values)
    OUT.mkdir(parents=True, exist_ok=True)
    result = {"live_snapshot": live["checked_at"], "runs": rows,
              "statuses": dict(Counter(r["status"] for r in rows)),
              "scope": "Gas-phase minima/proxies; closed-shell protocol evidence, not liquid speciation or a wavefunction stability proof."}
    # A conservative diagnostic grouping; keep all starts and disclose threshold sensitivity.
    comparisons = []
    minima = [r for r in rows if r["status"] == "ACCEPTED_GAS_PHASE_MINIMUM"]
    for index, a in enumerate(minima):
        for b in minima[index + 1:]:
            if a["inchikey"] != b["inchikey"]:
                continue
            heavy = Chem.MolFromSmiles(originals[a["inchikey"]]["smiles"])
            permutations = heavy.GetSubstructMatches(heavy, uniquify=False, useChirality=True,
                                                     maxMatches=100000)
            if len(permutations) == 100000:
                raise ValueError("Symmetry enumeration truncated")
            coordinates = []
            for row in (a, b):
                geometry = read_xyz((LIVE / "raw" / row["job_id"] / row["run"] / "job.xyz")
                                    .read_text())
                coordinates.append(geometry.points[[i for i, s in enumerate(geometry.symbols)
                                                    if s != "H"]])
            rmsd = aligned_rmsd(*coordinates, permutations)
            comparisons.append({"a": a["run"], "b": b["run"], "heavy_atom_rmsd_A": rmsd,
                                "same_cluster_at_A": {str(t): rmsd < t for t in (0.05, 0.1, 0.2)}})
    result["symmetry_aware_comparisons"] = comparisons
    proton_batch = next(b for b in live["batches"] if b["batch"] == "proton")
    proton_inputs = ROOT / "outputs/b772_multiconformer_orca/proton_frequency_inputs"
    proton_jobs = {j["run"]: j for j in
                   json.loads((proton_inputs / "manifest.json").read_bytes())["jobs"]}
    proton_review = []
    for record in proton_batch["runs"]:
        job = proton_jobs[record["run"]]
        original = preflight_reference(job["run"], job["inchikey"])
        geometry_bytes = (proton_inputs / job["run"] / "geom.xyz").read_bytes()
        if digest(geometry_bytes) != job["geometry_sha256"] or not record["inputs_match"]:
            raise ValueError("Proton diagnostic input identity mismatch")
        final = read_xyz(geometry_bytes.decode())
        molecule = Chem.AddHs(Chem.MolFromSmiles(originals[job["inchikey"]]["smiles"]))
        if original.symbols != final.symbols or final.symbols != tuple(
                a.GetSymbol() for a in molecule.GetAtoms()):
            raise ValueError("Proton diagnostic atom order mismatch")
        text_bytes = (LIVE / "raw" / proton_batch["job_id"] / job["run"] / "job.out").read_bytes()
        if digest(text_bytes) != record["download_sha256"]["job.out"]:
            raise ValueError("Proton diagnostic log changed")
        bonds = mayer_bonds(text_bytes.decode(errors="replace"))
        candidates = classify_proton_ownership(molecule, original.points, final.points)
        for candidate in candidates:
            h = candidate["hydrogen_atom_1based"]
            for kind in ("donor", "acceptor"):
                pair = tuple(sorted((h, candidate[kind + "_atom_1based"])))
                candidate[kind + "_H_Mayer"] = bonds.get(pair)
        proton_review.append({"run": job["run"], "inchikey": job["inchikey"],
                              "frequency_status": record["status"],
                              "minimum_vibrational_cm_inverse": record.get("minimum_vibrational_cm_inverse"),
                              "proton_ownership_candidates": candidates,
                              "original_salt_admission": "WITHHELD_GAS_PHASE_PROTON_TRANSFER"
                              if candidates else "REQUIRES_IDENTITY_REVIEW"})
    result["proton_frequency_identity_review"] = proton_review
    (OUT / "acceptance.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf8")
    write_csv(OUT / "accepted_conformers.csv", features, list(features[0]) if features else ["run"])
    print(json.dumps(result["statuses"]))


if __name__ == "__main__":
    main()
