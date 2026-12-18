"""Recover completed starts from the running B772 preflight with per-start evidence."""

import argparse
import hashlib
import json
import math
import re
import sys
from collections import Counter
from pathlib import Path

import paramiko
from rdkit import Chem

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
sys.path.insert(0, str(ROOT / "scripts/b761_ionic_representation"))
sys.path.insert(0, str(ROOT / "scripts/b740_expansion"))
sys.path.insert(0, str(ROOT / "scripts/b772_multiconformer_orca"))
import validate_new_orca_results as gate
from audit_pair_geometries import PACKAGE, digest, read_xyz, write_csv
from diagnose_preflight_rejections import classify_proton_ownership
from postprocess_orca import parse_output
from validate_pair_remediation import audit_result

BASE = ROOT / "outputs/b770_geometry_remediation/preflight_nonimidazolium"
OUT = ROOT / "outputs/b772_multiconformer_orca/preflight"
TERMINAL = {"COMPLETED", "FAILED", "CANCELLED", "TIMEOUT", "OUT_OF_MEMORY", "NODE_FAIL"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--retry-inputs", type=Path)
    parser.add_argument("--retry-receipt", type=Path)
    parser.add_argument("--output-dir", type=Path, default=OUT)
    args = parser.parse_args()
    if bool(args.retry_inputs) != bool(args.retry_receipt):
        parser.error("--retry-inputs and --retry-receipt must be supplied together")

    source = args.retry_inputs or BASE
    manifest_bytes = (source / "manifest.json").read_bytes()
    manifest = json.loads(manifest_bytes)
    receipt = json.loads((args.retry_receipt or BASE / "submission_record.json").read_bytes())
    jobs = manifest["jobs"]
    if args.retry_inputs:
        if receipt["manifest_sha256"] != hashlib.sha256(manifest_bytes).hexdigest():
            raise ValueError("Retry receipt and manifest differ")
        if receipt["array_index"] != {str(i): job["run"] for i, job in enumerate(jobs, 1)}:
            raise ValueError("Retry array map mismatch")
        count, job_id, remote = receipt["count"], receipt["job_id"], receipt["remote_directory"]
        chunk = 1
        geom_field, inp_field = "geometry_sha256", "input_sha256"
    else:
        submission = receipt["submission"]
        count, job_id, remote = submission["n_jobs"], submission["job_id"], receipt["remote_dir"]
        chunk = manifest["chunk"]
        source /= "jobs"
        remote += "/jobs"
        geom_field, inp_field = "geom_sha256", "inp_sha256"
    if len(jobs) != count or len({job["run"] for job in jobs}) != len(jobs):
        raise ValueError("Preflight receipt denominator mismatch")
    raw = Path(f"E:/workspace/b772-preflight-return-{job_id}")
    original = {
        row["inchikey"]: row
        for row in json.loads((ROOT / PACKAGE / "manifest.json").read_bytes())["jobs"]
    }
    parser = gate.load_parser()
    ssh_home = Path("C:/Users/Little Alety/.ssh")
    rows, features = [], []
    with paramiko.SSHClient() as client:
        client.load_host_keys(str(ssh_home / "known_hosts"))
        client.connect(
            "202.114.96.180",
            username="pengqihang",
            key_filename=str(ssh_home / "id_ed25519_whu"),
            timeout=15,
            look_for_keys=False,
            allow_agent=False,
        )

        def command(line):
            _, out, err = client.exec_command(line, timeout=30)
            result, error = out.read().decode().strip(), err.read().decode().strip()
            if out.channel.recv_exit_status():
                raise RuntimeError(error)
            return result

        accounting = command(f"sacct -nPX -j {job_id} -o JobID,State,ExitCode")
        states = {}
        for line in accounting.splitlines():
            values = line.split("|")
            match = re.fullmatch(job_id + r"_(\d+)", values[0])
            if match:
                states[int(match[1])] = values[1:]
        checked_at = command("date -Is")
        queue = "\n".join(
            line
            for line in command("squeue -h -u pengqihang -o '%i|%T|%R'").splitlines()
            if line.split("|", 1)[0].split("_", 1)[0] == job_id
        )
        with client.open_sftp() as sftp:
            sftp.get_channel().settimeout(30)
            for index, job in enumerate(jobs):
                name, key = job["run"], job["inchikey"]
                if not re.fullmatch(r"[A-Z]{14}-[A-Z]{10}-[A-Z]_[123]", name):
                    raise ValueError("Unexpected run identifier")
                task = index // chunk + 1
                state = states.get(task, ["PENDING_OR_NOT_REPORTED", ""])
                row = {
                    "run": name,
                    "inchikey": key,
                    "slurm_array_task": task,
                    "scheduler_state": state[0],
                    "status": "AWAITING_FINISHED_START",
                }
                local_input = source / name
                remote_input = remote + "/" + name
                for file, field in [("geom.xyz", geom_field), ("job.inp", inp_field)]:
                    payload = (local_input / file).read_bytes()
                    if digest(payload) != job[field]:
                        raise ValueError(f"Local input checksum mismatch {name}/{file}")
                    with sftp.open(remote_input + "/" + file, "rb") as stream:
                        if digest(stream.read()) != job[field]:
                            raise ValueError(f"Remote input checksum mismatch {name}/{file}")
                try:
                    with sftp.open(remote_input + "/job.out", "rb") as stream:
                        size = stream.stat().st_size
                        stream.seek(max(0, size - 8192))
                        tail = stream.read().decode(errors="replace")
                except FileNotFoundError:
                    if state[0].split()[0] in TERMINAL:
                        row["status"] = "MISSING_TERMINAL_OUTPUT"
                    rows.append(row)
                    continue
                normal = "ORCA TERMINATED NORMALLY" in tail
                if not normal and state[0].split()[0] not in TERMINAL:
                    rows.append(row)
                    continue
                folder = raw / name
                folder.mkdir(parents=True, exist_ok=True)
                for file in ("job.out", "job.xyz", "job_trj.xyz"):
                    try:
                        before = sftp.stat(remote_input + "/" + file)
                    except FileNotFoundError:
                        continue
                    partial = folder / (file + ".partial")
                    sftp.get(
                        remote_input + "/" + file, str(partial), max_concurrent_prefetch_requests=8
                    )
                    after = sftp.stat(remote_input + "/" + file)
                    if (before.st_size, before.st_mtime) != (after.st_size, after.st_mtime):
                        raise RuntimeError(f"Output changed during collection {name}/{file}")
                    partial.replace(folder / file)
                molecule = Chem.AddHs(Chem.MolFromSmiles(original[key]["smiles"]))
                if Chem.MolToInchiKey(Chem.RemoveHs(molecule)) != key:
                    raise ValueError("Original graph identity mismatch")
                initial = read_xyz((local_input / "geom.xyz").read_text())
                if initial.symbols != tuple(a.GetSymbol() for a in molecule.GetAtoms()):
                    raise ValueError("Input atom order mismatch")
                info, proxy = audit_result(folder, initial, molecule)
                text = (folder / "job.out").read_text(errors="replace")
                values = gate.parse_validated(text, parser(text))
                properties = parse_output(folder / "job.out")
                row.update(info)
                row["geometry_screen_status"] = info["status"]
                values["scf_total_energy_hartree"] = values.pop("total_energy_hartree")
                row["numerical_gate"] = values
                row["canonical_energy_definition"] = (
                    "Stationary-point FINAL SINGLE POINT ENERGY including D4 and gCP"
                )
                row["dipole_unit_consistent"] = properties["dipole_unit_consistent"]
                if "Program Version 6.1.1" not in text:
                    row["status"] = "REJECTED_ORCA_VERSION"
                elif values["status"] != "ACCEPTED":
                    row["status"] = "REJECTED_NUMERICAL_GATE"
                elif properties["dipole_unit_consistent"] is not True:
                    row["status"] = "REJECTED_DIPOLE_UNIT_CHECK"
                elif not math.isclose(
                    properties["dipole_magnitude_D"], values["dipole_D"], abs_tol=1e-6, rel_tol=1e-6
                ):
                    row["status"] = "REJECTED_PROPERTY_PARSER_DISAGREEMENT"
                if info["status"] in {
                    "ACCEPTED_GEOMETRY_PROXY",
                    "REJECTED_SOURCE_CONNECTIVITY_SCREEN",
                }:
                    final = read_xyz((folder / "job.xyz").read_text())
                    candidates = classify_proton_ownership(molecule, initial.points, final.points)
                    row["proton_ownership_candidates"] = candidates
                    if candidates and row["status"] == info["status"]:
                        # A proton-ownership flag can precede a source-distance break.
                        row["status"] = "GAS_PHASE_PROTON_TRANSFER_CANDIDATE"
                if row["status"] == "ACCEPTED_GEOMETRY_PROXY" and proxy is not None:
                    features.append(
                        {
                            "run": name,
                            "inchikey": key,
                            "energy_hartree": info["energy_hartree"],
                            "dipole_D": values["dipole_D"],
                            "isotropic_polarizability_au": values["polarizability_au"],
                            "log_sha256": info["output_sha256"]["job.out"],
                            "geometry_sha256": info["output_sha256"]["job.xyz"],
                            **proxy,
                        }
                    )
                rows.append(row)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    result = {
        "job_id": job_id,
        "checked_at": checked_at,
        "accounting": accounting,
        "queue": queue,
        "manifest_sha256": digest(manifest_bytes),
        "submitted": len(jobs),
        "statuses": dict(Counter(r["status"] for r in rows)),
        "runs": rows,
        "scope": "Per-start gas-phase geometry proxy; frequency and electronic-state review pending.",
    }
    (args.output_dir / "acceptance.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf8")
    write_csv(
        args.output_dir / "accepted_conformers.csv",
        features,
        [
            "run",
            "inchikey",
            "energy_hartree",
            "dipole_D",
            "isotropic_polarizability_au",
            "log_sha256",
            "geometry_sha256",
            "m2_center_of_mass_separation_A",
            "m2_nearest_interionic_atom_A",
            "m2_nearest_interionic_heavy_atom_A",
            "m2_heavy_contacts_lt_3p5_A",
        ],
    )
    print(json.dumps(result["statuses"]))


if __name__ == "__main__":
    main()
